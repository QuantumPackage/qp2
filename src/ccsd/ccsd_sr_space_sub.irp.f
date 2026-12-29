subroutine check_cc_open_shell(method)

  implicit none

  BEGIN_DOC
  ! Guards of the spin-restricted spatial-orbital CCSD (PSA, SR), and
  ! of that path only: the spin-orbital code accepts all of these
  ! references and must keep accepting them. They only read cheap
  ! quantities (the reference determinant, the partition counts and
  ! the Cholesky flag), so they abort before any two-electron
  ! integral is computed:
  ! 1) the reference must be a high-spin single determinant,
  ! 2) $n_{Oo}\le 3$: high-spin doublet, triplet or quartet, as in
  !    the active-orbital detection of CFour (osinic2.f),
  ! 3) do_mo_cholesky must be false: the spin-restricted
  !    spatial-orbital path has no Cholesky variant,
  ! 4) $n_V>0$: there must be a virtual orbital to correlate.
  ! Both SR and PSA are restricted to the high-spin doublet for which
  ! the spin-adapted maps are defined.
  END_DOC

  character*(*), intent(in) :: method

  if (.not. cc_ref_is_high_spin) then
    write(*,'(A)') 'ERROR: the CC reference determinant (utils_cc/'
    write(*,'(A)') 'cc_ref) is not a high-spin single determinant: an'
    write(*,'(A)') 'orbital occupied in beta is empty in alpha, so the'
    write(*,'(A)') 'reference is not the M_S=S component of a'
    write(*,'(A)') 'high-spin state. A spin-restricted spatial-orbital'
    write(*,'(A)') 'CCSD (PSA, SR) is not defined for it. The'
    write(*,'(A)') 'spin-orbital path is:'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (cc_nOo > 3) then
    write(*,'(A,I0,A)') 'ERROR: nOo=',cc_nOo,' singly occupied'
    write(*,'(A)') 'orbitals, beyond the quartet limit (nOo <= 3) of'
    write(*,'(A)') 'the spin-restricted spatial-orbital CCSD (PSA,'
    write(*,'(A)') 'SR); CFour detects doublet, triplet and quartet'
    write(*,'(A)') 'only. The spin-orbital path handles it:'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (trim(method) == 'PSA' .and. cc_nOo /= 1) then
    write(*,'(A,A,I0,A)') 'ERROR: cc_open_shell = PSA requires a high-spin', &
         ' doublet (cc_nOo=1), got cc_nOo=', cc_nOo, '.'
    write(*,'(A)') 'The linear PSA map is a doublet map. Use'// &
         ' SPIN_ORBITAL for other high-spin references.'
    call abort
  end if

  if (trim(method) == 'SR' .and. cc_nOo /= 1) then
    write(*,'(A,A,I0,A)') 'ERROR: cc_open_shell = SR requires a high-spin', &
         ' doublet (cc_nOo=1), got cc_nOo=', cc_nOo, '.'
    write(*,'(A)') 'Table II is a doublet map. Use SPIN_ORBITAL for other'// &
         ' high-spin references.'
    call abort
  end if

  if (do_mo_cholesky) then
    write(*,'(A)') 'ERROR: do_mo_cholesky = .true. with an open-shell'
    write(*,'(A)') 'reference: the spin-restricted spatial-orbital'
    write(*,'(A)') 'CCSD (PSA, SR) has no Cholesky MO-integral'
    write(*,'(A)') 'variant, only the spin-orbital path has one. Set'
    write(*,'(A)') 'either'
    write(*,'(A)') '  qp set mo_two_e_ints do_mo_cholesky false'
    write(*,'(A)') 'or'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (cc_nV <= 0) then
    write(*,'(A,I0,A)') 'ERROR: nV=',cc_nV,': no virtual orbital in'
    write(*,'(A)') 'the CC space, all the MOs are occupied or deleted.'
    write(*,'(A)') 'Nothing to correlate.'
    call abort
  endif

end subroutine check_cc_open_shell


subroutine run_ccsd_sr_space(method)

  implicit none

  BEGIN_DOC
  ! Dispatch the spin-restricted spatial-orbital CCSD variants.
  ! The guards and partition print are shared by PSA and SR.  Both enter
  ! the computational routine, which selects the linear or full map.
  END_DOC

  character*(*), intent(in) :: method

  call check_cc_open_shell(trim(method))
  call print_cc_blocks

  if (trim(method) == 'PSA' .or. trim(method) == 'SR') then
    call run_ccsd_sr_driver(trim(method))
  else
    call abort_cc_open_shell_not_implemented(trim(method))
  end if

end subroutine run_ccsd_sr_space


subroutine run_ccsd_sr_driver(method)

  use sizet
  use gpu
  use ccsd_sr_map

  implicit none

  BEGIN_DOC
  ! PSA-CCSD and SR-CCSD for a high-spin doublet.  PSA uses the linear
  ! spin-adapted map; SR retains the full Table II(b) map.  Independent
  ! amplitudes are packed in srtab.py order.  Dense spin-orbital amplitudes
  ! are formed, the existing spin-orbital kernels compute D*t-R, and Table
  ! II(a) projects the residual back to the independent space.  The update
  ! is t~ <- t~ - F/diag(c D c^T), optionally with DIIS.
  END_DOC

  character*(*), intent(in) :: method

  integer :: n, m, nO, nV, ndim, ierr
  integer :: i, a, nb_iter, n_hist
  type(sr_index_map) :: omap
  type(sr_independent_blocks) :: tp, ftp, dtp
  type(sr_spin_orbital_blocks) :: tblocks, rblocks

  double precision, allocatable :: tvec(:), fvec(:), tnew(:), dvec(:)
  double precision, allocatable :: all_t(:,:), all_err(:,:)
  double precision, allocatable, target :: h_t1(:,:), h_t2(:,:,:,:)
  double precision, allocatable, target :: h_r1(:,:), h_r2(:,:,:,:)
  double precision, allocatable :: f_o(:), f_v(:)
  double precision, allocatable :: cF_oo(:,:), cF_ov(:,:), cF_vv(:,:)
  double precision, allocatable :: cW_oooo(:,:,:,:), cW_ovvo(:,:,:,:)

  type(gpu_double2) :: t1, r1
  type(gpu_double4) :: t2, r2, tau, tau_t

  logical :: not_converged, linear_map
  double precision :: energy, uncorr_energy, max_r, ta, tb

  linear_map = trim(method) == 'PSA'

  if (do_mo_cholesky) then
    PROVIDE cholesky_mo_transp
    FREE cholesky_ao
  else
    PROVIDE all_mo_integrals
  end if

  n = cc_nC
  m = cc_nV
  nO = cc_nOab
  nV = cc_nVab
  ndim = sr_independent_size(n,m)

  call sr_index_map_build(n, m, cc_nOa, cc_nOb, cc_nVa, cc_nVb, &
       cc_list_occ_spin, cc_list_vir_spin, cc_list_c(1:n), cc_list_o(1), &
       cc_list_vir(1:m), omap, ierr)
  call sr_check_ierr(ierr, 'index-map construction')

  allocate(f_o(nO), f_v(nV), stat=ierr)
  if (ierr /= 0) call sr_fail('Fock diagonal allocation')
  allocate(h_t1(nO,nV), h_t2(nO,nO,nV,nV), &
       h_r1(nO,nV), h_r2(nO,nO,nV,nV), stat=ierr)
  if (ierr /= 0) call sr_fail('dense amplitude allocation')
  allocate(cF_oo(nO,nO), cF_ov(nO,nV), cF_vv(nV,nV), &
       cW_oooo(nO,nO,nO,nO), cW_ovvo(nO,nV,nV,nO), stat=ierr)
  if (ierr /= 0) call sr_fail('intermediate allocation')
  allocate(tvec(ndim), fvec(ndim), tnew(ndim), dvec(ndim), stat=ierr)
  if (ierr /= 0) call sr_fail('independent vector allocation')

  do i = 1, nO
    f_o(i) = cc_spin_f_oo(i,i)
  end do
  do a = 1, nV
    f_v(a) = cc_spin_f_vv(a,a)
  end do

  call sr_independent_denominators(omap, f_o, f_v, dtp, ierr)
  call sr_check_ierr(ierr, 'independent denominators')
  call sr_pack(dtp, dvec, ierr)
  call sr_check_ierr(ierr, 'denominator packing')
  ! The symmetric g2 projection rows have different norms. Do not apply a
  ! dense level shift as a constant until that convention is implemented.
  if (cc_level_shift /= 0.d0) then
    call sr_fail('cc_level_shift is not implemented for SR-CCSD')
  end if
  if (minval(abs(dvec)) < 1.d-8) then
    call sr_fail('zero or nearly zero independent Fock denominator')
  end if

  ! Use the standard QP3 guess controls, then project the dense guess onto
  ! the independent SR space.
  call guess_t1(nO,nV,f_o,f_v,cc_spin_f_ov,h_t1)
  call guess_t2(nO,nV,f_o,f_v,cc_spin_v_oovv,h_t2)
  call sr_dense_extract(h_t1, h_t2, omap, tblocks, ierr)
  call sr_check_ierr(ierr, 'guess dense extraction')
  call sr_project(tblocks, tp, ierr)
  call sr_check_ierr(ierr, 'guess projection')
  call sr_pack(tp, tvec, ierr)
  call sr_check_ierr(ierr, 'guess vector packing')

  if (trim(cc_update_method) == 'diis') then
    if (cc_diis_depth <= 0) call sr_fail('cc_diis_depth must be positive')
    allocate(all_t(ndim,cc_diis_depth), all_err(ndim,cc_diis_depth), &
         stat=ierr)
    if (ierr /= 0) call sr_fail('DIIS history allocation')
    all_t = 0.d0
    all_err = 0.d0
  end if

  call gpu_allocate(t1, int(nO,4), int(nV,4))
  call gpu_allocate(r1, int(nO,4), int(nV,4))
  call gpu_allocate(t2, int(nO,4), int(nO,4), int(nV,4), int(nV,4))
  call gpu_allocate(r2, int(nO,4), int(nO,4), int(nV,4), int(nV,4))
  call gpu_allocate(tau, int(nO,4), int(nO,4), int(nV,4), int(nV,4))
  call gpu_allocate(tau_t, int(nO,4), int(nO,4), int(nV,4), int(nV,4))

  print *, 'Reference determinant:'
  call print_det(psi_det(1,1,cc_ref),N_int)
  call det_energy(psi_det(1,1,cc_ref),uncorr_energy)
  print *, 'Det energy', uncorr_energy
  print *, 'Update_method: ', trim(cc_update_method)
  print *, 'Independent SR amplitudes: ', ndim

  write(*,'(A77)') ' -----------------------------'// &
         '------------------------------------------------'
  write(*,'(A77)') ' |   It.  |       E(CCSD) (Ha)'// &
         ' | Correlation (Ha) |  Conv. proj.  |'
  write(*,'(A77)') ' -----------------------------'// &
         '------------------------------------------------'

  call wall_time(ta)
  nb_iter = 0
  not_converged = .true.
  max_r = huge(1.d0)

  do while (not_converged)
    call sr_unpack(tvec, n, m, tp, ierr)
    call sr_check_ierr(ierr, 'independent unpack')
    if (linear_map) then
      call sr_build_linear(tp, tblocks, ierr)
      call sr_check_ierr(ierr, 'linear PSA build')
    else
      call sr_build(tp, tblocks, ierr)
      call sr_check_ierr(ierr, 'Table II(b) build')
    end if
    call sr_dense_fill(tblocks, omap, h_t1, h_t2, ierr)
    call sr_check_ierr(ierr, 'dense amplitude fill')
    call gpu_upload(h_t1, t1)
    call gpu_upload(h_t2, t2)

    call compute_tau_spin(nO,nV,t1%f,t2%f,tau%f)
    call compute_tau_t_spin(nO,nV,t1%f,t2%f,tau_t%f)

    call compute_cF_oo(nO,nV,t1%f,tau_t%f,cc_spin_F_oo,cc_spin_F_ov, &
         cc_spin_v_ooov,cc_spin_v_oovv,cF_oo)
    call compute_cF_ov(nO,nV,t1%f,cc_spin_F_ov,cc_spin_v_oovv,cF_ov)
    call compute_cF_vv(nO,nV,t1%f,tau_t%f,cc_spin_F_ov,cc_spin_F_vv, &
         cc_spin_v_oovv,cF_vv)
    call compute_cW_oooo(nO,nV,t1%f,t2%f,tau%f,cc_spin_v_oooo, &
         cc_spin_v_ooov,cc_spin_v_oovv,cW_oooo)
    call compute_cW_ovvo(nO,nV,t1%f,t2%f,tau%f,cc_spin_v_ovvo, &
         cc_spin_v_oovo,cc_spin_v_oovv,cW_ovvo)

    call compute_r1_spin(nO,nV,t1%f,t2%f,f_o,f_v,cc_spin_F_ov,cF_oo, &
         cF_ov,cF_vv,cc_spin_v_oovo,cc_spin_v_ovov,r1%f)
    call compute_r2_spin(nO,nV,t1%f,t2%f,tau%f,f_o,f_v,cF_oo,cF_ov, &
         cF_vv,cW_oooo,cW_ovvo,cc_spin_v_ovoo,cc_spin_v_oovv, &
         cc_spin_v_ovvo,r2%f)

    call gpu_download(r1,h_r1)
    call gpu_download(r2,h_r2)
    call sr_dense_extract(h_r1,h_r2,omap,rblocks,ierr)
    call sr_check_ierr(ierr, 'residual dense extraction')
    call sr_project(rblocks,ftp,ierr)
    call sr_check_ierr(ierr, 'Table II(a) projection')
    call sr_pack(ftp,fvec,ierr)
    call sr_check_ierr(ierr, 'residual vector packing')

    call ccsd_energy_spin(nO,nV,h_t1,h_t2,cc_spin_F_ov, &
         cc_spin_v_oovv,energy)
    max_r = maxval(abs(fvec))
    nb_iter = nb_iter + 1
    write(*,'(A3,I6,A3,F18.12,A3,F16.12,A3,ES10.2,A2)') ' | ', &
         nb_iter,' | ',uncorr_energy+energy,' | ',energy,' | ',max_r,' |'

    if (max_r < cc_thresh_conv .or. nb_iter > cc_max_iter) then
      not_converged = .false.
    else
      tnew = tvec - fvec/dvec
      if (trim(cc_update_method) == 'diis') then
        call update_all_err(fvec,all_err,ndim,cc_diis_depth,nb_iter)
        call update_all_t(tnew,all_t,ndim,cc_diis_depth,nb_iter)
        n_hist = min(cc_diis_depth,nb_iter)
        call sr_diis_extrapolate(all_t,all_err,ndim,cc_diis_depth, &
             n_hist,tnew,tvec)
      else if (trim(cc_update_method) == 'none') then
        tvec = tnew
      else
        call sr_fail('unknown cc_update_method: '//trim(cc_update_method))
      end if
    end if
  end do

  call wall_time(tb)
  write(*,'(A77)') ' -----------------------------'// &
         '------------------------------------------------'
  print *, 'Time: ', tb-ta, ' s'
  if (max_r < cc_thresh_conv) then
    write(*,'(A30,I6,A11)') ' Successful convergence after ', &
         nb_iter,' iterations'
  else
    write(*,'(A26,I6,A11)') ' Failed convergence after ',nb_iter,' iterations'
  end if
  write(*,'(A15,F18.12,A3)') ' E(CCSD)     = ',uncorr_energy+energy,' Ha'
  write(*,'(A15,F18.12,A3)') ' Correlation = ',energy,' Ha'
  write(*,'(A15,ES10.2,A3)') ' Conv        = ',max_r

  if (cc_par_t) then
    write(*,'(A)') 'WARNING: SR-CCSD(T) is not implemented; only CCSD is saved.'
  end if
  if (write_amplitudes) then
    call write_t1(nO,nV,h_t1)
    call write_t2(nO,nV,h_t2)
    call ezfio_set_utils_cc_io_amplitudes('Read')
  end if
  call save_energy(uncorr_energy+energy,0.d0)

  if (allocated(all_t)) deallocate(all_t,all_err)
  deallocate(tvec,fvec,tnew,dvec)
  deallocate(h_t1,h_t2,h_r1,h_r2)
  deallocate(f_o,f_v)
  deallocate(cF_oo,cF_ov,cF_vv,cW_oooo,cW_ovvo)
  call gpu_deallocate(t1)
  call gpu_deallocate(r1)
  call gpu_deallocate(t2)
  call gpu_deallocate(r2)
  call gpu_deallocate(tau)
  call gpu_deallocate(tau_t)
  call sr_index_map_destroy(omap)

end subroutine run_ccsd_sr_driver


subroutine sr_diis_extrapolate(all_t, all_err, ndim, depth, n_hist, &
     tnew, tnext)

  implicit none

  BEGIN_DOC
  ! Pulay extrapolation on packed independent amplitudes and projected
  ! residuals.  The last n_hist columns are chronological because the QP
  ! update_all_* helpers shift the history.  A singular or non-finite solve
  ! falls back to the direct-substitution vector tnew, as in srccsd.py.
  END_DOC

  integer, intent(in) :: ndim, depth, n_hist
  double precision, intent(in) :: all_t(ndim,depth), all_err(ndim,depth)
  double precision, intent(in) :: tnew(ndim)
  double precision, intent(out) :: tnext(ndim)

  double precision, allocatable :: B(:,:), rhs(:)
  integer, allocatable :: ipiv(:)
  double precision :: accu, trace, shift
  integer :: a, ib, ca, cb, col0, info
  logical :: fallback

  if (n_hist < 2) then
    tnext = tnew
    return
  end if

  col0 = depth-n_hist+1
  allocate(B(n_hist+1,n_hist+1), rhs(n_hist+1), ipiv(n_hist+1))
  B = 0.d0
  rhs = 0.d0
  fallback = .false.

  do a = 1, n_hist
    ca = col0+a-1
    do ib = a, n_hist
      cb = col0+ib-1
      accu = dot_product(all_err(:,ca),all_err(:,cb))
      B(a,ib) = accu
      B(ib,a) = accu
    end do
  end do
  trace = 0.d0
  do a = 1, n_hist
    trace = trace+B(a,a)
  end do
  if (.not. (abs(trace) <= huge(1.d0))) then
    fallback = .true.
  else
    shift = 1.d-14*trace+1.d-300
    do a = 1, n_hist
      B(a,a) = B(a,a)+shift
    end do
  end if
  do a = 1, n_hist
    B(a,n_hist+1) = -1.d0
    B(n_hist+1,a) = -1.d0
  end do
  rhs(n_hist+1) = -1.d0

  if (.not. fallback) then
    call dgesv(n_hist+1,1,B,n_hist+1,ipiv,rhs,n_hist+1,info)
    if (info /= 0) fallback = .true.
  end if
  if (.not. fallback) then
    do a = 1, n_hist
      if (.not. (abs(rhs(a)) <= huge(1.d0))) fallback = .true.
    end do
  end if

  if (fallback) then
    tnext = tnew
  else
    tnext = 0.d0
    do a = 1, n_hist
      ca = col0+a-1
      tnext = tnext+rhs(a)*all_t(:,ca)
    end do
  end if

  deallocate(B,rhs,ipiv)

end subroutine sr_diis_extrapolate


subroutine sr_check_ierr(ierr, where)

  implicit none

  BEGIN_DOC
  ! Report a map-helper error and stop instead of using a partial array.
  END_DOC

  integer, intent(in) :: ierr
  character*(*), intent(in) :: where

  if (ierr /= 0) then
    write(*,'(A,I0,A)') 'ERROR: SR map helper failed with ierr=',ierr, &
         ' during '//trim(where)
    call abort
  end if

end subroutine sr_check_ierr


subroutine sr_fail(message)

  implicit none

  BEGIN_DOC
  ! Fatal SR-driver error with a specific diagnostic.
  END_DOC

  character*(*), intent(in) :: message

  write(*,'(A)') 'ERROR: '//trim(message)
  call abort

end subroutine sr_fail
