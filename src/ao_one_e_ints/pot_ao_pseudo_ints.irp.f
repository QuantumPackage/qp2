use sizet
use ecp_integrals
BEGIN_PROVIDER [ double precision, ao_pseudo_integrals, (ao_num,ao_num)]
  implicit none
  BEGIN_DOC
  ! Pseudo-potential integrals in the |AO| basis set.
  END_DOC

  if (do_pseudo) call cgtos_not_implemented('pseudopotential integrals (do_pseudo)')

  if (read_ao_integrals_pseudo) then
    call ezfio_get_ao_one_e_ints_ao_integrals_pseudo(ao_pseudo_integrals)
    print *,  'AO pseudopotential integrals read from disk'
  else

    ao_pseudo_integrals = 0.d0
    if (do_pseudo) then
      if (pseudo_klocmax > 0) then
        ao_pseudo_integrals += ao_pseudo_integrals_local
      endif
      if (pseudo_kmax > 0) then
        ao_pseudo_integrals += ao_pseudo_integrals_non_local
      endif
    endif
  endif

  if (write_ao_integrals_pseudo) then
    call ezfio_set_ao_one_e_ints_ao_integrals_pseudo(ao_pseudo_integrals)
    print *,  'AO pseudopotential integrals written to disk'
  endif

END_PROVIDER

BEGIN_PROVIDER [ double precision, ao_pseudo_integrals_local, (ao_num,ao_num)]
&BEGIN_PROVIDER [ double precision, ao_pseudo_integrals_non_local, (ao_num,ao_num)]
&BEGIN_PROVIDER [ integer, ecp_lambda_max_used ]
&BEGIN_PROVIDER [ integer, ecp_l_loc_used ]
&BEGIN_PROVIDER [ integer, ecp_n_gemm ]
&BEGIN_PROVIDER [ integer, ecp_lam_capped ]
  use ecp_integrals
  implicit none
  BEGIN_DOC
  ! Local and non-local pseudo-potential integrals in the |AO| basis, from
  ! the factored kernel (module ecp_integrals): both matrices in one call,
  ! sharing every one-centre projection. Parameters from
  ! ecp_default_params, whose criterion is PROVISIONAL -- see the header of
  ! ao_one_e_ints/ecp_integrals.f90.
  !
  ! The kernel is the whole cost of the first use of either matrix, so
  ! $ao\_pseudo\_integrals\_non\_local$ comes out of the same call and its
  ! own provider time is a copy: the two entries of $test\_ecp$ are no
  ! longer two independent timings.
  END_DOC
  integer :: i, ip, pmax, nrm, lmax_ao, nq, peak_bytes, ncentre
  integer :: gstatus, aostat
  double precision :: rc_factor, screen

  ao_pseudo_integrals_local = 0.d0
  ao_pseudo_integrals_non_local = 0.d0
  ecp_lambda_max_used = 0
  ecp_l_loc_used = 0
  ecp_n_gemm = 0
  ecp_lam_capped = 0
  if (.not. do_pseudo) return

  call cgtos_not_implemented('pseudopotential integrals (do_pseudo)')

  PROVIDE ao_coef_normalized_ordered_transp ao_expo_ordered_transp
  PROVIDE ao_prim_num_max pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_dz_kl_transp
  PROVIDE pseudo_n_k_transp pseudo_n_kl_transp

  pmax = 0
  do i = 1, ao_num
    ip = ao_power(i,1) + ao_power(i,2) + ao_power(i,3)
    pmax = max(pmax, ip)
  enddo

  call ecp_default_params(ao_num, ao_nucl, ao_power, ao_prim_num,       &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp,       &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax,            &
      pseudo_v_k_transp, pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax,  &
      pseudo_v_kl_transp, pseudo_dz_kl_transp,                          &
      ecp_lambda_max_used, ecp_l_loc_used, nrm, rc_factor, screen,      &
      ecp_lam_capped, lmax_ao, stop_if_capped = .false.)

  if (ecp_lam_capped /= 0) then
    print *, 'Error: the ECP truncation criterion is PROVISIONAL and hit'
    print *, 'its lambda cap. The default set is not settled; see the'
    print *, 'header of ao_one_e_ints/ecp_integrals.f90. Refusing to'
    print *, 'compute a silently truncated pseudo-potential.'
    stop 1
  endif

  call ecp_build_g_table(ecp_l_loc_used, ecp_lambda_max_used, pmax, gstatus)
  if (gstatus /= 0) then
    print *, 'Error: ecp_build_g_table failed, status =', gstatus
    stop 1
  endif

  call ecp_ao_matrix(ao_num, ao_nucl, ao_power, ao_prim_num,            &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp,       &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax,            &
      pseudo_v_k_transp, pseudo_n_k_transp, pseudo_dz_k_transp,         &
      pseudo_kmax, pseudo_lmax, pseudo_v_kl_transp, pseudo_n_kl_transp, &
      pseudo_dz_kl_transp, ecp_lambda_max_used, ecp_l_loc_used, nrm,    &
      screen, rc_factor, ao_pseudo_integrals_local,                     &
      ao_pseudo_integrals_non_local, aostat, nq, peak_bytes, ncentre,   &
      ecp_n_gemm)

  if (aostat /= 0) then
    print *, 'Error: ecp_ao_matrix failed, status =', aostat
    stop 1
  endif
  if (mpi_master) then
    ! first field must not be a tag of the ECP dump (ECP/ECPL/ECPNL), or
    ! the tagged-line comparison of two runs would see it as one
    print *, 'Factored ECP kernel: lambda_max =', ecp_lambda_max_used, &
        ' l_loc =', ecp_l_loc_used, ' nr =', nrm, ' n_gemm =', ecp_n_gemm
  endif
END_PROVIDER

 BEGIN_PROVIDER [ double precision, pseudo_v_k_transp, (pseudo_klocmax,nucl_num) ]
&BEGIN_PROVIDER [ integer         , pseudo_n_k_transp, (pseudo_klocmax,nucl_num) ]
&BEGIN_PROVIDER [ double precision, pseudo_dz_k_transp, (pseudo_klocmax,nucl_num)]
 implicit none
 BEGIN_DOC
 ! Transposed arrays for pseudopotentials
 END_DOC

 integer :: i,j
 do j=1,nucl_num
   do i=1,pseudo_klocmax
     pseudo_v_k_transp (i,j) = pseudo_v_k (j,i)
     pseudo_n_k_transp (i,j) = pseudo_n_k (j,i)
     pseudo_dz_k_transp(i,j) = pseudo_dz_k(j,i)
   enddo
 enddo
END_PROVIDER

 BEGIN_PROVIDER [ double precision, pseudo_v_kl_transp, (pseudo_kmax,0:pseudo_lmax,nucl_num) ]
&BEGIN_PROVIDER [ integer         , pseudo_n_kl_transp, (pseudo_kmax,0:pseudo_lmax,nucl_num) ]
&BEGIN_PROVIDER [ double precision, pseudo_dz_kl_transp, (pseudo_kmax,0:pseudo_lmax,nucl_num)]
 implicit none
 BEGIN_DOC
 ! Transposed arrays for pseudopotentials
 END_DOC

 integer :: i,j,l
 do j=1,nucl_num
   do l=0,pseudo_lmax
     do i=1,pseudo_kmax
       pseudo_v_kl_transp (i,l,j) = pseudo_v_kl (j,i,l)
       pseudo_n_kl_transp (i,l,j) = pseudo_n_kl (j,i,l)
       pseudo_dz_kl_transp(i,l,j) = pseudo_dz_kl(j,i,l)
     enddo
   enddo
 enddo
END_PROVIDER

BEGIN_PROVIDER [ double precision, ao_sphe_pseudo_integrals_local, (ao_sphe_num,ao_sphe_num) ]
 implicit none
 BEGIN_DOC
 ! |AO| pseudo_integrals_local matrix in the spherical basis set
 END_DOC
 double precision, allocatable :: tmp(:,:)
 allocate (tmp(ao_sphe_num,ao_num))

 call dgemm('T','N',ao_sphe_num,ao_num,ao_num, 1.d0, &
   ao_cart_to_sphe_inv,size(ao_cart_to_sphe_inv,1), &
   ao_pseudo_integrals_local,size(ao_pseudo_integrals_local,1), 0.d0, &
   tmp, size(tmp,1))

 call dgemm('N','N',ao_sphe_num,ao_sphe_num,ao_num, 1.d0, &
   tmp, size(tmp,1), &
   ao_cart_to_sphe_inv,size(ao_cart_to_sphe_inv,1), 0.d0, &
   ao_sphe_pseudo_integrals_local,size(ao_sphe_pseudo_integrals_local,1))

 deallocate(tmp)

END_PROVIDER


BEGIN_PROVIDER [ double precision, ao_sphe_pseudo_integrals_non_local, (ao_sphe_num,ao_sphe_num) ]
 implicit none
 BEGIN_DOC
 ! |AO| pseudo_integrals_non_local matrix in the spherical basis set
 END_DOC
 double precision, allocatable :: tmp(:,:)
 allocate (tmp(ao_sphe_num,ao_num))

 call dgemm('T','N',ao_sphe_num,ao_num,ao_num, 1.d0, &
   ao_cart_to_sphe_inv,size(ao_cart_to_sphe_inv,1), &
   ao_pseudo_integrals_non_local,size(ao_pseudo_integrals_non_local,1), 0.d0, &
   tmp, size(tmp,1))

 call dgemm('N','N',ao_sphe_num,ao_sphe_num,ao_num, 1.d0, &
   tmp, size(tmp,1), &
   ao_cart_to_sphe_inv,size(ao_cart_to_sphe_inv,1), 0.d0, &
   ao_sphe_pseudo_integrals_non_local,size(ao_sphe_pseudo_integrals_non_local,1))

 deallocate(tmp)

END_PROVIDER


BEGIN_PROVIDER [ double precision, ao_sphe_pseudo_integrals, (ao_sphe_num,ao_sphe_num)]
  implicit none
  BEGIN_DOC
  ! Pseudo-potential integrals in the |AO| basis set.
  END_DOC

  ao_sphe_pseudo_integrals = 0.d0
  if (do_pseudo) then
    if (pseudo_klocmax > 0) then
      ao_sphe_pseudo_integrals += ao_sphe_pseudo_integrals_local
    endif
    if (pseudo_kmax > 0) then
      ao_sphe_pseudo_integrals += ao_sphe_pseudo_integrals_non_local
    endif
  endif

END_PROVIDER

