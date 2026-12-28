use sizet

subroutine export_trexio_subroutine(update,full_path)
 use sizet
  use trexio
  implicit none
   BEGIN_DOC
   ! Writes the wave function and, per the export_*
   ! providers, the basis, MOs, integrals and density
   ! matrices to one TREXIO file per state, the first
   ! named by trexio_filename. With update, existing
   ! files are opened for update instead of rewritten;
   ! full_path makes the path absolute.
   END_DOC

  logical, intent(in)            :: update, full_path
  integer(trexio_t), allocatable :: f(:) ! TREXIO file handle
  integer(trexio_exit_code)      :: rc
  integer(size_t)                :: k
  integer                        :: iunit
  double precision, allocatable  :: factor(:)
  character*(256)  :: fp
  character*(256), allocatable  :: filenames(:)
  character :: rw

  integer, external :: getunitandopen

  integer(size_t) :: i,j,l

  allocate(f(N_states), filenames(N_states))

  if (full_path) then
    fp = trexio_filename
    call system('realpath '//trim(fp)//' > '//trim(fp)//'.tmp')
    iunit = getunitandopen(trim(fp)//'.tmp','r')
    read(iunit,'(A)') trexio_filename
    close(iunit, status='delete')
  endif

  filenames(1) = trexio_filename
  do k=2,N_states
    write(filenames(k),'(A,I3.3)') trim(trexio_filename)//'.', k-1
  enddo

  do k=1,N_states
    print *, 'TREXIO file : ', trim(filenames(k))
    if (update) then
      call system('test -f '//trim(filenames(k))//' && cp -r '//trim(filenames(k))//' '//trim(filenames(k))//'.bak')
    else
      call system('test -f '//trim(filenames(k))//' && mv '//trim(filenames(k))//' '//trim(filenames(k))//'.bak')
    endif
  enddo
  print *, ''

  if (update) then
     rw = 'u'
  else
     rw = 'w'
  endif


  do k=1,N_states
    if (backend == 0) then
      f(k) = trexio_open(filenames(k), rw, TREXIO_HDF5, rc)
    else if (backend == 1) then
      f(k) = trexio_open(filenames(k), rw, TREXIO_TEXT, rc)
    endif
    if (f(k) == 0_8) then
      print *, 'Unable to open TREXIO file for writing'
      print *, 'rc = ', rc
      stop -1
    endif
  enddo
  call ezfio_set_trexio_trexio_file(trexio_filename)



! ------------------------------------------------------------------------------

! Metadata
! --------

  integer :: code_num, author_num
  character*(64) :: code(100), author(100), user
  character*(64), parameter :: qp2_code = "QuantumPackage"

  call getenv('USER',user)
  do k=1,N_states
    rc = trexio_read_metadata_code_num(f(k), code_num)
    if (rc == TREXIO_ATTR_MISSING) then
      i = 1
      code_num = 0
      code(:) = ""
    else
      rc = trexio_read_metadata_code(f(k), code, 64)
      do i=1, code_num
        if (trim(code(i)) == trim(qp2_code)) then
          exit
        endif
      enddo
    endif
    if (i == code_num+1) then
      code(i) = qp2_code
      rc = trexio_write_metadata_code_num(f(k), int(i, 4))
      call trexio_assert(rc, TREXIO_SUCCESS)
      rc = trexio_write_metadata_code(f(k), code, 64)
      call trexio_assert(rc, TREXIO_SUCCESS)
    endif

    if (trim(user) /= '') then
      rc = trexio_read_metadata_author_num(f(k), author_num)
      if (rc == TREXIO_ATTR_MISSING) then
        i = 1
        author_num = 0
        author(:) = ""
      else
        rc = trexio_read_metadata_author(f(k), author, 64)
        do i=1, author_num
          if (trim(author(i)) == trim(user)) then
            exit
          endif
        enddo
      endif
      if (i == author_num+1) then
        author(i) = user
        rc = trexio_write_metadata_author_num(f(k), int(i, 4))
        call trexio_assert(rc, TREXIO_SUCCESS)
        rc = trexio_write_metadata_author(f(k), author, 64)
        call trexio_assert(rc, TREXIO_SUCCESS)
      endif
    endif
  enddo

! ------------------------------------------------------------------------------

! Electrons
! ---------

  print *, 'Electrons'

  ! TREXIO >= 2.6.0 validates every determinant written to a file against
  ! that file's own electron_up_num/electron_dn_num attributes, so these
  ! must be written to every state file, not just f(1).
  do k=1,N_states
    rc = trexio_write_electron_up_num(f(k), elec_alpha_num)
    call trexio_assert(rc, TREXIO_SUCCESS)
    rc = trexio_write_electron_dn_num(f(k), elec_beta_num)
    call trexio_assert(rc, TREXIO_SUCCESS)
  enddo


! Nuclei
! ------

  print *, 'Nuclei'

  rc = trexio_write_nucleus_num(f(1), nucl_num)
  call trexio_assert(rc, TREXIO_SUCCESS)

  rc = trexio_write_nucleus_charge(f(1), nucl_charge)
  call trexio_assert(rc, TREXIO_SUCCESS)

  rc = trexio_write_nucleus_coord(f(1), nucl_coord_transp)
  call trexio_assert(rc, TREXIO_SUCCESS)

  rc = trexio_write_nucleus_label(f(1), nucl_label, 32)
  call trexio_assert(rc, TREXIO_SUCCESS)

  rc = trexio_write_nucleus_repulsion(f(1), nuclear_repulsion)
  call trexio_assert(rc, TREXIO_SUCCESS)


! Pseudo-potentials
! -----------------

  if (do_pseudo) then

    print *, 'ECP'
    integer                       :: num

    num = 0
    do k=1,pseudo_klocmax
      do i=1,nucl_num
        if (pseudo_dz_k(i,k) /= 0.d0) then
          num = num+1
        end if
      end do
    end do

    do l=0,pseudo_lmax
      do k=1,pseudo_kmax
        do i=1,nucl_num
          if (pseudo_dz_kl(i,k,l) /= 0.d0) then
            num = num+1
          end if
        end do
      end do
    end do

    integer, allocatable          :: ang_mom(:), nucleus_index(:), power(:), lmax(:)
    double precision, allocatable :: exponent(:), coefficient(:)

    allocate(ang_mom(num), nucleus_index(num), exponent(num), coefficient(num), power(num), &
            lmax(nucl_num) )

    do i=1,nucl_num
      lmax(i) = -1
      do l=0,pseudo_lmax
        do k=1,pseudo_kmax
          if (pseudo_dz_kl_transp(k,l,i) /= 0.d0) then
            lmax(i) = max(lmax(i), int(l,4))
          end if
        end do
      end do
    end do

    j = 0
    do i=1,nucl_num
      do k=1,pseudo_klocmax
        if (pseudo_dz_k_transp(k,i) /= 0.d0) then
          j = j+1
          ang_mom(j) = lmax(i)+1
          nucleus_index(j) = int(i,4)
          exponent(j) = pseudo_dz_k_transp(k,i)
          coefficient(j) = pseudo_v_k_transp(k,i)
          power(j) = pseudo_n_k_transp(k,i)
        end if
      end do

      do l=0,lmax(i)
        do k=1,pseudo_kmax
          if (pseudo_dz_kl_transp(k,l,i) /= 0.d0) then
            j = j+1
            ang_mom(j) = int(l,4)
            nucleus_index(j) = int(i,4)
            exponent(j) = pseudo_dz_kl_transp(k,l,i)
            coefficient(j) = pseudo_v_kl_transp(k,l,i)
            power(j) = pseudo_n_kl_transp(k,l,i)
          end if
        end do
      end do
    end do


    lmax(:) = lmax(:)+1
    rc = trexio_write_ecp_max_ang_mom_plus_1(f(1), lmax)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_z_core(f(1), int(nucl_charge_remove))
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_num(f(1), num)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_ang_mom(f(1), ang_mom)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_nucleus_index(f(1), nucleus_index)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_exponent(f(1), exponent)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_coefficient(f(1), coefficient)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_ecp_power(f(1), power)
    call trexio_assert(rc, TREXIO_SUCCESS)

  endif


  if (export_basis.or. trim(basis_type) /= 'None') then

! Basis
! -----

    print *, 'Basis'

    rc = trexio_write_basis_type(f(1), basis_type, len(trim(basis_type)))
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_basis_prim_num(f(1), prim_num)
    call trexio_assert(rc, TREXIO_SUCCESS)

     rc = trexio_write_basis_shell_num(f(1), shell_num)
     call trexio_assert(rc, TREXIO_SUCCESS)

     rc = trexio_write_basis_nucleus_index(f(1), basis_nucleus_index)
     call trexio_assert(rc, TREXIO_SUCCESS)

     rc = trexio_write_basis_shell_ang_mom(f(1), shell_ang_mom)
     call trexio_assert(rc, TREXIO_SUCCESS)

     allocate(factor(shell_num))
     factor(1:shell_num) = 1.d0
     rc = trexio_write_basis_shell_factor(f(1), factor)
     call trexio_assert(rc, TREXIO_SUCCESS)

     deallocate(factor)

    rc = trexio_write_basis_shell_index(f(1), shell_index)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_basis_exponent(f(1), prim_expo)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_basis_coefficient(f(1), prim_coef)
    call trexio_assert(rc, TREXIO_SUCCESS)

    allocate(factor(prim_num))
    if (use_cgtos) then
      ! cGTO AOs:  chi = poly sum_k c_k n_k [ g_k + g_k^* ] = poly sum_k c_k (2 n_k) exp(-a_k r^2) cos(b_k r^2 + phi_k)
      ! with g_k = exp(-(a_k + i b_k) r^2 - i phi_k).  For phi_k = 0 or pi this is the TREXIO oscillating
      ! Gaussian of kind "Cos2" with oscillation_arg = b_k and prim_factor = cos(phi_k) 2 n_k (n_k of the
      ! first AO of the shell; the other Cartesian components are handled by ao_normalization).
      ! Plane waves, other phases (e.g. sin-type functions, phi = -pi/2) and shells whose Cartesian
      ! components differ in b or phi cannot be represented. The integrals are still exported, but the
      ! basis is then tagged with a non-standard oscillation_kind, so that readers (QMCkl,
      ! qp_import_trexio) refuse it instead of silently evaluating wrong AOs.
      double precision, allocatable :: osc_arg(:)
      integer :: s_prev, j_in_shell, n_cart, m
      integer(size_t) :: l_first, l_ao
      double precision :: phi, phi_l
      logical :: representable
      ! plane waves are tested component by component below (not with use_pw,
      ! which ignores |k|^2 <= 1e-15, still significant for diffuse primitives)
      representable = .True.
      allocate(osc_arg(prim_num))
      s_prev = -1
      j_in_shell = 0
      do i = 1, prim_num
        if (shell_index(i) /= s_prev) then
          s_prev = shell_index(i)
          j_in_shell = 0
        endif
        j_in_shell += 1
        l_first = ao_first_of_shell(shell_index(i))
        n_cart  = ((shell_ang_mom(shell_index(i))+1)*(shell_ang_mom(shell_index(i))+2))/2
        osc_arg(i) = ao_expo_im(l_first,j_in_shell)
        phi = ao_expo_phase(1,l_first,j_in_shell) + ao_expo_phase(2,l_first,j_in_shell) &
            + ao_expo_phase(3,l_first,j_in_shell)
        ! cos(b r^2 + phi) = cos(phi) cos(b r^2) only if sin(phi) = 0
        if (dabs(dsin(phi)) > 1.d-12) representable = .False.
        ! all the Cartesian components of the shell must share b and phi (one oscillation_arg per primitive)
        do l_ao = l_first, l_first + n_cart - 1
          phi_l = ao_expo_phase(1,l_ao,j_in_shell) + ao_expo_phase(2,l_ao,j_in_shell) &
                + ao_expo_phase(3,l_ao,j_in_shell)
          if (dabs(ao_expo_im(l_ao,j_in_shell) - osc_arg(i)) > 1.d-14 * max(1.d0, dabs(osc_arg(i)))) then
            representable = .False.
          endif
          if (dabs(phi_l - phi) > 1.d-12) representable = .False.
          do m = 1, 3
            if (ao_expo_pw(m,l_ao,j_in_shell) /= 0.d0) representable = .False.
          enddo
        enddo
        ! ao_coef_norm_cgtos includes the primitive and (if ao_normalized) the contraction
        ! normalization, whatever primitives_normalized is
        if (ao_coef(l_first,j_in_shell) /= 0.d0) then
          factor(i) = dcos(phi) * 2.d0 * ao_coef_norm_cgtos(l_first,j_in_shell) / ao_coef(l_first,j_in_shell)
        else
          factor(i) = dcos(phi) * 2.d0
        endif
      enddo
      if (representable) then
        rc = trexio_write_basis_oscillation_kind(f(1), 'Cos2', 4)
      else
        print *, '**********************************************************************'
        print *, 'Warning: these cGTOs (plane waves, phases other than 0 or pi, e.g.'
        print *, 'sin-type functions, or shells whose components differ in b or phi)'
        print *, 'cannot be written as TREXIO "Cos2" oscillating Gaussians. The integrals'
        print *, 'are exported, the basis is tagged oscillation_kind = "QP2_cGTO_unsupported".'
        print *, '**********************************************************************'
        rc = trexio_write_basis_oscillation_kind(f(1), 'QP2_cGTO_unsupported', 20)
      endif
      call trexio_assert(rc, TREXIO_SUCCESS)
      rc = trexio_write_basis_oscillation_arg(f(1), osc_arg)
      call trexio_assert(rc, TREXIO_SUCCESS)
      deallocate(osc_arg)
    else if (primitives_normalized) then
      factor(1:prim_num) = prim_normalization_factor(1:prim_num)
    else
      factor(1:prim_num) = 1.d0
    endif

    rc = trexio_write_basis_prim_factor(f(1), factor)
    call trexio_assert(rc, TREXIO_SUCCESS)

    if (trim(basis_type) == 'Slater') then
      rc = trexio_write_basis_r_power(f(1), slater_r_power)
      call trexio_assert(rc, TREXIO_SUCCESS)
    endif

    deallocate(factor)


! Atomic orbitals
! ---------------

    print *, 'AOs'


    if (export_cartesian) then
      rc = trexio_write_ao_cartesian(f(1), 1)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_num(f(1), ao_num)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_shell(f(1), ao_shell)
      call trexio_assert(rc, TREXIO_SUCCESS)

!      if (trim(basis_type) /= 'Slater') then

        if (use_cgtos) then
          ! ratio of the cGTO primitive normalizations of a Cartesian component to the first
          ! component of the shell (independent of the exponent, so taken on the first primitive)
          allocate(factor(ao_num))
          do i=1,ao_num
            l = ao_first_of_shell(ao_shell(i))
            factor(i) = (ao_coef_norm_cgtos(i,1)+tiny(1.d0))/(ao_coef_norm_cgtos(l,1)+tiny(1.d0))
          enddo
          rc = trexio_write_ao_normalization(f(1), factor)
          deallocate(factor)
        else
          rc = trexio_write_ao_normalization(f(1), ao_coef_normalization_factor)
        endif

        call trexio_assert(rc, TREXIO_SUCCESS)
!      endif


    else
      rc = trexio_write_ao_cartesian(f(1), 0)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_num(f(1), int(ao_sphe_num, 4))
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_shell(f(1), ao_sphe_shell)
      call trexio_assert(rc, TREXIO_SUCCESS)

!      if (trim(basis_type) /= 'Slater') then
        rc = trexio_write_ao_normalization(f(1), ao_sphe_coef_normalization_factor)
        call trexio_assert(rc, TREXIO_SUCCESS)
!      endif

    endif

!    if (trim(basis_type) == 'Slater') then
!
!      allocate(factor(ao_num))
!      do i=1,ao_num
!        factor(i) = 1.d0 !/dsqrt(ao_overlap(i,i))
!      enddo
!      rc = trexio_write_ao_normalization(f(1), factor)
!      call trexio_assert(rc, TREXIO_SUCCESS)
!      deallocate(factor)
!
!    endif

  endif

! One-e AO integrals
! ------------------

  if (export_ao_one_e_ints) then

    double precision, allocatable :: tmp_ao(:,:)
    if (export_cartesian) then
      print *, 'AO one-e integrals (cartesian)'

      rc = trexio_write_ao_1e_int_overlap(f(1),ao_overlap)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_1e_int_kinetic(f(1),ao_kinetic_integrals)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_1e_int_potential_n_e(f(1),ao_integrals_n_e)
      call trexio_assert(rc, TREXIO_SUCCESS)

      if (do_pseudo) then
        rc = trexio_write_ao_1e_int_ecp(f(1), ao_pseudo_integrals)
        call trexio_assert(rc, TREXIO_SUCCESS)
      endif

      rc = trexio_write_ao_1e_int_core_hamiltonian(f(1),ao_one_e_integrals)
    else
      print *, 'AO one-e integrals (spherical)'

      rc = trexio_write_ao_1e_int_overlap(f(1),ao_sphe_overlap)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_1e_int_kinetic(f(1),ao_sphe_kinetic_integrals)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_ao_1e_int_potential_n_e(f(1),ao_sphe_integrals_n_e)
      call trexio_assert(rc, TREXIO_SUCCESS)

      if (do_pseudo) then
        rc = trexio_write_ao_1e_int_ecp(f(1), ao_sphe_pseudo_integrals)
        call trexio_assert(rc, TREXIO_SUCCESS)
      endif

      rc = trexio_write_ao_1e_int_core_hamiltonian(f(1),ao_sphe_one_e_integrals)
    endif
    call trexio_assert(rc, TREXIO_SUCCESS)
  end if

! Two-e AO integrals
! ------------------

  if (export_ao_two_e_ints) then
    print *, 'AO two-e integrals'
    PROVIDE ao_two_e_integrals_in_map

    integer(8), parameter :: BUFSIZE=100000_8
    double precision :: eri_buffer(BUFSIZE), integral
    integer(4) :: eri_index(4,BUFSIZE)
    integer(8) :: icount, offset

    double precision, external :: get_ao_two_e_integral


    icount = 0_8
    offset = 0_8
    do l=1,ao_num
      do k=1,ao_num
        do j=l,ao_num
          do i=k,ao_num
            if (i==j .and. k<l) cycle
            if (i<j) cycle
            integral = get_ao_two_e_integral(i,j,k,l,ao_integrals_map)
            if (integral == 0.d0) cycle
            icount += 1_8
            eri_buffer(icount) = integral
            eri_index(1,icount) = int(i,4)
            eri_index(2,icount) = int(j,4)
            eri_index(3,icount) = int(k,4)
            eri_index(4,icount) = int(l,4)
            if (icount == BUFSIZE) then
              rc = trexio_write_ao_2e_int_eri(f(1), offset, icount, eri_index, eri_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
              offset += icount
              icount = 0_8
            end if
          end do
        end do
      end do
    end do

    if (icount >= 0_8) then
      rc = trexio_write_ao_2e_int_eri(f(1), offset, icount, eri_index, eri_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
    end if
  end if

! Two-e AO integrals - Cholesky
! -----------------------------

  integer(4) :: chol_index(3,BUFSIZE)
  double precision :: chol_buffer(BUFSIZE)

  if (export_ao_two_e_ints_cholesky) then
    print *, 'AO two-e integrals Cholesky'

    rc = trexio_write_ao_2e_int_eri_cholesky_num(f(1), int(cholesky_ao_num, 4))
    call trexio_assert(rc, TREXIO_SUCCESS)

    icount = 0_8
    offset = 0_8
    do k=1,cholesky_ao_num
     do j=1,ao_num
      do i=1,ao_num
         integral = cholesky_ao(i,j,k)
         if (integral == 0.d0) cycle
         icount += 1_8
         chol_buffer(icount) = integral
         chol_index(1,icount) = int(i,4)
         chol_index(2,icount) = int(j,4)
         chol_index(3,icount) = int(k,4)
         if (icount == BUFSIZE) then
           rc = trexio_write_ao_2e_int_eri_cholesky(f(1), offset, icount, chol_index, chol_buffer)
           call trexio_assert(rc, TREXIO_SUCCESS)
           offset += icount
           icount = 0_8
         end if
      end do
     end do
    end do

    if (icount > 0_8) then
      rc = trexio_write_ao_2e_int_eri_cholesky(f(1), offset, icount, chol_index, chol_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
    end if
  end if



! Molecular orbitals
! ------------------

  if (export_mos) then
    print *, 'MOs'

    rc = trexio_write_mo_type(f(1), mo_label, len(trim(mo_label)))
    call trexio_assert(rc, TREXIO_SUCCESS)

    do k=1,N_states
      rc = trexio_write_mo_num(f(k), int(mo_num, 4))
      call trexio_assert(rc, TREXIO_SUCCESS)
    enddo

    rc = trexio_write_ao_num(f(1), ao_num)
    if (export_cartesian) then
      rc = trexio_write_mo_coefficient(f(1), mo_coef)
      call trexio_assert(rc, TREXIO_SUCCESS)
    else
      rc = trexio_write_mo_coefficient(f(1), mo_sphe_coef)
      call trexio_assert(rc, TREXIO_SUCCESS)
    endif

    if ( (trim(mo_label) == 'Canonical').and. &
         (export_mo_two_e_ints_cholesky.or.export_mo_two_e_ints) ) then
      rc = trexio_write_mo_energy(f(1), fock_matrix_diag_mo)
      call trexio_assert(rc, TREXIO_SUCCESS)
    endif

    rc = trexio_write_mo_class(f(1), mo_class, len(mo_class(1)))
    call trexio_assert(rc, TREXIO_SUCCESS)
  endif

! One-e MO integrals
! ------------------

  if (export_mo_one_e_ints) then
    print *, 'MO one-e integrals'

    if (trim(basis_type) /= 'None') then
      rc = trexio_write_mo_1e_int_kinetic(f(1),mo_kinetic_integrals)
      call trexio_assert(rc, TREXIO_SUCCESS)

      rc = trexio_write_mo_1e_int_potential_n_e(f(1),mo_integrals_n_e)
      call trexio_assert(rc, TREXIO_SUCCESS)

      if (do_pseudo) then
        rc = trexio_write_mo_1e_int_ecp(f(1),mo_pseudo_integrals_local)
        call trexio_assert(rc, TREXIO_SUCCESS)
      endif
    endif

    rc = trexio_write_mo_1e_int_core_hamiltonian(f(1),mo_one_e_integrals)
    call trexio_assert(rc, TREXIO_SUCCESS)
  end if

! Two-e MO integrals
! ------------------

  if (export_mo_two_e_ints) then
    print *, 'MO two-e integrals'
    do_mo_cholesky = .False.
    if (.true.) then
      PROVIDE all_mo_integrals
    endif

    double precision, external :: mo_two_e_integral


    icount = 0_8
    offset = 0_8
    do l=1,mo_num
      do k=1,mo_num
        do j=l,mo_num
          do i=k,mo_num
            if (i==j .and. k<l) cycle
            if (i<j) cycle
            integral = mo_two_e_integral(i,j,k,l)
            if (integral == 0.d0) cycle
            icount += 1_8
            eri_buffer(icount) = integral
            eri_index(1,icount) = int(i,4)
            eri_index(2,icount) = int(j,4)
            eri_index(3,icount) = int(k,4)
            eri_index(4,icount) = int(l,4)
            if (icount == BUFSIZE) then
              rc = trexio_write_mo_2e_int_eri(f(1), offset, icount, eri_index, eri_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
              offset += icount
              icount = 0_8
            end if
          end do
        end do
      end do
    end do

    if (icount > 0_8) then
      rc = trexio_write_mo_2e_int_eri(f(1), offset, icount, eri_index, eri_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
    end if
  end if

! Two-e MO integrals - Cholesky
! -----------------------------

  if (export_mo_two_e_ints_cholesky) then
    do_mo_cholesky = .True.
    if (.true.) then
      PROVIDE all_mo_integrals
    endif
    print *, 'MO two-e integrals Cholesky'

    rc = trexio_write_mo_2e_int_eri_cholesky_num(f(1), int(cholesky_ao_num, 4))
    call trexio_assert(rc, TREXIO_SUCCESS)

    icount = 0_8
    offset = 0_8
    do k=1,cholesky_ao_num
     do j=1,mo_num
      do i=1,mo_num
         integral = cholesky_mo_transp(k,i,j)
         if (integral == 0.d0) cycle
         icount += 1_8
         chol_buffer(icount) = integral
         chol_index(1,icount) = int(i,4)
         chol_index(2,icount) = int(j,4)
         chol_index(3,icount) = int(k,4)
         if (icount == BUFSIZE) then
           rc = trexio_write_mo_2e_int_eri_cholesky(f(1), offset, icount, chol_index, chol_buffer)
           call trexio_assert(rc, TREXIO_SUCCESS)
           offset += icount
           icount = 0_8
         end if
      end do
     end do
    end do

    if (icount > 0_8) then
      rc = trexio_write_mo_2e_int_eri_cholesky(f(1), offset, icount, chol_index, chol_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
    end if
  end if


! One-e RDM
! ---------

  do k=1,N_states
    rc = trexio_write_rdm_1e(f(k),one_e_dm_mo_alpha(:,:,k) + one_e_dm_mo_beta(:,:,k))
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_rdm_1e_up(f(k),one_e_dm_mo_alpha(:,:,k))
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_rdm_1e_dn(f(k),one_e_dm_mo_beta(:,:,k))
    call trexio_assert(rc, TREXIO_SUCCESS)
  enddo


! Two-e RDM
! ---------

  if (export_rdm) then
    PROVIDE two_e_dm_mo
    print *, 'Two-e RDM'

    icount = 0_8
    offset = 0_8
    do l=1,mo_num
      do k=1,mo_num
        do j=1,mo_num
          do i=1,mo_num
            integral = two_e_dm_mo(i,j,k,l)
            if (integral == 0.d0) cycle
            icount += 1_8
            eri_buffer(icount) = integral
            eri_index(1,icount) = int(i,4)
            eri_index(2,icount) = int(j,4)
            eri_index(3,icount) = int(k,4)
            eri_index(4,icount) = int(l,4)
            if (icount == BUFSIZE) then
              rc = trexio_write_rdm_2e(f(1), offset, icount, eri_index, eri_buffer)
        call trexio_assert(rc, TREXIO_SUCCESS)
              offset += icount
              icount = 0_8
            end if
          end do
        end do
      end do
    end do

    if (icount >= 0_8) then
      rc = trexio_write_rdm_2e(f(1), offset, icount, eri_index, eri_buffer)
      call trexio_assert(rc, TREXIO_SUCCESS)
    end if
  end if


! ------------------------------------------------------------------------------

  integer(size_t) :: nint
  integer :: nint4
  integer*8, allocatable :: det_buffer(:,:,:)
  double precision, allocatable :: coef_buffer(:,:)

  do k=1, N_states
    rc = trexio_write_state_num(f(k), n_states)
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_state_id(f(k), int(k, 4))
    call trexio_assert(rc, TREXIO_SUCCESS)

    rc = trexio_write_state_file_name(f(k), filenames, len(filenames(1)))
    call trexio_assert(rc, TREXIO_SUCCESS)
  enddo

  allocate ( coef_buffer(BUFSIZE, n_states) )

  ! Measured on STO-3G H2O (2026-12-09, QP3 a6b51126 + this patch): with
  ! export_wf=F the file keeps an empty /determinant group and no
  ! determinant_list dataset (20022 B, MOs written); with export_wf=T it
  ! carries determinant_list and determinant_coefficient (24911 B). QMCkl
  ! ignores the empty group. The n_int check below never runs when F.
  if (export_wf) then

    rc = trexio_get_int64_num(f(1), nint4)
    call trexio_assert(rc, TREXIO_SUCCESS)
    nint = int(nint4, size_t)

    if (nint /= N_int) then
       print *, 'Problem with N_int'
       stop -1
    endif

    allocate ( det_buffer(nint, 2, BUFSIZE) )

    ! Determinants
    ! ------------

    icount = 0_8
    offset = 0_8
    do k=1,n_det
       icount += 1_8
       det_buffer(1:nint, 1:2, icount) = psi_det(1:N_int, 1:2, k)
       coef_buffer(icount,1:N_states) = psi_coef(k,1:N_states)
       if (icount == BUFSIZE) then
         do i=1,N_states
           rc = trexio_write_determinant_list(f(i), offset, icount, det_buffer)
           call trexio_assert(rc, TREXIO_SUCCESS)
           rc = trexio_write_determinant_coefficient(f(i), offset, icount, coef_buffer(1,i))
           call trexio_assert(rc, TREXIO_SUCCESS)
         end do
         offset += icount
         icount = 0_8
       end if
    end do

    if (icount >= 0_8) then
      do i=1,N_states
        rc = trexio_write_determinant_list(f(i), offset, icount, det_buffer)
        call trexio_assert(rc, TREXIO_SUCCESS)
        rc = trexio_write_determinant_coefficient(f(i), offset, icount, coef_buffer(1,i))
        call trexio_assert(rc, TREXIO_SUCCESS)
      end do
    end if

    deallocate ( det_buffer )

  end if

  if (export_csf) then
    ! CSFs
    ! ----

    integer :: s, bfIcfg, icsf, idx
    integer(size_t) :: ii
    integer(size_t) :: startdet, enddet
    integer, allocatable :: dc_index(:,:)
    double precision, allocatable :: dc_value(:)
    double precision               :: phasedet


    ! Write CSF coefficients
    icount = 0_8
    offset = 0_8
    do ii=1,N_csf
      icount += 1
      coef_buffer(icount,1:N_states) = psi_csf_coef(ii,1:N_states)
      if (icount == BUFSIZE) then
         do i=1,N_states
           rc = trexio_write_csf_coefficient(f(i), offset, icount, coef_buffer(1,i))
           call trexio_assert(rc, TREXIO_SUCCESS)
         end do
         offset += icount
         icount = 0_8
      endif
    enddo

    if (icount >= 0_8) then
      do i=1,N_states
        rc = trexio_write_csf_coefficient(f(i), offset, icount, coef_buffer(1,i))
        call trexio_assert(rc, TREXIO_SUCCESS)
      end do
    end if

! TODO: activate with TREXIO 2.6
!    do i=1,N_states
!      rc = trexio_write_csf_num(f(i), N_csf)
!    enddo

    icount = 0_8
    rc = trexio_read_csf_num_64(f(1), icount)

    ! Write CSF to determinant mapping
    allocate (dc_index(2,BUFSIZE))
    allocate (dc_value(BUFSIZE))

    integer(size_t) :: i_cfg, i_csf
    integer(size_t) :: i_det
    double precision, allocatable :: tmp(:,:)
    double precision :: c
    allocate(tmp(n_det_per_config_max,n_det_per_config_max))

    icount = 0_8
    offset = 0_8

    do i_cfg=1,N_configuration

      call get_det_csf_transformation(tmp, size(tmp,1), i_cfg)

      do i_csf=psi_configuration_to_psi_csf(1,i_cfg), psi_configuration_to_psi_csf(2,i_cfg)

        do i=psi_configuration_to_psi_det(1,i_cfg), psi_configuration_to_psi_det(2,i_cfg)
          c = tmp(i - psi_configuration_to_psi_det(1,i_cfg)+1, &
                  i_csf - psi_configuration_to_psi_csf(1,i_cfg)+1)
          if (dabs(c) > 1.d-12) then
            i_det = psi_configuration_to_psi_det_data(i)
            icount += 1_8
            dc_index(1,icount) = int(i_csf, 4)
            dc_index(2,icount) = int(i_det, 4)
            dc_value(icount) = c
            if (icount == BUFSIZE) then
              do ii=1,N_states
                rc = trexio_write_csf_det_coefficient(f(ii), offset, icount, dc_index, &
                            dc_value)
        call trexio_assert(rc, TREXIO_SUCCESS)
                offset += icount
                icount = 0_8
              end do
            end if
          endif
        end do
      end do
    enddo

    if (icount > 0_8) then
      do i=1,N_states
        rc = trexio_write_csf_det_coefficient(f(i), offset, icount, dc_index, dc_value)
        call trexio_assert(rc, TREXIO_SUCCESS)
      end do
    end if

    deallocate (dc_index)
    deallocate (dc_value)

  endif

  deallocate ( coef_buffer )

  ! ---------------------------------------

  do k=1,N_states
    rc = trexio_close(f(k))
    call trexio_assert(rc, TREXIO_SUCCESS)
  enddo

end


! -*- mode: f90 -*-
