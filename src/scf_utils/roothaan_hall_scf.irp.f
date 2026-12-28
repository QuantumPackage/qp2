use sizet

subroutine Roothaan_Hall_SCF(status, reason)
 use sizet

BEGIN_DOC
! Roothaan-Hall algorithm for SCF Hartree-Fock calculation
END_DOC

  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  use c_functions, only: qp_epoch_c
  implicit none

  character(len=*), intent(out) :: status, reason
  integer                        :: json_status
  logical                        :: stop_requested
  double precision               :: energy_SCF,energy_SCF_previous,Delta_energy_SCF
  double precision               :: max_error_DIIS,max_error_DIIS_alpha,max_error_DIIS_beta
  double precision, allocatable  :: Fock_matrix_DIIS(:,:,:),error_matrix_DIIS(:,:,:)

  integer                        :: iteration_SCF,dim_DIIS,index_dim_DIIS

  ! Maximum number of level-shift retries of one SCF step
  integer                        :: n_level_shift_try

  logical                        :: converged,ok_DIIS
  integer(size_t)                :: i,j,m
  logical, external              :: qp_stop
  double precision, allocatable :: mo_coef_save(:,:), S(:,:)

  integer                        :: nhist
  integer, allocatable           :: h_dim(:), h_conv(:)
  double precision               :: wt, mem
  double precision, allocatable  :: h_e(:), h_de(:), h_diis(:), &
                                    h_shift(:), h_wall(:), h_mem(:), &
                                    h_epoch(:)

  PROVIDE ao_md5 mo_occ level_shift

  if (max_dim_DIIS < 1) then
    write(6,*) 'Error: scf_utils/max_dim_diis must be >= 1; got ', &
        max_dim_DIIS
    stop 1
  endif

  allocate(mo_coef_save(ao_num,mo_num),                          &
      Fock_matrix_DIIS (ao_num,ao_num,max_dim_DIIS),                 &
      error_matrix_DIIS(ao_num,ao_num,max_dim_DIIS)                  &
      )

  allocate(h_e(max(n_it_SCF_max,1)), h_de(max(n_it_SCF_max,1)), &
      h_diis(max(n_it_SCF_max,1)), h_shift(max(n_it_SCF_max,1)), &
      h_wall(max(n_it_SCF_max,1)), h_mem(max(n_it_SCF_max,1)), &
      h_epoch(max(n_it_SCF_max,1)), h_dim(max(n_it_SCF_max,1)), &
      h_conv(max(n_it_SCF_max,1)))
  nhist = 0

  Fock_matrix_DIIS = 0.d0
  error_matrix_DIIS = 0.d0
  mo_coef_save = 0.d0

  call write_time(6)

  print*,'Energy of the guess = ',SCF_energy
  write(6,'(A4, 1X, A16, 1X, A16, 1X, A16, 1X, A16)')  &
    '====','================','================','================','================'
  write(6,'(A4, 1X, A16, 1X, A16, 1X, A16, 1X, A16)')  &
    '  N ', 'Energy  ', 'Energy diff  ',  'DIIS error  ', 'Level shift   '
  write(6,'(A4, 1X, A16, 1X, A16, 1X, A16, 1X, A16)')  &
    '====','================','================','================','================'

! Initialize energies and density matrices
  energy_SCF_previous = SCF_energy
  Delta_energy_SCF    = 1.d0
  iteration_SCF       = 0
  dim_DIIS            = 0
  index_dim_DIIS      = 0
  max_error_DIIS      = 1.d0
  n_level_shift_try   = 5


!
! Start of main SCF loop
!
  PROVIDE FPS_SPF_matrix_AO Fock_matrix_AO 

  ! Initialize MO to run IMOM
  if(do_mom)then
     call initialize_mo_coef_begin_iteration
  endif
  
  converged = .False.
  stop_requested = .False.
  do while ( .not.converged .and. (iteration_SCF < n_it_SCF_max) )

! Increment cycle number

    iteration_SCF += 1
    if(frozen_orb_scf)then
     call initialize_mo_coef_begin_iteration
    endif

! DIIS: store the Fock and error matrices of this iteration in a ring buffer.
! dim_DIIS counts the stored pairs and index_dim_DIIS is the slot of the most
! recent one, so both advance together: the increment is inside the branch,
! and the slot follows its own counter instead of iteration_SCF, so the
! stored pairs are always contiguous in the ring.

    if ( (scf_algorithm == 'DIIS').and.(dabs(Delta_energy_SCF) > 1.d-10) )  then

      dim_DIIS = min(dim_DIIS+1,max_dim_DIIS)
      index_dim_DIIS = mod(index_dim_DIIS,max_dim_DIIS)+1

      ! Store Fock and error matrices at each iteration
      do j=1,ao_num
        do i=1,ao_num
          Fock_matrix_DIIS (i,j,index_dim_DIIS) = Fock_matrix_AO(i,j)
          error_matrix_DIIS(i,j,index_dim_DIIS) = FPS_SPF_matrix_AO(i,j)
        enddo
      enddo

      ! Compute the extrapolated Fock matrix

      call extrapolate_Fock_matrix(                                    &
          error_matrix_DIIS,Fock_matrix_DIIS,                          &
          Fock_matrix_AO,int(size(Fock_matrix_AO,1),size_t), &
          index_dim_DIIS,dim_DIIS,ok_DIIS                              &
          )

      if (ok_DIIS) then
        Fock_matrix_AO_alpha = Fock_matrix_AO*0.5d0
        Fock_matrix_AO_beta  = Fock_matrix_AO*0.5d0
        TOUCH Fock_matrix_AO_alpha Fock_matrix_AO_beta
      else
        ! Singular DIIS system: drop the history and keep the Fock matrix of
        ! this iteration, which extrapolate_Fock_matrix left untouched.
        dim_DIIS = 0
        index_dim_DIIS = 0
        Fock_matrix_DIIS  = 0.d0
        error_matrix_DIIS = 0.d0
      endif

   endif
!   Keep the MOs of the previous iteration: the level-shift retry below
!   restarts from that density, not from the uphill one.

    mo_coef_save(1:ao_num,1:mo_num) = mo_coef(1:ao_num,1:mo_num)
    MO_coef = eigenvectors_Fock_matrix_MO
    if(do_mom)then
       call reorder_mo_max_overlap
    endif
    if(frozen_orb_scf)then
      call reorder_core_orb
      call initialize_mo_coef_begin_iteration
    endif

    TOUCH MO_coef
!   Calculate error vectors

    max_error_DIIS = maxval(Abs(FPS_SPF_Matrix_MO))

!   SCF energy

    energy_SCF = SCF_energy
    Delta_Energy_SCF = energy_SCF - energy_SCF_previous

!   If the step raised the energy, retry it from the same density with a
!   temporary level shift, increasing the shift until the step is downhill
!   again. The shift is a trial device: it is restored to its input value
!   before leaving the block, so it never perturbs the converged MOs.

    if (.not.do_mom) then
       double precision :: level_shift_save
       integer          :: n_retry
       level_shift_save = level_shift
       n_retry = 0
       do while (Delta_energy_SCF > 0.d0 .and. n_retry < n_level_shift_try)
          n_retry = n_retry + 1
          mo_coef(1:ao_num,1:mo_num) = mo_coef_save
          if (level_shift <= .1d0) then
             level_shift = 1.d0
          else
             level_shift = level_shift * 3.0d0
          endif
          TOUCH mo_coef level_shift
          mo_coef(1:ao_num,1:mo_num) = eigenvectors_Fock_matrix_MO(1:ao_num,1:mo_num)
          if(frozen_orb_scf)then
             call reorder_core_orb
             call initialize_mo_coef_begin_iteration
          endif
          TOUCH mo_coef
          energy_SCF = SCF_energy
          Delta_Energy_SCF = energy_SCF - energy_SCF_previous
          max_error_DIIS = maxval(Abs(FPS_SPF_Matrix_MO))
       enddo
       if (n_retry == n_level_shift_try .and. Delta_Energy_SCF > 0.d0) then
          write(6,'(A,I2,A)') ' Level shift: no downhill step after ', &
             n_retry, ' tries, keeping the last one'
       endif
       if (n_retry > 0) then
          level_shift = level_shift_save
          SOFT_TOUCH level_shift
       endif
    endif
    energy_SCF_previous = energy_SCF

    converged = ( (max_error_DIIS <= threshold_DIIS_nonzero) .and. &
                  (dabs(Delta_energy_SCF) <= thresh_SCF) )

!   Print results at the end of each iteration

    write(6,'(I4, 1X, F16.10, 1X, F16.10, 1X, F16.10, 1X, F16.10, 1X, I3)')  &
      iteration_SCF, energy_SCF, Delta_energy_SCF, max_error_DIIS, level_shift, dim_DIIS

!   Keep the history in memory even when JSON publication is unavailable.

    nhist = nhist + 1
    h_e(nhist)     = energy_SCF
    h_de(nhist)    = Delta_energy_SCF
    h_diis(nhist)  = max_error_DIIS
    h_shift(nhist) = level_shift
    h_dim(nhist)   = dim_DIIS
    h_conv(nhist)  = merge(1,0,converged)
    h_epoch(nhist) = qp_epoch_c()
    call wall_time(wt)
    h_wall(nhist)  = wt - human_t0
    call resident_memory(mem)
    h_mem(nhist)   = mem

!   Publish the current values and the complete history atomically.

    call json_txn_begin(json_status)
    if (json_status == 0) then
      call json_add('/results/scf/iteration', iteration_SCF)
      call json_add('/results/scf/energy', energy_SCF)
      call json_add('/results/scf/delta_energy', Delta_energy_SCF)
      call json_add('/results/scf/max_error_diis', max_error_DIIS)
      call json_add('/results/scf/level_shift', level_shift)
      call json_add('/results/scf/dim_diis', dim_DIIS)
      call json_add('/results/scf/converged', converged)
      call json_add('/results/scf/history/energy', h_e(1:nhist))
      call json_add('/results/scf/history/delta_energy', h_de(1:nhist))
      call json_add('/results/scf/history/max_error_diis', h_diis(1:nhist))
      call json_add('/results/scf/history/level_shift', h_shift(1:nhist))
      call json_add('/results/scf/history/dim_diis', h_dim(1:nhist))
      call json_add('/results/scf/history/converged', h_conv(1:nhist))
      call json_add('/results/scf/history/epoch', h_epoch(1:nhist))
      call json_add('/results/scf/history/wall_time', h_wall(1:nhist))
      call json_add('/results/scf/history/memory', h_mem(1:nhist))
      call json_txn_commit('/results/scf', iteration_SCF, nhist, converged, &
          json_status)
      if (json_status /= 0) then
        call json_txn_abort(json_status)
        nhist = nhist - 1
      endif
    else
      ! Do not republish an uncommitted iteration in a later history.
      nhist = nhist - 1
    endif

    if (Delta_energy_SCF < 0.d0) then
      call save_mos
    endif

    if (qp_stop()) then
      stop_requested = .True.
      exit
    endif

  enddo

  if (.not. stop_requested) then
    stop_requested = qp_stop()
  endif
  if (stop_requested) then
    status = 'stopped'
    reason = 'qp_stop'
  else if (converged) then
    status = 'completed'
    reason = ''
  else
    status = 'failed'
    reason = 'max_iterations'
  endif

 if (iteration_SCF < n_it_SCF_max) then
   mo_label = 'Canonical'
   if (do_mom) then
     mo_label = 'MOM'
   endif
 endif
!
! End of Main SCF loop
!

  write(6,'(A4, 1X, A16, 1X, A16, 1X, A16, 1X, A16)')  &
    '====','================','================','================','================'
  write(6,*)
  if (converged) then
    write(6,*) 'SCF converged'
    call sleep(1)   ! When too fast, the MOs aren't saved.
  endif


  if(.not.frozen_orb_scf)then
   mo_coef(1:ao_num,1:mo_num) = eigenvectors_Fock_matrix_MO(1:ao_num,1:mo_num)
!   call mo_as_eigvectors_of_mo_matrix(Fock_matrix_mo,size(Fock_matrix_mo,1), &
!        size(Fock_matrix_mo,2),mo_label,1,.true.)
   call restore_symmetry(int(ao_num, size_t), int(mo_num, size_t), &
       mo_coef, int(size(mo_coef,1), size_t), 1.d-10)
   call orthonormalize_mos
  endif


  ! Identify degenerate MOs and combine them to force them to be on the axes
  if (do_mom.eqv..False. .and.frozen_orb_scf.eqv..False.) then
    allocate(S(ao_num,ao_num))
    i=1
    do while (i<mo_num)
      j=i+1
      m=1
      do while ( (fock_matrix_diag_mo(j)-fock_matrix_diag_mo(i) < 1.d-5) )
        j += 1
        m += 1
        if (j > mo_num) exit
      enddo
      if (m>1) then
        call dgemm('N','T',int(ao_num,4),int(ao_num,4),int(m,4), 1.d0, &
            mo_coef(1,i),int(size(mo_coef,1),4), &
            mo_coef(1,i),int(size(mo_coef,1),4), 0.d0, &
            S,int(size(S,1),4))
        call pivoted_cholesky( S, m, -1.d0, int(ao_num,size_t), mo_coef(1,i))
      endif
      i = j
    enddo
  endif

  if(do_mom)then
     call reorder_mo_max_overlap
  end if
  if(frozen_orb_scf)then
     call reorder_core_orb
  endif
  TOUCH mo_coef

  ! The table is printed by the program, which knows the point group
  ! (scf_utils must not depend on symmetry_mo). Fock_matrix_diag_mo is
  ! named after TOUCH mo_coef, exactly as the old print loop was, so the
  ! rebuild cost is unchanged. The energies are kept in the EZFIO, in the
  ! order of the MOs that save_mos writes just below, so that qp_edit can
  ! show them next to the irrep.
  call ezfio_set_mo_basis_mo_energy(Fock_matrix_diag_mo)


  call save_mos

  call write_double(6, Energy_SCF, 'SCF energy')

  call write_time(6)

end

subroutine extrapolate_Fock_matrix(               &
           error_matrix_DIIS,Fock_matrix_DIIS,    &
           Fock_matrix_AO_,size_Fock_matrix_AO,   &
           index_dim_DIIS,dim_DIIS,ok_DIIS        &
           )
 use sizet

BEGIN_DOC
! Compute the extrapolated Fock matrix using the DIIS procedure.
!
! The `dim_DIIS` stored pairs live in a ring buffer of size `max_dim_diis`
! whose most recent slot is `index_dim_DIIS`. On return `ok_DIIS` is true and
! `Fock_matrix_AO_` holds the extrapolated Fock matrix, or `ok_DIIS` is false
! and `Fock_matrix_AO_` is left untouched because the DIIS linear system is
! singular.
END_DOC

  implicit none

  integer,intent(in)            :: index_dim_DIIS, dim_DIIS
  integer(size_t),intent(in)    :: size_Fock_matrix_AO
  double precision,intent(in)   :: Fock_matrix_DIIS(ao_num,ao_num,max_dim_diis), &
                                   error_matrix_DIIS(ao_num,ao_num,max_dim_diis)
  double precision,intent(inout):: Fock_matrix_AO_(size_Fock_matrix_AO,ao_num)
  logical,intent(out)           :: ok_DIIS

  double precision,allocatable  :: B_matrix_DIIS(:,:),X_vector_DIIS(:)
  double precision,allocatable  :: C_vector_DIIS(:), AF(:,:)
  double precision,allocatable  :: scratch(:,:)
  integer, allocatable          :: iwork(:), ipiv(:)
  integer                       :: slot_DIIS(max_dim_diis)
  integer(size_t)               :: i,j,k,l
  integer                       :: ks,i_DIIS,j_DIIS
  double precision              :: rcond, anorm
  double precision, external    :: dlange
  integer                       :: lwork, info

  ok_DIIS = .false.

  if (dim_DIIS < 1) then
    return
  endif

  allocate(                               &
    B_matrix_DIIS(dim_DIIS+1,dim_DIIS+1), &
    X_vector_DIIS(dim_DIIS+1),            &
    C_vector_DIIS(dim_DIIS+1),            &
    AF(dim_DIIS+1,dim_DIIS+1),            &
    ipiv(dim_DIIS+1),                     &
    iwork(2*(dim_DIIS+1))                 &
  )

! Slot of the k-th most recent stored pair in the ring buffer (k=1 is the
! most recent one). The B matrix and the extrapolation below both use this
! mapping, so a coefficient is always paired with the Fock matrix whose
! error vector produced it.

  do ks=1,dim_DIIS
    slot_DIIS(ks) = modulo(index_dim_DIIS-ks,max_dim_diis)+1
  enddo

  ! Compute the matrices B and X
  B_matrix_DIIS(:,:) = 0.d0
  do j=1,dim_DIIS
    j_DIIS = slot_DIIS(j)

    do i=1,dim_DIIS
      i_DIIS = slot_DIIS(i)

      ! Compute product of two errors vectors
      do l=1,ao_num
        do k=1,ao_num
          B_matrix_DIIS(i,j) = B_matrix_DIIS(i,j) + &
            error_matrix_DIIS(k,l,i_DIIS) * error_matrix_DIIS(k,l,j_DIIS)
        enddo
      enddo

    enddo
  enddo

! Pad B matrix and build the X matrix

  C_vector_DIIS(:) = 0.d0
  do i=1,dim_DIIS
    B_matrix_DIIS(i,dim_DIIS+1) = -1.d0
    B_matrix_DIIS(dim_DIIS+1,i) = -1.d0
  enddo
  C_vector_DIIS(dim_DIIS+1) = -1.d0

! Estimate condition number of B

  lwork = max((dim_DIIS+1)**2, (dim_DIIS+1)*5)
  allocate(scratch(lwork,1))
  scratch(:,1) = 0.d0

  anorm = dlange('1', dim_DIIS+1, dim_DIIS+1, B_matrix_DIIS, &
              size(B_matrix_DIIS,1), scratch(1,1))

  AF(:,:) = B_matrix_DIIS(:,:)
  call dgetrf(dim_DIIS+1,dim_DIIS+1,AF,size(AF,1),ipiv,info)
  if (info /= 0) then
    deallocate(B_matrix_DIIS,X_vector_DIIS,C_vector_DIIS,AF,ipiv,iwork,scratch)
    return
  endif

  call dgecon( '1', dim_DIIS+1, AF, &
    size(AF,1), anorm, rcond, scratch, iwork, info )
  if (info /= 0) then
    deallocate(B_matrix_DIIS,X_vector_DIIS,C_vector_DIIS,AF,ipiv,iwork,scratch)
    return
  endif

 if (rcond < 1.d-14) then
   deallocate(B_matrix_DIIS,X_vector_DIIS,C_vector_DIIS,AF,ipiv,iwork,scratch)
   return
 endif

! Solve the linear system C = B.X

  X_vector_DIIS = C_vector_DIIS
  call dgesv ( dim_DIIS+1 , 1, B_matrix_DIIS, size(B_matrix_DIIS,1), &
      ipiv , X_vector_DIIS , size(X_vector_DIIS,1), info)

  if(info < 0) then
    deallocate(B_matrix_DIIS,X_vector_DIIS,C_vector_DIIS,AF,ipiv,iwork,scratch)
    print *, 'bug in DIIS'
    stop -1
  endif

  ! Compute extrapolated Fock matrix

  !$OMP PARALLEL DO PRIVATE(i,j,k) DEFAULT(SHARED) if (ao_num > 200)
  do j=1,ao_num
    do i=1,ao_num
      Fock_matrix_AO_(i,j) = 0.d0
    enddo
    do k=1,dim_DIIS
      if (dabs(X_vector_DIIS(k)) < 1.d-10) cycle
      do i=1,ao_num
        ! FPE here
        Fock_matrix_AO_(i,j) = Fock_matrix_AO_(i,j) +            &
            X_vector_DIIS(k)*Fock_matrix_DIIS(i,j,slot_DIIS(k))
      enddo
    enddo
  enddo
  !$OMP END PARALLEL DO

  deallocate(B_matrix_DIIS,X_vector_DIIS,C_vector_DIIS,AF,ipiv,iwork,scratch)

  ok_DIIS = .true.

end
