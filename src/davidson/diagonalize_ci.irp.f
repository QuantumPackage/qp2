use sizet

BEGIN_PROVIDER [ double precision, CI_energy, (N_states_diag) ]
  implicit none
  BEGIN_DOC
  ! :c:data:`n_states` lowest eigenvalues of the |CI| matrix
  END_DOC

  integer(size_t)                :: j, nirr
  integer, allocatable           :: irlab(:), irdom(:)
  double precision, allocatable  :: irpur(:)
  logical                        :: have_irr
  logical, external              :: pg_state_irreps_vec
  character*(8)                  :: st
  call write_time(6)
  do j=1,min(N_det,N_states_diag)
    CI_energy(j) = CI_electronic_energy(j) + nuclear_repulsion
  enddo
  ! Labels of the vectors just diagonalized: psi_coef is still the previous
  ! iteration's, it is overwritten only by diagonalize_CI once this provider
  ! has been built.
  nirr = min(N_det, N_states)
  allocate(irlab(nirr), irdom(nirr), irpur(nirr))
  have_irr = pg_state_irreps_vec(int(nirr,4), CI_eigenvectors, &
       int(size(CI_eigenvectors,1), size_t), irlab, irdom, irpur)
  do j=1,min(N_det,N_states)
    write(st,'(I4)') j
    call write_double(6,CI_energy(j),'Energy of state '//trim(st))
    call write_double(6,CI_s2(j),'S^2 of state '//trim(st))
    if (have_irr) then
      call pg_write_state_irrep(6, int(j,4), irlab(j), irdom(j), irpur(j))
    endif
  enddo
  deallocate(irlab, irdom, irpur)

END_PROVIDER

 BEGIN_PROVIDER [ double precision, CI_electronic_energy, (N_states_diag) ]
&BEGIN_PROVIDER [ double precision, CI_eigenvectors, (N_det,N_states_diag) ]
&BEGIN_PROVIDER [ double precision, CI_s2, (N_states_diag) ]
&BEGIN_PROVIDER [ logical, CI_converged ]
   BEGIN_DOC
   ! Eigenvectors/values of the |CI| matrix and its convergence status
   END_DOC
   implicit none
   double precision               :: ovrlp,u_dot_v
   integer                        :: i_good_state
   integer(size_t), allocatable   :: index_good_state_array(:)
   logical, allocatable           :: good_state_array(:)
   double precision, allocatable  :: s2_values_tmp(:)
   integer                        :: i_other_state
   double precision, allocatable  :: eigenvectors(:,:), eigenvalues(:), H_prime(:,:)
   integer                        :: i_state
   double precision               :: e_0
   integer(size_t)                :: i,j,k
   double precision, allocatable  :: s2_eigvalues(:)
   double precision, allocatable  :: e_array(:)
   integer(size_t), allocatable   :: iorder(:)
   integer(size_t)                :: nslot, iord
   integer, allocatable           :: lab(:), lab_dom(:)
   double precision, allocatable  :: lab_pur(:), eig_tmp(:,:), s2_tmp(:)
   logical, allocatable           :: allowed(:)
   logical, external              :: pg_labels_usable
   logical                        :: converged
   logical                        :: do_csf

   PROVIDE threshold_davidson nthreads_davidson
   CI_converged = .false.
   ! Guess values for the "N_states" states of the |CI| eigenvectors
   do j=1,min(N_states,N_det)
     do i=1,N_det
       CI_eigenvectors(i,j) = psi_coef(i,j)
     enddo
   enddo

   do j=min(N_states,N_det)+1,N_states_diag
     do i=1,N_det
       CI_eigenvectors(i,j) = 0.d0
     enddo
   enddo

   do_csf = s2_eig .and. only_expected_s2 .and. csf_based

   ! The CSF solver returns no S^2 and its own idea of the state order; the
   ! selection is not defined for it, and one line says so. It is checked here,
   ! before the branch, so the Lapack path cannot quietly select without the
   ! message.
   if (pg_irrep_filter .and. do_csf) then
     if (mpi_master) then
       write(6,'(A)') 'symmetry: irrep_states is ignored when csf_based is true'
     endif
   endif

   if (diag_algorithm == "Davidson") then

    if (do_csf) then
       call davidson_diag_H_csf(psi_det, CI_eigenvectors, &
                                int(size(CI_eigenvectors,1),size_t), &
                                CI_electronic_energy, N_det, N_csf, &
                                int(min(N_det,N_states),4), int(min(N_det,N_states_diag),4), &
                                N_int, 0, converged)
     else
       call davidson_diag_HS2(psi_det, CI_eigenvectors, CI_s2, &
                              int(size(CI_eigenvectors,1),size_t), &
                              CI_electronic_energy, N_det, &
                              int(min(N_det,N_states),4), int(min(N_det,N_states_diag),4), &
                              N_int, 0, converged)
     endif

     integer :: N_states_diag_save
     N_states_diag_save = N_states_diag
     do while (.not.converged)
        double precision, allocatable :: CI_electronic_energy_tmp (:)
        double precision, allocatable :: CI_eigenvectors_tmp (:,:)
        double precision, allocatable :: CI_s2_tmp (:)

        N_states_diag  *= 2
        TOUCH N_states_diag

        if (do_csf) then

          allocate (CI_electronic_energy_tmp (N_states_diag) )
          allocate (CI_eigenvectors_tmp (N_det,N_states_diag) )

          CI_electronic_energy_tmp(1:N_states_diag_save) = CI_electronic_energy(1:N_states_diag_save)
          CI_eigenvectors_tmp(1:N_det,1:N_states_diag_save) = CI_eigenvectors(1:N_det,1:N_states_diag_save)

          call davidson_diag_H_csf(psi_det, CI_eigenvectors_tmp, &
                                   int(size(CI_eigenvectors_tmp,1),size_t), &
                                   CI_electronic_energy_tmp, N_det, N_csf, &
                                   int(min(N_det,N_states),4), &
                                   int(min(N_det,N_states_diag),4), N_int, 0, &
                                   converged)

          CI_electronic_energy(1:N_states_diag_save) = CI_electronic_energy_tmp(1:N_states_diag_save)
          CI_eigenvectors(1:N_det,1:N_states_diag_save) = CI_eigenvectors_tmp(1:N_det,1:N_states_diag_save)

          deallocate (CI_electronic_energy_tmp)
          deallocate (CI_eigenvectors_tmp)

        else

          allocate (CI_electronic_energy_tmp (N_states_diag) )
          allocate (CI_eigenvectors_tmp (N_det,N_states_diag) )
          allocate (CI_s2_tmp (N_states_diag) )

          CI_electronic_energy_tmp(1:N_states_diag_save) = CI_electronic_energy(1:N_states_diag_save)
          CI_eigenvectors_tmp(1:N_det,1:N_states_diag_save) = CI_eigenvectors(1:N_det,1:N_states_diag_save)
          CI_s2_tmp(1:N_states_diag_save) = CI_s2(1:N_states_diag_save)

          call davidson_diag_HS2(psi_det, CI_eigenvectors_tmp, CI_s2_tmp, &
                                 int(size(CI_eigenvectors_tmp,1),size_t), &
                                 CI_electronic_energy_tmp, N_det, &
                                 int(min(N_det,N_states),4), &
                                 int(min(N_det,N_states_diag),4), N_int, 0, converged)

          CI_electronic_energy(1:N_states_diag_save) = CI_electronic_energy_tmp(1:N_states_diag_save)
          CI_eigenvectors(1:N_det,1:N_states_diag_save) = CI_eigenvectors_tmp(1:N_det,1:N_states_diag_save)
          CI_s2(1:N_states_diag_save) = CI_s2_tmp(1:N_states_diag_save)

          deallocate (CI_electronic_energy_tmp)
          deallocate (CI_eigenvectors_tmp)
          deallocate (CI_s2_tmp)

        endif

     enddo

     if (N_states_diag > N_states_diag_save) then
       N_states_diag = N_states_diag_save
       TOUCH N_states_diag
     endif
     CI_converged = converged

   else if (diag_algorithm == "Lapack") then

     print *,  'Diagonalization of H using Lapack'
     allocate (eigenvectors(size(H_matrix_all_dets,1),N_det))
     allocate (eigenvalues(N_det))

     if (s2_eig) then

       double precision, parameter :: alpha = 0.1d0
       allocate (H_prime(N_det,N_det) )

       H_prime(1:N_det,1:N_det) = H_matrix_all_dets(1:N_det,1:N_det) +  &
         alpha * S2_matrix_all_dets(1:N_det,1:N_det)

       do j=1,N_det
         H_prime(j,j) = H_prime(j,j) - alpha*expected_s2
       enddo

       call lapack_diag(eigenvalues, eigenvectors, H_prime, &
                        int(size(H_prime,1),size_t), N_det)
       call nullify_small_elements(N_det,N_det,eigenvectors, &
            int(size(eigenvectors,1), size_t),1.d-12)

       CI_electronic_energy(:) = 0.d0
       i_state = 0

       allocate (s2_eigvalues(N_det))
       allocate(index_good_state_array(N_det),good_state_array(N_det))

       good_state_array = .False.
       call u_0_S2_u_0(s2_eigvalues,eigenvectors,N_det,psi_det,N_int,&
         int(N_det,4),int(size(eigenvectors,1),size_t))

       if (state_following) then
         if (.not. only_expected_s2) then
           print*,''
           print*,'!!! State following only available with only_expected_s2 = .True. !!!'
           STOP
         endif
         if (N_det < N_states) then
           print*,''
           print*,'!!! State following requires at least N_states determinants to be activated !!!'
           STOP
         endif
       endif

       if (state_following .and. only_expected_s2) then

         integer(size_t) :: state(N_states), idx
         integer :: l
         double precision :: omax
         double precision, allocatable :: overlp(:)
         logical :: used
         logical, allocatable :: ok(:)

         allocate(overlp(N_det), ok(N_det))

         i_state = 0
         state = 0
         do l = 1, N_states

           ! Overlap wrt each state
           overlp = 0d0
           do k = 1, N_det
             do i = 1, N_det
               overlp(k) = overlp(k) + psi_coef(i,l) * eigenvectors(i,k)
             enddo
           enddo

           ! Idx of the state with the maximum overlap not already "used"
           omax = 0d0
           idx = 0
           do k = 1, N_det

             ! Already used ?
             used = .False.
             do i = 1, N_states
               if (state(i) == k) then
                 used = .True.
               endif
             enddo

             ! Maximum overlap
             if (dabs(overlp(k)) > omax .and. .not. used) then
               if (dabs(s2_eigvalues(k)-expected_s2) > 0.5d0) cycle
               omax = dabs(overlp(k))
               idx = k
             endif
           enddo

           state(l) = idx
           i_state +=1
         enddo

         deallocate(overlp, ok)

         do i = 1, i_state
           index_good_state_array(i) = state(i)
           good_state_array(i) = .True.
         enddo

       else if (only_expected_s2) then

         do j=1,N_det
           ! Select at least n_states states with S^2 values closed to "expected_s2"
           if(dabs(s2_eigvalues(j)-expected_s2).le.0.5d0)then
             i_state +=1
             index_good_state_array(i_state) = j
             good_state_array(j) = .True.
           endif

           if(i_state.eq.N_states) then
             exit
           endif
         enddo

       else

         do j=1,N_det
           index_good_state_array(j) = j
           good_state_array(j) = .True.
         enddo

       endif

       if(i_state .ne.0)then

         ! Fill the first "i_state" states that have a correct S^2 value
         do j = 1, i_state
           do i=1,N_det
             CI_eigenvectors(i,j) = eigenvectors(i,index_good_state_array(j))
           enddo
           CI_electronic_energy(j) = eigenvalues(index_good_state_array(j))
           CI_s2(j) = s2_eigvalues(index_good_state_array(j))
         enddo

         i_other_state = 0
         do j = 1, N_det
           if(good_state_array(j))cycle
           i_other_state +=1
           if(i_state+i_other_state.gt.n_states_diag)then
             exit
           endif
           do i=1,N_det
             CI_eigenvectors(i,i_state+i_other_state) = eigenvectors(i,j)
           enddo
           CI_electronic_energy(i_state+i_other_state) = eigenvalues(j)
           CI_s2(i_state+i_other_state) = s2_eigvalues(j)
         enddo

       else
         print*,''
         print*,'!!!!!!!!   WARNING  !!!!!!!!!'
         print*,'  Within the ',N_det,'determinants selected'
         print*,'  and the ',N_states_diag,'states requested'
         print*,'  We did not find only states with S^2 values close to ',expected_s2
         print*,'  You should consider more states, or change s2_eig, or just enlarge the CI space'
         print*,'!!!!!!!!   WARNING  !!!!!!!!!'
         print*,''

         do j=1,min(N_states_diag,N_det)
           do i=1,N_det
             CI_eigenvectors(i,j) = eigenvectors(i,j)
           enddo
           CI_electronic_energy(j) = eigenvalues(j)
           CI_s2(j) = s2_eigvalues(j)
         enddo
       endif

       deallocate(index_good_state_array,good_state_array)
       deallocate(s2_eigvalues)

     else

       call lapack_diag(eigenvalues,eigenvectors,                    &
           H_matrix_all_dets,int(size(H_matrix_all_dets,1),size_t),N_det)
       CI_electronic_energy(:) = 0.d0
       call u_0_S2_u_0(CI_s2,eigenvectors,N_det,psi_det,N_int,       &
           int(min(N_det,N_states_diag),4),int(size(eigenvectors,1),size_t))

       ! Select the "N_states_diag" states of lowest energy
       do j=1,min(N_det,N_states_diag)
         do i=1,N_det
           CI_eigenvectors(i,j) = eigenvectors(i,j)
         enddo
         CI_electronic_energy(j) = eigenvalues(j)
       enddo

     endif

     do k=1,N_states_diag
       CI_electronic_energy(k) = 0.d0
       do j=1,N_det
         do i=1,N_det
           CI_electronic_energy(k) +=                                &
               CI_eigenvectors(i,k) * CI_eigenvectors(j,k) *         &
               H_matrix_all_dets(i,j)
         enddo
       enddo
     enddo

     deallocate(eigenvectors,eigenvalues)
     CI_converged = .true.
   endif

   ! Irrep selection: one pass over the computed states, in both branches.
   ! It only permutes columns that were diagonalized, so it cannot change the
   ! convergence of the Davidson iteration or the states themselves.
   if (pg_irrep_filter .and. .not. do_csf) then
     if (pg_labels_usable()) then
       ! Lapack returns exact eigenvectors for every retained column, so the
       ! selection may look past the N_states requested. Davidson converges
       ! only those N_states; the columns beyond are unconverged Ritz vectors
       ! and selecting one is a bug, not a filter.
       if (diag_algorithm == "Lapack") then
         nslot = min(N_det, N_states_diag)
       else
         nslot = min(N_det, N_states)
       endif
       allocate(lab(nslot), lab_dom(nslot), lab_pur(nslot), allowed(nslot))
       allocate(iorder(nslot), e_array(nslot), s2_tmp(nslot))
       ! Exact labels, the same weights the report prints: a state of a
       ! degenerate irrep is selected on its projector weight, not on a
       ! determinant sum that would answer 0 for it.
       call pg_state_labels_exact(N_det, CI_eigenvectors, &
            int(size(CI_eigenvectors,1),size_t), int(nslot,4), lab, lab_dom, lab_pur)
       allowed(:) = .true.
       call pg_state_apply(lab, int(nslot,4), allowed)
       iord = 0
       do j = 1, nslot
         if (allowed(j)) then
           iord += 1
           iorder(iord) = j
         endif
       enddo
       do j = 1, nslot
         if (.not. allowed(j)) then
           iord += 1
           iorder(iord) = j
         endif
       enddo
       allocate(eig_tmp(N_det,nslot))
       do j = 1, nslot
         eig_tmp(:,j) = CI_eigenvectors(:,iorder(j))
         e_array(j) = CI_electronic_energy(iorder(j))
         s2_tmp(j) = CI_s2(iorder(j))
       enddo
       do j = 1, nslot
         CI_eigenvectors(:,j) = eig_tmp(:,j)
         CI_electronic_energy(j) = e_array(j)
         CI_s2(j) = s2_tmp(j)
       enddo
       deallocate(eig_tmp, s2_tmp, e_array, iorder, allowed, lab, lab_dom, lab_pur)
     endif
   endif

!    ! Dominant determinants for each states
!    call print_dominant_det(psi_det,CI_eigenvectors,N_det,N_states,N_int)
!    call wf_overlap(psi_det,psi_coef,N_states,N_det,psi_det,CI_eigenvectors,N_states,N_det)

END_PROVIDER

subroutine diagonalize_CI
 use sizet
  implicit none
  BEGIN_DOC
!  Replace the coefficients of the |CI| states by the coefficients of the
!  eigenstates of the |CI| matrix.
  END_DOC
  integer                        :: j
  integer(size_t)                :: i
  do j=1,N_states
    do i=1,N_det
      psi_coef(i,j) = CI_eigenvectors(i,j)
    enddo
  enddo
  psi_energy(1:N_states) = CI_electronic_energy(1:N_states)
  psi_s2(1:N_states) = CI_s2(1:N_states)

  SOFT_TOUCH psi_coef CI_electronic_energy CI_energy CI_eigenvectors CI_s2 CI_converged psi_energy psi_s2
end
