
! ---

BEGIN_PROVIDER [ integer, n_states_diag  ]
  implicit none
  BEGIN_DOC
! Number of states to consider during the Davdison diagonalization
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then

    call ezfio_has_davidson_keywords_n_states_diag(has)
    if (has) then
      call ezfio_get_davidson_keywords_n_states_diag(n_states_diag)
    else
      print *, 'davidson_keywords/n_states_diag not found in EZFIO file'
      stop 1
    endif
    n_states_diag = max(2,N_states * N_states_diag)
  endif

END_PROVIDER

! ---

! ---

BEGIN_PROVIDER [ character*(256), store_h_file ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! Format R stored-Hamiltonian file for |store_h|. Empty selects the
! default scratch file <EZFIO>/work/store_h.fmtR (a disk file under the
! EZFIO's work/, not RAM-only). An explicit path is kept after the call,
! but pre-existing files are not replayed across Davidson calls: each call
! replays only its own published file. The header records the integral
! representation, determinant-set fingerprint, and per-call generation.
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then

    call ezfio_has_davidson_keywords_store_h_file(has)
    if (has) then
      call ezfio_get_davidson_keywords_store_h_file(store_h_file)
    else
      store_h_file = ''
    endif
    call json_add('/input/davidson_keywords/store_h_file', store_h_file)
  endif

END_PROVIDER

! ---

BEGIN_PROVIDER [ integer, store_h_io ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! IO tier of the |store_h| store file (default file included):
! 0 = buf, 1 = mmap, 2 = direct.
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then

    call ezfio_has_davidson_keywords_store_h_io(has)
    if (has) then
      call ezfio_get_davidson_keywords_store_h_io(store_h_io)
    else
      store_h_io = 0
    endif
    call json_add('/input/davidson_keywords/store_h_io', store_h_io)
  endif

END_PROVIDER
