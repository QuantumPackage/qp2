! DO NOT MODIFY BY HAND
! Created by $QP_ROOT/scripts/ezfio_interface/ei_handler.py
! from file /Users/scemama/OpenCode/tmp/gvs5h/qp-gui-p4a-export-wf/repo/vendor/qp3/src/trexio/EZFIO.cfg


BEGIN_PROVIDER [ integer, backend  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! Back-end used in TREXIO. 0: HDF5, 1:Text
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_backend(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: backend ] <<<<< ..'
      call ezfio_get_trexio_backend(backend)
      call json_add('/input/trexio/backend', backend)
    else
      print *, 'trexio/backend not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ character*(256), trexio_file  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! Name of the exported TREXIO file
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_trexio_file(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: trexio_file ] <<<<< ..'
      call ezfio_get_trexio_trexio_file(trexio_file)
      call json_add('/input/trexio/trexio_file', trexio_file)
    else
      print *, 'trexio/trexio_file not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_basis  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export basis set and AOs
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_basis(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_basis ] <<<<< ..'
      call ezfio_get_trexio_export_basis(export_basis)
      call json_add('/input/trexio/export_basis', export_basis)
    else
      print *, 'trexio/export_basis not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_mos  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export MO coefficients
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_mos(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_mos ] <<<<< ..'
      call ezfio_get_trexio_export_mos(export_mos)
      call json_add('/input/trexio/export_mos', export_mos)
    else
      print *, 'trexio/export_mos not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_wf  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export the wave function (determinants and coefficients)
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_wf(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_wf ] <<<<< ..'
      call ezfio_get_trexio_export_wf(export_wf)
      call json_add('/input/trexio/export_wf', export_wf)
    else
      print *, 'trexio/export_wf not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_cartesian  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If False, export everything in the spherical AO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_cartesian(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_cartesian ] <<<<< ..'
      call ezfio_get_trexio_export_cartesian(export_cartesian)
      call json_add('/input/trexio/export_cartesian', export_cartesian)
    else
      print *, 'trexio/export_cartesian not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_ao_one_e_ints  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export one-electron integrals in AO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_ao_one_e_ints(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_ao_one_e_ints ] <<<<< ..'
      call ezfio_get_trexio_export_ao_one_e_ints(export_ao_one_e_ints)
      call json_add('/input/trexio/export_ao_one_e_ints', export_ao_one_e_ints)
    else
      print *, 'trexio/export_ao_one_e_ints not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_ao_two_e_ints  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export two-electron integrals in AO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_ao_two_e_ints(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_ao_two_e_ints ] <<<<< ..'
      call ezfio_get_trexio_export_ao_two_e_ints(export_ao_two_e_ints)
      call json_add('/input/trexio/export_ao_two_e_ints', export_ao_two_e_ints)
    else
      print *, 'trexio/export_ao_two_e_ints not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_ao_two_e_ints_cholesky  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export Cholesky-decomposed two-electron integrals in AO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_ao_two_e_ints_cholesky(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_ao_two_e_ints_cholesky ] <<<<< ..'
      call ezfio_get_trexio_export_ao_two_e_ints_cholesky(export_ao_two_e_ints_cholesky)
      call json_add('/input/trexio/export_ao_two_e_ints_cholesky', export_ao_two_e_ints_cholesky)
    else
      print *, 'trexio/export_ao_two_e_ints_cholesky not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_mo_one_e_ints  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export one-electron integrals in MO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_mo_one_e_ints(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_mo_one_e_ints ] <<<<< ..'
      call ezfio_get_trexio_export_mo_one_e_ints(export_mo_one_e_ints)
      call json_add('/input/trexio/export_mo_one_e_ints', export_mo_one_e_ints)
    else
      print *, 'trexio/export_mo_one_e_ints not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_mo_two_e_ints  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export two-electron integrals in MO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_mo_two_e_ints(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_mo_two_e_ints ] <<<<< ..'
      call ezfio_get_trexio_export_mo_two_e_ints(export_mo_two_e_ints)
      call json_add('/input/trexio/export_mo_two_e_ints', export_mo_two_e_ints)
    else
      print *, 'trexio/export_mo_two_e_ints not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_mo_two_e_ints_cholesky  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export Cholesky-decomposed two-electron integrals in MO basis
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_mo_two_e_ints_cholesky(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_mo_two_e_ints_cholesky ] <<<<< ..'
      call ezfio_get_trexio_export_mo_two_e_ints_cholesky(export_mo_two_e_ints_cholesky)
      call json_add('/input/trexio/export_mo_two_e_ints_cholesky', export_mo_two_e_ints_cholesky)
    else
      print *, 'trexio/export_mo_two_e_ints_cholesky not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_rdm  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export two-body reduced density matrix
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_rdm(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_rdm ] <<<<< ..'
      call ezfio_get_trexio_export_rdm(export_rdm)
      call json_add('/input/trexio/export_rdm', export_rdm)
    else
      print *, 'trexio/export_rdm not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER

BEGIN_PROVIDER [ logical, export_csf  ]
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! If True, export wave function in CSF instead of determinants
  END_DOC

  logical                        :: has
  PROVIDE ezfio_filename
  if (mpi_master) then
    
    call ezfio_has_trexio_export_csf(has)
    if (has) then
!      write(6,'(A)') '.. >>>>> [ IO READ: export_csf ] <<<<< ..'
      call ezfio_get_trexio_export_csf(export_csf)
      call json_add('/input/trexio/export_csf', export_csf)
    else
      print *, 'trexio/export_csf not found in EZFIO file'
      stop 1
    endif
  endif

!  call write_time(6)

END_PROVIDER
