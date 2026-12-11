use sizet

BEGIN_PROVIDER [ integer, qp_max_mem ]
IRP_IF MACOS
 use c_functions
IRP_ENDIF
 implicit none
 BEGIN_DOC
 ! Maximum memory in Gb
 END_DOC
 character*(128) :: env
 integer, external :: get_total_available_memory
 integer*8, external :: qp_mem_budget, read_meminfo_kb

 qp_max_mem = max(get_total_available_memory() - 1,3)
 call write_int(6,qp_max_mem,'Total available memory (GB)')
 call getenv('QP_MAXMEM',env)
 if (trim(env) /= '') then
    call lock_io()
    read(env,*) qp_max_mem
    call unlock_io()
 endif
 call write_int(6,qp_max_mem,'Target maximum memory (GB)')
 ! Task 4a: memory budget terms (fresh reads; qp_mem_budget carries
 ! the 0.8 co-tenancy headroom and is the T1 store-budget reference).
 ! Direct helper calls, not a PROVIDE of the mem_*_bytes providers:
 ! IRPF90 folds the implicit external references of a same-file
 ! function into the caller's provider dependencies, so a function
 ! body that references qp_max_mem called from this provider closes
 ! a self-cycle (Cyclic dependencies: ['qp_max_mem']).  The cap is
 ! therefore passed as an argument (see qp_mem_budget below).
IRP_IF MACOS
 ! No commit accounting on Darwin: available memory is the only term, and
 ! qp_mem_budget carries the 0.8 co-tenancy headroom.
 write(6,'(A,F14.3)') '  MemAvailable (GiB)    :', dble(max(qp_avail_mem_bytes(),0_8))/(1024.d0*1024.d0*1024.d0)
 write(6,'(A,F14.3)') '  qp_mem_budget (GiB)   :', dble(qp_mem_budget(int8(qp_max_mem) * 1073741824_8))/(1024.d0*1024.d0*1024.d0)
IRP_ELSE
 write(6,'(A,F14.3,A)') '  MemAvailable (GiB)    :', dble(max(read_meminfo_kb('MemAvailable:'),0_8)*1024_8)/(1024.d0*1024.d0*1024.d0)
 write(6,'(A,F14.3,A)') '  Commit budget (GiB)   :', dble(max(read_meminfo_kb('CommitLimit:') - read_meminfo_kb('Committed_AS:'),0_8)*1024_8)/(1024.d0*1024.d0*1024.d0)
 write(6,'(A,F14.3,A)') '  qp_mem_budget (GiB)   :', dble(qp_mem_budget(int8(qp_max_mem) * 1073741824_8))/(1024.d0*1024.d0*1024.d0)
IRP_ENDIF

END_PROVIDER

BEGIN_PROVIDER [ integer*8, mem_available_bytes ]
  implicit none
  integer*8 :: kb
  integer*8, external :: read_meminfo_kb
IRP_IF MACOS
  use c_functions
  ! Available, not installed: the Mach probe mirrors Linux's MemAvailable.
  ! Fall back to the installed size only when the probe fails (-1).
  mem_available_bytes = qp_avail_mem_bytes()
  if (mem_available_bytes < 0_8) mem_available_bytes = qp_phys_mem_bytes()
  if (mem_available_bytes < 0_8) mem_available_bytes = 0_8
IRP_ELSE
  kb = read_meminfo_kb('MemAvailable:')
  mem_available_bytes = max(kb, 0_8) * 1024_8
IRP_ENDIF
END_PROVIDER

BEGIN_PROVIDER [ integer*8, mem_commit_budget_bytes ]
  implicit none
  integer*8 :: kl, ku
  integer*8, external :: read_meminfo_kb
IRP_IF MACOS
  ! Darwin has no CommitLimit/Committed_AS: the term is absent from
  ! qp_mem_budget's min, which keeps the available-memory term alone.
  mem_commit_budget_bytes = 0_8
IRP_ELSE
  kl = read_meminfo_kb('CommitLimit:')
  ku = read_meminfo_kb('Committed_AS:')
  mem_commit_budget_bytes = max(kl - ku, 0_8) * 1024_8
IRP_ENDIF
END_PROVIDER

subroutine resident_memory(value)
  use c_functions
  implicit none
  BEGIN_DOC
! Returns the current used memory in gigabytes used by the current process.
  END_DOC
  integer :: iunit
  integer, external :: getUnitAndOpen
  character*(32) :: key
  double precision, intent(out) :: value

  call lock_io()
  call usleep(10)

  value = 0.d0
IRP_IF MACOS
  value = dble(qp_rss_bytes()) / (1024.d0*1024.d0*1024.d0)
IRP_ELSE
  iunit = getUnitAndOpen('/proc/self/status','r')
  do
    read(iunit,*,err=10,end=20) key, value
    if (trim(key) == 'VmRSS:') then
      exit
    endif
    10 continue
  end do
  20 continue
  close(iunit)
  value = value / (1024.d0*1024.d0)
IRP_ENDIF
  call unlock_io()
end function

subroutine total_memory(value)
  implicit none
IRP_IF MACOS
  use c_functions
IRP_ENDIF
  BEGIN_DOC
! Returns the current used memory in gigabytes used by the current process.
  END_DOC
  integer :: iunit
  integer, external :: getUnitAndOpen
  character*(32) :: key
  double precision, intent(out) :: value

  call lock_io()
  value = 0.d0
IRP_IF MACOS
  value = dble(qp_vsize_bytes()) / (1024.d0*1024.d0*1024.d0)
IRP_ELSE
  iunit = getUnitAndOpen('/proc/self/status','r')
  do
    read(iunit,*,err=10,end=20) key, value
    if (trim(key) == 'VmSize:') then
      exit
    endif
    10 continue
  end do
  20 continue
  close(iunit)
  value = value / (1024.d0*1024.d0)
IRP_ENDIF
  call unlock_io()
end function

double precision function memory_of_double8(n)
  implicit none
  BEGIN_DOC
! Computes the memory required for n double precision elements in gigabytes.
  END_DOC
  integer*8, intent(in) :: n
  double precision, parameter :: f = 8.d0 / (1024.d0*1024.d0*1024.d0)
  memory_of_double8 = dble(n) * f
end function

double precision function memory_of_int8(n)
  implicit none
  BEGIN_DOC
! Computes the memory required for n double precision elements in gigabytes.
  END_DOC
  integer*8, intent(in) :: n
  double precision, parameter :: f = 4.d0 / (1024.d0*1024.d0*1024.d0)
  memory_of_int8 = dble(n) * f
end function

double precision function memory_of_double(n)
 use sizet
  implicit none
  BEGIN_DOC
! Computes the memory required for n double precision elements in gigabytes.
  END_DOC
  integer(size_t), intent(in) :: n
  double precision, parameter :: f = 8.d0 / (1024.d0*1024.d0*1024.d0)
  memory_of_double = dble(n) * f
end function

double precision function memory_of_int(n)
 use sizet
  implicit none
  BEGIN_DOC
! Computes the memory required for n double precision elements in gigabytes.
  END_DOC
  integer(size_t), intent(in) :: n
  double precision, parameter :: f = 4.d0 / (1024.d0*1024.d0*1024.d0)
  memory_of_int = dble(n) * f
end function

subroutine check_mem(rss_in,routine)
  implicit none
  BEGIN_DOC
! Checks if n gigabytes can be allocated. If not, exit the run.
  END_DOC
  double precision, intent(in) :: rss_in
  character*(*) :: routine
  double precision :: mem
  call resident_memory(mem)
  mem += rss_in
  if (mem > dble(qp_max_mem)) then
    call print_memory_usage()
    print *,  'Not enough memory: aborting in ', routine
    print *,  mem, ' GB required'
    stop -1
  endif
end

subroutine print_memory_usage()
  implicit none
  BEGIN_DOC
! Prints the memory usage in the output
  !
! Silenced while the summary stream is on: the memory figures are legacy
! provenance noise. Callers keep calling it (the OOM path still prints its
! own message and stops).
  END_DOC
  double precision :: rss, mem
  if (human_quiet) return
  call resident_memory(rss)
  call total_memory(mem)

  write(*,'(A,F14.3,A,F14.3,A)') &
    '.. >>>>> [ RES  MEM : ', rss , &
        ' GB ] [ VIRT MEM : ', mem, ' GB ] <<<<< ..'
end

integer function get_total_available_memory() result(res)
  implicit none
IRP_IF MACOS
  use c_functions
IRP_ENDIF
  BEGIN_DOC
! Returns the total available memory on the current machine
  END_DOC

  character(len=128) :: line
  integer :: status
  integer :: iunit
  integer*8, parameter :: KB = 1024
  integer*8, parameter :: GiB = 1024**3
  integer*8 :: kb_read
  integer, external :: getUnitAndOpen

IRP_IF MACOS
  res = max(int(qp_phys_mem_bytes() / GiB, 4), 1)
  return
IRP_ELSE
  iunit = getUnitAndOpen('/proc/meminfo','r')

  res = 512
  do
      read(iunit, '(A)', END=10) line
      if (line(1:10) == "MemTotal: ") then
        read(line(11:), *, ERR=20) kb_read
        res = int((kb_read*KB) / GiB,4)
        exit
 20     continue
      end if
  end do
 10 continue
  close(iunit)
IRP_ENDIF

end function get_total_available_memory

integer*8 function read_meminfo_kb(key)
  implicit none
  character*(*) :: key
  character(len=128) :: line
  integer :: iunit, i, ios
  integer*8 :: kb_read

  ! Reads one /proc/meminfo entry "<key>: <value> kB" and returns
  ! the value in kB (-1 if the key is absent).  A missing or unreadable
  ! /proc (macOS, a masked container) is -1 too, never a runtime abort:
  ! getUnitAndOpen would try to *create* the file (status='NEW') before
  ! opening it for reading, and an OPEN without iostat= is fatal.
  i = len_trim(key)
  read_meminfo_kb = -1_8
  open(newunit=iunit, file='/proc/meminfo', status='old', action='read', &
       form='formatted', iostat=ios)
  if (ios /= 0) return
  do
    read(iunit, '(A)', END=10) line
    if (line(1:i) == key) then
      read(line(i+1:), *, ERR=20) kb_read
      read_meminfo_kb = kb_read
      exit
20  continue
    end if
  end do
10 continue
  close(iunit)
  return
end function read_meminfo_kb

integer*8 function qp_mem_budget(cap_bytes)
  implicit none
IRP_IF MACOS
  use c_functions
IRP_ENDIF
  integer*8, intent(in) :: cap_bytes
  integer*8 :: avail, commit, cap
  integer*8 :: kba, kbl, kbu
  integer*8, external :: read_meminfo_kb

  ! Memory budget for large one-shot allocations on a SHARED node
  ! (Task 4a): min(cap_bytes, MemAvailable, CommitLimit-Committed_AS)
  ! with a 0.8 co-tenancy headroom, in bytes.  FRESH read of
  ! /proc/meminfo on every call (co-tenants drift between rounds);
  ! absent keys read -1 and drop out of the min (graceful degrade).
  ! cap_bytes is passed by the caller (typically
  ! int8(qp_max_mem)*1073741824_8): IRPF90 folds implicit external
  ! references of same-file functions into the caller's provider
  ! dependencies, so this body must NOT reference qp_max_mem
  ! directly or every caller gets a provider edge back to it.
IRP_IF MACOS
  ! Same formula as the Linux branch, minus the commit term (Darwin has
  ! none): 0.8 * min(cap_bytes, available).  A failed probe (-1) falls
  ! back to the installed size, the pre-2026-12-11 behaviour.
  cap = qp_avail_mem_bytes()
  if (cap < 0_8) cap = int(qp_phys_mem_bytes(), 8)
  cap = max(cap, 0_8)
  cap = min(cap, cap_bytes)
  qp_mem_budget = int(dble(cap) * 0.8d0, 8)
  return
IRP_ELSE
  kba = read_meminfo_kb('MemAvailable:')
  kbl = read_meminfo_kb('CommitLimit:')
  kbu = read_meminfo_kb('Committed_AS:')
  avail = max(kba, 0_8) * 1024_8
  commit = max(kbl - kbu, 0_8) * 1024_8
  cap = cap_bytes
  if (avail > 0) cap = min(cap, avail)
  if (commit > 0) cap = min(cap, commit)
  qp_mem_budget = int(dble(cap) * 0.8d0, 8)
IRP_ENDIF
end function qp_mem_budget


