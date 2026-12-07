subroutine print_summary(e_,pt2_data,pt2_data_err,n_det_,n_configuration_,n_st,s2_)
  use selection_types
  implicit none
  BEGIN_DOC
  ! One row per state of the CIPSI table of the summary stream.
  !
  ! The header and the rule are printed on the first call; each call then
  ! prints one row per state. The per-iteration record (Ndet, E, E+PT2,
  ! E+RPT2, |PT2|) is written to the JSON document by
  ! :c:func:`write_cipsi_json`; this table is for the human reader.
  !
  ! `it` counts the calls, so the iteration number stays right in the
  ! extra-iteration block, which runs after the rolling window `N_iter` is
  ! full (N_iter stops at N_iter_max = 8).
  !
  ! E_var is the variational energy of the state, the E term of E+PT2.
  ! dE+PT2 is the difference with the same state at the previous call, `--`
  ! when there is none. t(s) is the elapsed wall time of the run, printed on
  ! the state-1 row only.
  !
  ! With several states a blank line separates the blocks of consecutive
  ! iterations, so one iteration reads as one group; single-state runs have
  ! one row per iteration and stay packed.
  END_DOC

  integer, intent(in)            :: n_det_, n_configuration_, n_st
  double precision, intent(in)   :: e_(n_st), s2_(n_st)
  type(pt2_type)  , intent(in)   :: pt2_data, pt2_data_err

  integer                        :: k, N_states_p
  integer, save                  :: it = 0
  integer, save                  :: prev_n = -1
  double precision, allocatable, save :: ept2_prev(:)
  logical, allocatable, save     :: prev_ok(:)
  double precision               :: ept2, wt
  character*(14)                 :: de14
  character*(9)                  :: t9

  N_states_p = min(n_det_,n_st)
  if (N_states_p < 1) return

  it = it + 1

  if (prev_n /= n_st) then
    if (allocated(ept2_prev)) deallocate(ept2_prev)
    if (allocated(prev_ok)) deallocate(prev_ok)
    allocate(ept2_prev(max(n_st,1)), prev_ok(max(n_st,1)))
    ept2_prev = 0.d0
    prev_ok = .false.
    prev_n = n_st
  endif

  if (it == 1) then
    if (n_st > 1) write(6,'(A)') ''
    write(6,'(A)') '  CIPSI'
    if (n_st > 1) then
      write(6,'(A)') '    it  S    N_det           E_var' //      &
                     '           E+PT2        dE+PT2     t(s)'
    else
      write(6,'(A)') '    it    N_det           E_var' //      &
                     '           E+PT2        dE+PT2     t(s)'
    endif
    call print_cipsi_rule(n_st)
  else
    ! One blank line between the state blocks of consecutive iterations,
    ! so a multi-state table reads as groups. Single-state runs stay packed.
    if (n_st > 1) write(6,'(A)') ''
  endif

  call wall_time(wt)

  do k = 1, N_states_p
    ept2 = e_(k) + pt2_data % pt2(k)

    if (prev_ok(k)) then
      write(de14,'(SP,F14.8)') ept2 - ept2_prev(k)
    else
      de14 = '            --'
    endif

    if (k == 1) then
      write(t9,'(F9.1)') wt - human_t0
    else
      t9 = '         '
    endif

    if (n_st > 1) then
      write(6,'(1X,I5,I3,I9,F16.8,F16.8,A,A)') it, k, n_det_, e_(k), &
        ept2, de14, t9
    else
      write(6,'(1X,I5,I9,F16.8,F16.8,A,A)') it, n_det_, e_(k), ept2, &
        de14, t9
    endif

    ept2_prev(k) = ept2
    prev_ok(k) = .true.
  enddo

end subroutine

subroutine print_cipsi_rule(n_st)
  implicit none
  BEGIN_DOC
  ! Rule of the CIPSI table of the summary stream.
  !
  ! The header rule and the rule that closes the table have the width of one
  ! row of :c:func:`print_summary`, so the two cannot drift apart.
  END_DOC
  integer, intent(in) :: n_st
  integer, parameter :: w_multi = 73, w_single = 70

  if (n_st > 1) then
    write(6,'(A)') repeat('-',w_multi)
  else
    write(6,'(A)') repeat('-',w_single)
  endif

end subroutine
