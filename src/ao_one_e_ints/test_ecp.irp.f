program test_ecp

  implicit none

  BEGIN_DOC
  ! Dump the |AO| pseudopotential integrals with tags, and measure the
  ! wall time of the two providers that compute them.
  !
  ! The first two lines are the provider times of the ECP kernel, so that
  ! two runs (legacy and factored) can be compared on the same quantity:
  !
  !     INFO time_local <seconds>      ao_pseudo_integrals_local
  !     INFO time_nonlocal <seconds>   ao_pseudo_integrals_non_local
  !
  ! Each one is the elapsed time of the first use of its provider, so the
  ! timed region is the ECP integral computation only: not the overlap,
  ! kinetic or nuclear attraction integrals, and not the process start.
  ! Run with `OMP_NUM_THREADS=1` for a single-threaded number.
  !
  ! Since the factored kernel, the two matrices come from ONE grouped
  ! provider (they share every one-centre projection), so `time_nonlocal`
  ! is the time of a no-op: it is `time_local` that carries the whole ECP
  ! cost now, and the two numbers of a run before this change are not
  ! comparable with the two numbers of a run after it.
  !
  ! Then the configuration as `INFO` lines and the full square matrices as
  !
  !     ECPL  i j value    ao_pseudo_integrals_local(i,j)
  !     ECPNL i j value    ao_pseudo_integrals_non_local(i,j)
  !     ECP   i j value    ao_pseudo_integrals(i,j)
  !
  ! so that two runs differing only by the ECP kernel can be diffed on the
  ! tagged lines (`QP3/specs/ecp_diff.awk`); the `INFO` lines are not
  ! compared. When `do_pseudo` is false the matrices are exact zeros, which
  ! is what the all-electron fixture asserts.
  !
  ! Why the ECP work lives in the three procedures below instead of in this
  ! body: IRPF90 provides every entity that a scope needs at the top of
  ! that scope, not at the statement where it is written. Written in this
  ! body, `wall_time / PROVIDE / wall_time` measures nothing — the
  ! generated `IRPF90_temp/test_ecp.irp.F90` calls
  ! `provide_ao_pseudo_integrals_local` above the first `wall_time` and
  ! both timings print exactly 0 for a 44-AO Cu run that takes 2 s; the
  ! same happens with the block moved inside `if (ao_num > 0)`, whose needs
  ! go to the top of the block. A procedure is a scope of its own, so
  ! `ecp_compute_local` and `ecp_compute_nonlocal` keep their single
  ! provider call between the two `wall_time` calls of the caller.
  END_DOC

  double precision :: wall_1, wall_2

  ! `ao_num` is a plain integer on this tree, so `integer` loop indices and
  ! the `I5` field of the tagged lines are correct. Should `ao_num` ever
  ! become `integer(size_t)`, both need the wider kind (`int(i,4)` in the
  ! format).
  call wall_time(wall_1)
  call ecp_compute_local
  call wall_time(wall_2)
  write(6,'(A,1X,ES24.16)') 'INFO time_local', wall_2 - wall_1

  call wall_time(wall_1)
  call ecp_compute_nonlocal
  call wall_time(wall_2)
  write(6,'(A,1X,ES24.16)') 'INFO time_nonlocal', wall_2 - wall_1

  call ecp_dump

end program test_ecp


subroutine ecp_compute_local
  implicit none
  BEGIN_DOC
  ! Compute $ao\_pseudo\_integrals\_local$, and nothing else.
  !
  ! Its own procedure so that the provider call stays where it is written:
  ! see the note on IRPF90 scoping in the doc of $test\_ecp$.
  END_DOC

  PROVIDE ao_pseudo_integrals_local

end subroutine ecp_compute_local


subroutine ecp_compute_nonlocal
  implicit none
  BEGIN_DOC
  ! Compute $ao\_pseudo\_integrals\_non\_local$, and nothing else.
  END_DOC

  PROVIDE ao_pseudo_integrals_non_local

end subroutine ecp_compute_nonlocal


subroutine ecp_dump
  implicit none
  BEGIN_DOC
  ! Print the ECP configuration as `INFO` lines and the three full square
  ! |AO| matrices as `TAG i j value` lines.
  !
  ! $ecp\_centers$ counts the nuclei carrying at least one non-zero local
  ! or non-local coefficient. `INFO do_pseudo` is printed as the literal
  ! `+T` or `+F`, so that a shell test can match it with a plain `grep`.
  END_DOC

  integer          :: i, j, k, ii, ll
  integer          :: ecp_centers
  logical          :: has_local, has_non_local

  ! Sum of the two parts (or the disk copy): cheap, not timed.
  PROVIDE ao_pseudo_integrals

  PROVIDE do_pseudo
  PROVIDE nucl_num
  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k pseudo_v_kl

  ecp_centers = 0
  do k = 1, nucl_num
    has_local = .False.
    do ii = 1, pseudo_klocmax
      if (pseudo_v_k(k,ii) /= 0.d0) then
        has_local = .True.
      endif
    enddo
    has_non_local = .False.
    do ii = 1, pseudo_kmax
      do ll = 0, pseudo_lmax
        if (pseudo_v_kl(k,ii,ll) /= 0.d0) then
          has_non_local = .True.
        endif
      enddo
    enddo
    if (has_local .or. has_non_local) then
      ecp_centers = ecp_centers + 1
    endif
  enddo

  write(6,'(A,1X,I0)') 'INFO ao_num', ao_num
  write(6,'(A,1X,I0)') 'INFO nucl_num', nucl_num
  write(6,'(A,1X,I0)') 'INFO ecp_centers', ecp_centers
  write(6,'(A,1X,I0)') 'INFO pseudo_klocmax', pseudo_klocmax
  write(6,'(A,1X,I0)') 'INFO pseudo_kmax', pseudo_kmax
  write(6,'(A,1X,I0)') 'INFO pseudo_lmax', pseudo_lmax
  ! the parameters the factored kernel actually used (module ecp_integrals),
  ! all zero when do_pseudo is false
  write(6,'(A,1X,I0)') 'INFO ecp_lambda_max_used', ecp_lambda_max_used
  write(6,'(A,1X,I0)') 'INFO ecp_l_loc_used', ecp_l_loc_used
  write(6,'(A,1X,I0)') 'INFO ecp_n_gemm', ecp_n_gemm
  if (do_pseudo) then
    write(6,'(A)') 'INFO do_pseudo +T'
  else
    write(6,'(A)') 'INFO do_pseudo +F'
  endif

  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECPL', i, j, &
          ao_pseudo_integrals_local(i,j)
    enddo
  enddo

  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECPNL', i, j, &
          ao_pseudo_integrals_non_local(i,j)
    enddo
  enddo

  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECP', i, j, &
          ao_pseudo_integrals(i,j)
    enddo
  enddo

end subroutine ecp_dump
