subroutine write_cipsi_json_tc_bi_ortho(pt2_data, pt2_data_err)
    use selection_types
    use qp_json, only: json_add
    implicit none
    BEGIN_DOC
!  Writes JSON data for CIPSI runs
    END_DOC
    type(pt2_type), intent(in) :: pt2_data, pt2_data_err
    integer :: k
    character*(64) :: prefix

    double precision:: pt2_minus,pt2_plus,pt2_tot, pt2_abs
    double precision :: error_pt2_minus, error_pt2_plus, error_pt2_tot, error_pt2_abs
    integer :: N_states_p, N_iter_p
    N_states_p = min(N_states,N_det)
    N_iter_p = min(N_iter,8)

    call lock_io
    call json_add('/results/cipsi_tc/n_det', N_det)
    if (s2_eig) then
      call json_add('/results/cipsi_tc/n_cfg', N_configuration)
      if (only_expected_s2) then
        call json_add('/results/cipsi_tc/n_csf', N_csf)
      endif
    endif
    do k=1,N_states_p
      write(prefix,'("/results/cipsi_tc/states/",I0)') k
      pt2_plus  = pt2_data % variance(k)
      pt2_minus = pt2_data % pt2(k)
      pt2_abs   = pt2_plus - pt2_minus
      pt2_tot   = pt2_plus + pt2_minus
      error_pt2_minus = pt2_data_err % pt2(k)
      error_pt2_plus  = pt2_data_err % variance(k)
      error_pt2_tot = dsqrt(error_pt2_minus**2+error_pt2_plus**2)
      error_pt2_abs = error_pt2_tot ! same variance because independent variables
      call json_add(trim(prefix)//'/energy', psi_energy_with_nucl_rep(k))
      call json_add(trim(prefix)//'/s2', psi_s2(k))

      call json_add(trim(prefix)//'/pt2', pt2_tot)
      call json_add(trim(prefix)//'/pt2_err', error_pt2_tot)

      call json_add(trim(prefix)//'/pt2_minus', pt2_minus)
      call json_add(trim(prefix)//'/pt2_minus_err', error_pt2_minus)

      call json_add(trim(prefix)//'/pt2_abs', pt2_abs)
      call json_add(trim(prefix)//'/pt2_abs_err', error_pt2_abs)

      call json_add(trim(prefix)//'/pt2_plus', pt2_plus)
      call json_add(trim(prefix)//'/pt2_plus_err', error_pt2_plus)

      call json_add(trim(prefix)//'/rpt2', pt2_data % rpt2(k))
      call json_add(trim(prefix)//'/rpt2_err', pt2_data_err % rpt2(k))
!      call json_add(trim(prefix)//'/variance', pt2_data % variance(k))
!      call json_add(trim(prefix)//'/variance_err', pt2_data_err % variance(k))
      call json_add(trim(prefix)//'/extrapolated_energy', extrapolated_energy(2:N_iter_p,k))
    enddo
    call unlock_io
end
