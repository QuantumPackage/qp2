! ---

program consumer_check_tc
  use bitmasks
  use sizet
  implicit none
  BEGIN_DOC
  ! T6d bilinear wavefunction consumer check, test-only.
  !
  ! The program freezes the current left/right contract without changing
  ! any production consumer or eigensolver caller:
  !  C1 MO transition matrices vs an independent determinant loop and traces
  !  C2 AO transition matrices vs L * T_mo * R^T
  !  C3 TC natural-orbital eigenvectors and overlap invariants (Hermitian
  !     fixtures only)
  !  C4 QMC left export permutation vs psi_l_coef_bi_ortho, including the
  !     N_det=1 shortcut
  !  C5 generic one-body density (psi_coef/right-only) reported as unsupported
  !
  ! On a synthetic non-Hermitian fixture (max|l-r| > 1e-6) the bilinear
  ! checks must also differ from their right-only references by more than
  ! 1e-4, otherwise the fixture did not exercise the consumer.
  !
  ! Exit codes: 0 all supported checks pass and no unsupported consumer,
  ! 1 invariant failure, 2 supported checks pass with unsupported consumer(s).
  END_DOC

  integer(size_t) :: ck_i, ck_j, ck_m, ck_p, ck_h, ck_pos
  integer(size_t) :: ck_exc(0:2,2,2)
  integer(size_t), allocatable :: ck_occ(:,:)
  integer :: ck_istate, ck_jstate, ck_degree, ck_nocc(2)
  integer :: ck_k, ck_l, ck_nfail, ck_nunsup
  double precision :: ck_phase, ck_err, ck_acc, ck_ov
  double precision :: ck_max_lr
  double precision :: ck_c1_a, ck_c1_b, ck_c1_tot, ck_c1_spin
  double precision :: ck_tr_a, ck_tr_b, ck_tr_tot
  double precision :: ck_c1_right, ck_c2_right, ck_c4_right
  double precision :: ck_c2, ck_c2_spin
  double precision :: ck_c3_res, ck_c3_biorth, ck_c3_trunc
  double precision :: ck_c3_ov, ck_c3_ao
  double precision :: ck_c4, ck_c4_val, ck_c4_diff
  double precision :: ck_c5_direct, ck_c5_transp, ck_c5
  double precision :: ck_sum_eig, ck_trace_d
  logical :: ck_finite, ck_nonherm

  double precision, allocatable :: ck_ref_a(:,:,:,:), ck_ref_b(:,:,:,:)
  double precision, allocatable :: ck_ref_t(:,:,:,:), ck_ref_r(:,:,:,:)
  double precision, allocatable :: ck_ao(:,:,:,:), ck_ao_sp(:,:,:,:)
  double precision, allocatable :: ck_ao_r(:,:,:,:)
  double precision, allocatable :: ck_dmat(:,:), ck_sm(:,:), ck_dm(:,:,:)

  read_wf = .True.
  touch read_wf
  PROVIDE N_int N_det N_states psi_det psi_coef
  PROVIDE psi_l_coef_bi_ortho psi_r_coef_bi_ortho
  PROVIDE mo_num ao_num mo_l_coef mo_r_coef
  PROVIDE elec_alpha_num elec_beta_num
  PROVIDE tc_transition_matrix_mo_alpha tc_transition_matrix_mo_beta
  PROVIDE tc_transition_matrix_mo tc_spin_transition_matrix_mo
  PROVIDE tc_transition_matrix_ao tc_spin_transition_matrix_ao
  PROVIDE psi_bilinear_matrix_order
  PROVIDE psi_bitcleft_bilinear_matrix_values
  PROVIDE one_e_dm_mo_alpha one_e_dm_mo_beta

  ck_nfail = 0
  ck_nunsup = 0
  ck_finite = .True.

  if (N_det < 1 .or. N_states < 1) then
    print *, 'FAIL consumer_check_tc: empty wave function or state list'
    stop 1
  endif

  ck_max_lr = 0.d0
  do ck_k = 1, N_states
    do ck_i = 1, N_det
      ck_err = dabs(psi_l_coef_bi_ortho(ck_i,ck_k) - &
                    psi_r_coef_bi_ortho(ck_i,ck_k))
      if (isnan(ck_err)) ck_finite = .False.
      ck_max_lr = max(ck_max_lr, ck_err)
    enddo
  enddo
  ck_nonherm = ck_max_lr > 1.d-6
  print '(A,ES24.16)', 'max |l-r| = ', ck_max_lr

  allocate(ck_ref_a(mo_num,mo_num,N_states,N_states))
  allocate(ck_ref_b(mo_num,mo_num,N_states,N_states))
  allocate(ck_ref_t(mo_num,mo_num,N_states,N_states))
  allocate(ck_ref_r(mo_num,mo_num,N_states,N_states))
  allocate(ck_occ(N_int*bit_kind_size,2))
  ck_ref_a = 0.d0
  ck_ref_b = 0.d0
  ck_ref_r = 0.d0

  ! C1: independent determinant loop over psi_det with the same excitation
  ! helper convention as tc_prop. ck_ref_r is the right-only reference.
  do ck_i = 1, N_det
    do ck_j = 1, N_det
      call get_excitation_degree(psi_det(1,1,ck_i), &
        psi_det(1,1,ck_j), ck_degree, N_int)
      if (ck_degree > 1) cycle
      do ck_istate = 1, N_states
        do ck_jstate = 1, N_states
          if (ck_degree == 0) then
            call bitstring_to_list_ab(psi_det(1,1,ck_i), ck_occ, &
              ck_nocc, N_int)
            do ck_p = 1, ck_nocc(1)
              ck_m = ck_occ(ck_p,1)
              ck_ref_a(ck_m,ck_m,ck_istate,ck_jstate) = &
                ck_ref_a(ck_m,ck_m,ck_istate,ck_jstate) + &
                psi_l_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
              ck_ref_r(ck_m,ck_m,ck_istate,ck_jstate) = &
                ck_ref_r(ck_m,ck_m,ck_istate,ck_jstate) + &
                psi_r_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
            enddo
            do ck_p = 1, ck_nocc(2)
              ck_m = ck_occ(ck_p,2)
              ck_ref_b(ck_m,ck_m,ck_istate,ck_jstate) = &
                ck_ref_b(ck_m,ck_m,ck_istate,ck_jstate) + &
                psi_l_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
              ck_ref_r(ck_m,ck_m,ck_istate,ck_jstate) = &
                ck_ref_r(ck_m,ck_m,ck_istate,ck_jstate) + &
                psi_r_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
            enddo
          else
            call get_single_excitation(psi_det(1,1,ck_j), &
              psi_det(1,1,ck_i), ck_exc, ck_phase, N_int)
            if (ck_exc(0,1,1) == 1) then
              ck_h = ck_exc(1,1,1)
              ck_p = ck_exc(1,2,1)
              ck_ref_a(ck_p,ck_h,ck_istate,ck_jstate) = &
                ck_ref_a(ck_p,ck_h,ck_istate,ck_jstate) + &
                ck_phase * psi_l_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
              ck_ref_r(ck_p,ck_h,ck_istate,ck_jstate) = &
                ck_ref_r(ck_p,ck_h,ck_istate,ck_jstate) + &
                ck_phase * psi_r_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
            else
              ck_h = ck_exc(1,1,2)
              ck_p = ck_exc(1,2,2)
              ck_ref_b(ck_p,ck_h,ck_istate,ck_jstate) = &
                ck_ref_b(ck_p,ck_h,ck_istate,ck_jstate) + &
                ck_phase * psi_l_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
              ck_ref_r(ck_p,ck_h,ck_istate,ck_jstate) = &
                ck_ref_r(ck_p,ck_h,ck_istate,ck_jstate) + &
                ck_phase * psi_r_coef_bi_ortho(ck_i,ck_istate) * &
                psi_r_coef_bi_ortho(ck_j,ck_jstate)
            endif
          endif
        enddo
      enddo
    enddo
  enddo
  do ck_k = 1, N_states
    do ck_l = 1, N_states
      do ck_i = 1, mo_num
        do ck_j = 1, mo_num
          ck_ref_t(ck_i,ck_j,ck_k,ck_l) = &
            ck_ref_a(ck_i,ck_j,ck_k,ck_l) + &
            ck_ref_b(ck_i,ck_j,ck_k,ck_l)
        enddo
      enddo
    enddo
  enddo

  ck_c1_a = 0.d0
  ck_c1_b = 0.d0
  ck_c1_tot = 0.d0
  ck_c1_spin = 0.d0
  ck_c1_right = 0.d0
  ck_tr_a = 0.d0
  ck_tr_b = 0.d0
  ck_tr_tot = 0.d0
  do ck_k = 1, N_states
    do ck_l = 1, N_states
      ck_ov = 0.d0
      do ck_i = 1, N_det
        ck_ov = ck_ov + psi_l_coef_bi_ortho(ck_i,ck_k) * &
          psi_r_coef_bi_ortho(ck_i,ck_l)
      enddo
      ck_acc = 0.d0
      ck_err = 0.d0
      do ck_i = 1, mo_num
        ck_acc = ck_acc + tc_transition_matrix_mo_alpha(ck_i,ck_i,ck_k,ck_l)
        ck_err = ck_err + tc_transition_matrix_mo_beta(ck_i,ck_i,ck_k,ck_l)
      enddo
      ck_tr_a = max(ck_tr_a, dabs(ck_acc - dble(elec_alpha_num) * ck_ov))
      ck_tr_b = max(ck_tr_b, dabs(ck_err - dble(elec_beta_num) * ck_ov))
      ck_acc = 0.d0
      do ck_i = 1, mo_num
        ck_acc = ck_acc + tc_transition_matrix_mo(ck_i,ck_i,ck_k,ck_l)
      enddo
      ck_tr_tot = max(ck_tr_tot, dabs(ck_acc - &
        dble(elec_alpha_num + elec_beta_num) * ck_ov))
      do ck_i = 1, mo_num
        do ck_j = 1, mo_num
          ck_err = dabs(tc_transition_matrix_mo_alpha(ck_i,ck_j,ck_k,ck_l) - &
            ck_ref_a(ck_i,ck_j,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c1_a = max(ck_c1_a, ck_err)
          ck_err = dabs(tc_transition_matrix_mo_beta(ck_i,ck_j,ck_k,ck_l) - &
            ck_ref_b(ck_i,ck_j,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c1_b = max(ck_c1_b, ck_err)
          ck_err = dabs(tc_transition_matrix_mo(ck_i,ck_j,ck_k,ck_l) - &
            ck_ref_t(ck_i,ck_j,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c1_tot = max(ck_c1_tot, ck_err)
          ck_err = dabs(tc_spin_transition_matrix_mo(ck_i,ck_j,ck_k,ck_l) - &
            (ck_ref_a(ck_i,ck_j,ck_k,ck_l) - &
             ck_ref_b(ck_i,ck_j,ck_k,ck_l)))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c1_spin = max(ck_c1_spin, ck_err)
          ck_err = dabs(tc_transition_matrix_mo(ck_i,ck_j,ck_k,ck_l) - &
            ck_ref_r(ck_i,ck_j,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c1_right = max(ck_c1_right, ck_err)
        enddo
      enddo
    enddo
  enddo

  if (ck_c1_a <= 1.d-11 .and. ck_c1_b <= 1.d-11 .and. &
      ck_c1_tot <= 1.d-11 .and. ck_c1_spin <= 1.d-11) then
    print *, 'PASS consumer_check_tc: C1 MO transition matrices match ' // &
      'determinant loop'
    if (N_states > 1) then
      print *, 'PASS consumer_check_tc: C1 off-diagonal state ' // &
        'transitions checked'
    endif
  else
    print '(A,4ES16.6)', 'FAIL consumer_check_tc: C1 MO transition ' // &
      'matrix mismatch: ', ck_c1_a, ck_c1_b, ck_c1_tot, ck_c1_spin
    ck_nfail = ck_nfail + 1
  endif
  if (ck_tr_a <= 1.d-10 .and. ck_tr_b <= 1.d-10 .and. &
      ck_tr_tot <= 1.d-10) then
    print *, 'PASS consumer_check_tc: C1 transition trace invariants'
  else
    print '(A,3ES16.6)', 'FAIL consumer_check_tc: C1 trace invariant ' // &
      'error: ', ck_tr_a, ck_tr_b, ck_tr_tot
    ck_nfail = ck_nfail + 1
  endif
  if (ck_nonherm .and. ck_c1_right <= 1.d-4) then
    print *, 'FAIL consumer_check_tc: C1 bilinear and right-only ' // &
      'transition matrices do not differ'
    ck_nfail = ck_nfail + 1
  endif

  ! C2: AO transition matrices from L * T_mo * R^T.
  allocate(ck_ao(ao_num,ao_num,N_states,N_states))
  allocate(ck_ao_sp(ao_num,ao_num,N_states,N_states))
  allocate(ck_ao_r(ao_num,ao_num,N_states,N_states))
  ck_ao = 0.d0
  ck_ao_sp = 0.d0
  ck_ao_r = 0.d0
  do ck_k = 1, N_states
    do ck_l = 1, N_states
      do ck_j = 1, mo_num
        do ck_i = 1, mo_num
          do ck_h = 1, ao_num
            do ck_p = 1, ao_num
              ck_ao(ck_p,ck_h,ck_k,ck_l) = &
                ck_ao(ck_p,ck_h,ck_k,ck_l) + &
                mo_l_coef(ck_p,ck_j) * &
                tc_transition_matrix_mo(ck_j,ck_i,ck_k,ck_l) * &
                mo_r_coef(ck_h,ck_i)
              ck_ao_sp(ck_p,ck_h,ck_k,ck_l) = &
                ck_ao_sp(ck_p,ck_h,ck_k,ck_l) + &
                mo_l_coef(ck_p,ck_j) * &
                tc_spin_transition_matrix_mo(ck_j,ck_i,ck_k,ck_l) * &
                mo_r_coef(ck_h,ck_i)
              ck_ao_r(ck_p,ck_h,ck_k,ck_l) = &
                ck_ao_r(ck_p,ck_h,ck_k,ck_l) + &
                mo_l_coef(ck_p,ck_j) * &
                ck_ref_r(ck_j,ck_i,ck_k,ck_l) * &
                mo_r_coef(ck_h,ck_i)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  ck_c2 = 0.d0
  ck_c2_spin = 0.d0
  ck_c2_right = 0.d0
  do ck_k = 1, N_states
    do ck_l = 1, N_states
      do ck_p = 1, ao_num
        do ck_h = 1, ao_num
          ck_err = dabs(tc_transition_matrix_ao(ck_p,ck_h,ck_k,ck_l) - &
            ck_ao(ck_p,ck_h,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c2 = max(ck_c2, ck_err)
          ck_err = dabs(tc_spin_transition_matrix_ao(ck_p,ck_h,ck_k,ck_l) - &
            ck_ao_sp(ck_p,ck_h,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c2_spin = max(ck_c2_spin, ck_err)
          ck_err = dabs(tc_transition_matrix_ao(ck_p,ck_h,ck_k,ck_l) - &
            ck_ao_r(ck_p,ck_h,ck_k,ck_l))
          if (isnan(ck_err)) ck_finite = .False.
          ck_c2_right = max(ck_c2_right, ck_err)
        enddo
      enddo
    enddo
  enddo
  if (ck_c2 <= 1.d-11 .and. ck_c2_spin <= 1.d-11) then
    print *, 'PASS consumer_check_tc: C2 AO transition matrices match L*T*R^T'
  else
    print '(A,2ES16.6)', 'FAIL consumer_check_tc: C2 AO transition ' // &
      'matrix mismatch: ', ck_c2, ck_c2_spin
    ck_nfail = ck_nfail + 1
  endif
  if (ck_nonherm .and. ck_c2_right <= 1.d-4) then
    print *, 'FAIL consumer_check_tc: C2 bilinear and right-only AO ' // &
      'transition matrices do not differ'
    ck_nfail = ck_nfail + 1
  endif

  ! C3: TC natural-orbital eigen/overlap invariants (Hermitian fixtures).
  ck_c3_res = 0.d0
  ck_c3_biorth = 0.d0
  ck_c3_trunc = 0.d0
  ck_c3_ov = 0.d0
  ck_c3_ao = 0.d0
  if (ck_max_lr < 1.d-8) then
    PROVIDE natorb_tc_reigvec_mo natorb_tc_leigvec_mo natorb_tc_eigval
    PROVIDE fock_diag_sorted_r_natorb fock_diag_sorted_l_natorb
    PROVIDE fock_diag_sorted_v_natorb
    PROVIDE natorb_tc_reigvec_ao natorb_tc_leigvec_ao
    PROVIDE overlap_natorb_tc_eigvec_ao
    allocate(ck_dmat(mo_num,mo_num), ck_sm(mo_num,mo_num))
    ck_dmat(1:mo_num,1:mo_num) = -tc_transition_matrix_mo(1:mo_num,1:mo_num,1,1)
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        if (dabs(ck_dmat(ck_i,ck_j)) < 1.d-6) ck_dmat(ck_i,ck_j) = 0.d0
      enddo
    enddo
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        ck_acc = 0.d0
        do ck_k = 1, mo_num
          ck_acc = ck_acc + ck_dmat(ck_i,ck_k) * &
            natorb_tc_reigvec_mo(ck_k,ck_j)
        enddo
        ck_err = dabs(ck_acc - natorb_tc_eigval(ck_j) * &
          natorb_tc_reigvec_mo(ck_i,ck_j))
        if (isnan(ck_err)) ck_finite = .False.
        ck_c3_res = max(ck_c3_res, ck_err)
      enddo
    enddo
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        ck_acc = 0.d0
        do ck_k = 1, mo_num
          ck_acc = ck_acc + natorb_tc_leigvec_mo(ck_k,ck_i) * &
            natorb_tc_reigvec_mo(ck_k,ck_j)
        enddo
        ck_sm(ck_i,ck_j) = ck_acc
      enddo
    enddo
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        if (ck_i == ck_j) then
          if (ck_sm(ck_i,ck_i) >= 0.d0) then
            ck_err = dabs(ck_sm(ck_i,ck_i) - 1.d0)
          else
            ck_err = dabs(ck_sm(ck_i,ck_i) + 1.d0)
          endif
        else
          ck_err = dabs(ck_sm(ck_i,ck_j))
        endif
        if (isnan(ck_err)) ck_finite = .False.
        ck_c3_biorth = max(ck_c3_biorth, ck_err)
      enddo
    enddo
    ck_sum_eig = 0.d0
    ck_trace_d = 0.d0
    do ck_i = 1, mo_num
      ck_sum_eig = ck_sum_eig + natorb_tc_eigval(ck_i)
      ck_trace_d = ck_trace_d + ck_dmat(ck_i,ck_i)
    enddo
    ck_c3_trunc = dabs(ck_sum_eig - ck_trace_d)
    ck_ov = 0.d0
    do ck_i = 1, N_det
      ck_ov = ck_ov + psi_l_coef_bi_ortho(ck_i,1) * &
        psi_r_coef_bi_ortho(ck_i,1)
    enddo
    ck_c3_ov = dabs(ck_sum_eig + &
      dble(elec_alpha_num + elec_beta_num) * ck_ov)
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        ck_acc = 0.d0
        do ck_k = 1, mo_num
          ck_acc = ck_acc + fock_diag_sorted_l_natorb(ck_k,ck_i) * &
            fock_diag_sorted_r_natorb(ck_k,ck_j)
        enddo
        ck_err = dabs(ck_acc - overlap_natorb_tc_eigvec_ao(ck_i,ck_j))
        if (isnan(ck_err)) ck_finite = .False.
        ck_c3_ao = max(ck_c3_ao, ck_err)
      enddo
    enddo
    deallocate(ck_dmat, ck_sm)
    if (ck_c3_res <= 1.d-8 .and. ck_c3_biorth <= 1.d-8 .and. &
        ck_c3_trunc <= 1.d-8 .and. ck_c3_ov <= 1.d-8 .and. &
        ck_c3_ao <= 1.d-8) then
      print *, 'PASS consumer_check_tc: C3 natorb eigen/overlap invariants'
    else
      print '(A,5ES16.6)', 'FAIL consumer_check_tc: C3 natorb ' // &
        'invariant error: ', ck_c3_res, ck_c3_biorth, ck_c3_trunc, &
        ck_c3_ov, ck_c3_ao
      ck_nfail = ck_nfail + 1
    endif
  else
    print *, 'SKIP consumer_check_tc: C3 natorb on non-Hermitian fixture'
  endif

  ! C4: QMC left export permutation against the provider order map.
  ck_c4 = 0.d0
  ck_c4_val = 0.d0
  ck_c4_diff = 0.d0
  ck_c4_right = 0.d0
  if (N_det == 1) then
    do ck_k = 1, N_states
      ck_err = dabs(psi_bitcleft_bilinear_matrix_values(1,ck_k) - 1.d0)
      if (isnan(ck_err)) ck_finite = .False.
      ck_c4_val = max(ck_c4_val, ck_err)
      ck_err = dabs(psi_l_coef_bi_ortho(1,ck_k) - 1.d0)
      if (isnan(ck_err)) ck_finite = .False.
      ck_c4_diff = max(ck_c4_diff, ck_err)
    enddo
    if (ck_c4_val == 0.d0) then
      print *, 'PASS consumer_check_tc: C4 N_det=1 shortcut value is ' // &
        'exactly 1.0'
    else
      print '(A,ES16.6)', 'FAIL consumer_check_tc: C4 N_det=1 shortcut ' // &
        'value: ', ck_c4_val
      ck_nfail = ck_nfail + 1
    endif
    if (ck_c4_diff > 1.d-12) then
      print *, 'UNSUPPORTED consumer_check_tc: N_det=1 left QMC ' // &
        'shortcut writes 1.0'
      print '(A,ES24.16)', '  max |psi_l_coef_bi_ortho(1,:) - 1| = ', &
        ck_c4_diff
      ck_nunsup = ck_nunsup + 1
    endif
  else
    do ck_i = 1, N_det
      ck_pos = psi_bilinear_matrix_order(ck_i)
      if (ck_pos < 1_size_t .or. ck_pos > N_det) then
        print *, 'FAIL consumer_check_tc: C4 order map out of range'
        ck_nfail = ck_nfail + 1
        cycle
      endif
      do ck_k = 1, N_states
        ck_err = dabs(psi_bitcleft_bilinear_matrix_values(ck_i,ck_k) - &
          psi_l_coef_bi_ortho(ck_pos,ck_k))
        if (isnan(ck_err)) ck_finite = .False.
        ck_c4 = max(ck_c4, ck_err)
        ck_err = dabs(psi_l_coef_bi_ortho(ck_pos,ck_k) - &
          psi_r_coef_bi_ortho(ck_pos,ck_k))
        if (isnan(ck_err)) ck_finite = .False.
        ck_c4_right = max(ck_c4_right, ck_err)
      enddo
    enddo
    if (ck_c4 <= 1.d-13) then
      print *, 'PASS consumer_check_tc: C4 left QMC permutation matches ' // &
        'psi_l_coef_bi_ortho'
    else
      print '(A,ES16.6)', 'FAIL consumer_check_tc: C4 QMC left ' // &
        'permutation mismatch: ', ck_c4
      ck_nfail = ck_nfail + 1
    endif
    if (ck_nonherm .and. ck_c4_right <= 1.d-4) then
      print *, 'FAIL consumer_check_tc: C4 permuted left array does ' // &
        'not differ from the right vector'
      ck_nfail = ck_nfail + 1
    endif
  endif

  ! C5: generic one-body density uses psi_coef (right only).
  allocate(ck_dm(mo_num,mo_num,N_states))
  do ck_k = 1, N_states
    do ck_i = 1, mo_num
      do ck_j = 1, mo_num
        ck_dm(ck_i,ck_j,ck_k) = one_e_dm_mo_alpha(ck_i,ck_j,ck_k) + &
          one_e_dm_mo_beta(ck_i,ck_j,ck_k)
      enddo
    enddo
  enddo
  ck_c5_direct = 0.d0
  ck_c5_transp = 0.d0
  do ck_i = 1, mo_num
    do ck_j = 1, mo_num
      ck_err = dabs(ck_dm(ck_i,ck_j,1) - &
        tc_transition_matrix_mo(ck_i,ck_j,1,1))
      if (isnan(ck_err)) ck_finite = .False.
      ck_c5_direct = max(ck_c5_direct, ck_err)
      ck_err = dabs(ck_dm(ck_i,ck_j,1) - &
        tc_transition_matrix_mo(ck_j,ck_i,1,1))
      if (isnan(ck_err)) ck_finite = .False.
      ck_c5_transp = max(ck_c5_transp, ck_err)
    enddo
  enddo
  ck_c5 = min(ck_c5_direct, ck_c5_transp)
  deallocate(ck_dm)
  print '(A,ES24.16)', 'UNSUPPORTED consumer_check_tc: generic ' // &
    'one-body density uses psi_coef (right only), mismatch = ', ck_c5
  ck_nunsup = ck_nunsup + 1
  if (ck_nonherm .and. ck_c5 <= 1.d-4) then
    print *, 'FAIL consumer_check_tc: C5 generic density does not ' // &
      'differ from the bilinear density'
    ck_nfail = ck_nfail + 1
  endif

  if (.not. ck_finite) then
    print *, 'FAIL consumer_check_tc: non-finite or ' // &
      'non-discriminating value'
    ck_nfail = ck_nfail + 1
  endif
  if (ck_nfail > 0) then
    print *, 'FAIL consumer_check_tc: one or more invariants failed'
    stop 1
  endif
  if (ck_nunsup > 0) then
    print '(A,I0,A)', 'consumer_check_tc: ', ck_nunsup, &
      ' unsupported consumer(s) reported'
    stop 2
  endif
  print *, 'PASS consumer_check_tc: all supported consumers clean'

end
