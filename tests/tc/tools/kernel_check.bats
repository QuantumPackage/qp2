#!/usr/bin/env bats

# Kernel-level tau=0 test of the CIPSI selection kernel (T5a, section 5 of
# docs/specs/t5a-kernel-design.md). Two binaries, one per body set, each
# in the closure that carries its own kernel:
#
#  * kernel_check_h (src/fci) links the Hermitian bodies of
#    src/selectors_kernel: on the first 10 determinants of a `qp run fci`
#    wave function it asserts kernel_elem_l == kernel_elem_r element-wise
#    and kernel_diag == the i_H_j diagonal.
#  * kernel_check_tc (src/transcorrelated, the module that hosts the
#    transcorrelated executable) links the transcorrelated bodies: on a
#    tau=0 wave function (env_type
#    Prod_Gauss with env_expo = 0, i.e. a Jastrow factor of 1, the
#    protocol of tests/tc/tools/tau0_check.py) it asserts
#    |sum_i l_i r_i - 1| < 1e-12, kernel_elem_l == kernel_elem_r to 1e-14
#    and that every kernel value is the one the fork evaluates today
#    (htilde_mu_mat_opt_bi_ortho_no_3e_both, diag_htilde_mu_mat_fock_bi_ortho,
#    eigval_right_tc_bi_orth, psi_selectors_coef_transp_tc).
#
# An energy-only tau=0 check cannot see a swapped left/right side (it is
# quadratic in the element); these two can.
#
# The binaries are not part of the gate `bats src/biortho/05.biortho.bats`
# and create their own EZFIO files in the current directory.

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

function have_prog() {
  grep -q "^$1 " "$QP_ROOT"/data/executables
}

@test "hermitian kernel: element symmetry and Fock diagonal" {
  have_prog kernel_check_h || { echo 'kernel_check_h is not built'; return 1; }
  rm -rf kcheck_h.ezfio
  qp create_ezfio -b cc-pVDZ "$QP_ROOT"/tests/input/h2o.xyz \
    -o kcheck_h.ezfio > create_h.log 2>&1
  qp set_file kcheck_h.ezfio
  qp run scf > scf_h.log 2>&1
  qp set determinants read_wf False
  qp set determinants n_det_max 20
  qp set perturbation do_pt2 False
  OMP_NUM_THREADS=1 qp run fci > fci_h.log 2>&1
  run qp run kernel_check_h
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS kernel_elem_l == kernel_elem_r'
  echo "$output" | grep -q 'PASS kernel_diag == i_H_j diagonal'
  echo "$output" | grep -q 'PASS kernel_accumulate == the inline accounting'
  echo "$output" | grep -q 'PASS kernel_weight == the inline weight'
}

@test "transcorrelated kernel at tau=0" {
  have_prog kernel_check_tc || { echo 'kernel_check_tc is not built'; return 1; }
  rm -rf kcheck_tc.ezfio
  qp create_ezfio -b cc-pVDZ "$QP_ROOT"/tests/input/h2o.xyz \
    -o kcheck_tc.ezfio > create_tc.log 2>&1
  qp set_file kcheck_tc.ezfio
  qp run scf > scf_tc.log 2>&1
  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_keywords tc_save_mem True
  qp set ao_two_e_ints io_ao_cholesky Write
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian j2e_type Mu
  qp set tc_hamiltonian env_type Prod_Gauss
  qp set tc_hamiltonian env_coef "[1.0, 1.0, 1.0]"
  qp set tc_hamiltonian env_expo "[0.0, 0.0, 0.0]"
  qp set determinants read_wf False
  qp set determinants s2_eig False
  qp set determinants n_det_max 10
  qp set perturbation do_pt2 False
  qp set davidson_keywords n_det_max_full 1000
  OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > fci_tc.log 2>&1
  # the fci run wrote the Cholesky vectors (io_ao_cholesky Write): read them
  # instead of recomputing them (a serial 25-AO pivoted Cholesky at 1e-12
  # takes > 40 min on this class of machine; measured 2026-12-27).
  qp set ao_two_e_ints io_ao_cholesky Read
  qp set determinants read_wf True
  run qp run kernel_check_tc
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS kernel_elem_l == kernel_elem_r at tau=0'
  echo "$output" | grep -q 'PASS the kernel reproduces the fork values'
  echo "$output" | grep -q 'PASS psi_det_sorted == psi_det_sorted_tc and the singles elements reproduce the fork values'
  echo "$output" | grep -q 'PASS kernel_accumulate == the fork split (plain) and core accounting (shifted)'
  echo "$output" | grep -q 'PASS kernel_weight == the fork weight'
}
