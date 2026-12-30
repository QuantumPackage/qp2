#!/usr/bin/env bats

# T6d wavefunction lifecycle/restart checks. All EZFIO directories below are
# generated test copies; no input fixture is modified. The audit programs use
# the legacy diagonalize_CI_tc_bi_ortho caller, not diag_nonsym_bi.

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

function have_prog() {
  grep -q "^$1 " "$QP_ROOT"/data/executables
}

function require_prog() {
  if ! have_prog "$1"; then
    echo "required program $1 is not built"
    return 1
  fi
}

# Build one tau=0, ten-determinant fixture. The marker only avoids repeating
# the expensive SCF/integral setup when the three tests run in one Bats file.
function ensure_base() {
  local ezfio=life_base.ezfio
  if test -f "$ezfio/.lifecycle_base"; then
    return 0
  fi
  rm -rf "$ezfio"
  qp create_ezfio -b cc-pVDZ "$QP_ROOT"/tests/input/h2o.xyz \
    -o "$ezfio" > life_base_create.log 2>&1 || return 1
  qp set_file "$ezfio" || return 1
  qp run scf > life_base_scf.log 2>&1 || return 1
  qp set tc_hamiltonian tc_integ_type numeric || return 1
  qp set tc_keywords tc_save_mem True || return 1
  qp set ao_two_e_ints io_ao_cholesky Write || return 1
  qp set tc_hamiltonian j1e_type None || return 1
  qp set tc_hamiltonian j2e_type Mu || return 1
  qp set tc_hamiltonian env_type Prod_Gauss || return 1
  qp set tc_hamiltonian env_coef "[1.0, 1.0, 1.0]" || return 1
  qp set tc_hamiltonian env_expo "[0.0, 0.0, 0.0]" || return 1
  qp set determinants read_wf False || return 1
  qp set determinants s2_eig False || return 1
  qp set determinants n_det_max 10 || return 1
  qp set perturbation do_pt2 False || return 1
  qp set davidson_keywords n_det_max_full 1000 || return 1
  qp set tc_keywords save_sorted_tc_wf False || return 1
  if ! OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > life_base_fci.log 2>&1; then
    cat life_base_fci.log
    return 1
  fi
  qp set ao_two_e_ints io_ao_cholesky Read || return 1
  qp set determinants read_wf True || return 1
  touch "$ezfio/.lifecycle_base"
}

@test "TC lifecycle: full diagonalization, saved arrays, dedicated and fallback restart" {
  require_prog lifecycle_check_tc || return 1
  require_prog audit_sorted_tc || return 1
  ensure_base || return 1

  rm -rf life_full.ezfio life_restart.ezfio life_fallback.ezfio
  cp -R life_base.ezfio life_full.ezfio
  qp set_file life_full.ezfio || return 1
  # Cover the sorted save branch as well as the unsorted N_states=2/Davidson cases.
  qp set tc_keywords save_sorted_tc_wf True || return 1
  run qp run lifecycle_check_tc
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -Fq 'Computing the left/right eigenvectors with lapack'
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: psi_coef == abs(l*r) after diagonalize'
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: saved determinants/psi_coef == right coefficients'
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: saved determinant identity and left/right arrays'

  cp -R life_full.ezfio life_restart.ezfio
  cp -R life_full.ezfio life_fallback.ezfio
  # Exercise the legacy fallback only in this copied EZFIO directory.
  rm -f life_fallback.ezfio/bi_ortho/psi_l_coef_bi_ortho.gz \
    life_fallback.ezfio/bi_ortho/psi_r_coef_bi_ortho.gz

  qp set_file life_restart.ezfio || return 1
  # Status 2 is intentional: the structural restart audit passes, while T6d
  # declares the saved-right versus in-memory |l*r| mismatch unsupported.
  run qp run audit_sorted_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'PASS audit_sorted_tc: dedicated/fallback arrays and determinant maps read'
  echo "$output" | grep -Fq 'max |psi_coef - abs(l*r)| on restart'
  echo "$output" | grep -Fq 'UNSUPPORTED audit_sorted_tc: saved determinants/psi_coef is the right vector'

  qp set_file life_fallback.ezfio || return 1
  run qp run audit_sorted_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'psi_l_coef_bi_ortho are psi_coef'
  echo "$output" | grep -Fq 'psi_r_coef_bi_ortho are psi_coef'
  echo "$output" | grep -Fq 'PASS audit_sorted_tc: dedicated/fallback arrays and determinant maps read'
  echo "$output" | grep -Fq 'UNSUPPORTED audit_sorted_tc: saved determinants/psi_coef is the right vector'
}

@test "TC lifecycle: N_states=2 full diagonalization and kernel" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog lifecycle_check_tc || return 1
  require_prog audit_sorted_tc || return 1
  require_prog kernel_check_tc || return 1
  ensure_base || return 1

  rm -rf life_n2.ezfio
  cp -R life_base.ezfio life_n2.ezfio
  qp set_file life_n2.ezfio || return 1
  # Keep the saved determinants, but regenerate all state-dependent arrays
  # for two states in this copy. The fallback then supplies the initial l/r.
  rm -f life_n2.ezfio/determinants/psi_coef.gz \
    life_n2.ezfio/determinants/psi_coef_qp_edit.gz \
    life_n2.ezfio/determinants/state_average_weight.gz \
    life_n2.ezfio/bi_ortho/psi_l_coef_bi_ortho.gz \
    life_n2.ezfio/bi_ortho/psi_r_coef_bi_ortho.gz
  qp set determinants read_wf True || return 1
  qp set determinants n_states 2 || return 1
  qp set determinants n_det_max 10 || return 1
  qp set determinants s2_eig False || return 1
  qp set perturbation do_pt2 False || return 1
  qp set tc_keywords save_sorted_tc_wf False || return 1
  qp set davidson_keywords n_det_max_full 1000 || return 1
  if ! OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > life_n2_fci.log 2>&1; then
    cat life_n2_fci.log
    return 1
  fi
  if grep -Eq 'EZFIO Error|NaN' life_n2_fci.log; then
    cat life_n2_fci.log
    return 1
  fi

  run qp run lifecycle_check_tc
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: psi_coef == abs(l*r) after diagonalize'
  run qp run kernel_check_tc
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -Fq 'PASS determinant and sort-key maps for N_states > 1'

  run qp run audit_sorted_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'max |psi_coef - abs(l*r)| on restart'
  echo "$output" | grep -Fq 'UNSUPPORTED audit_sorted_tc: saved determinants/psi_coef is the right vector'
}

@test "TC lifecycle: Davidson branch retains the coefficient contract" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog lifecycle_check_tc || return 1
  ensure_base || return 1

  rm -rf life_dav.ezfio
  cp -R life_base.ezfio life_dav.ezfio
  qp set_file life_dav.ezfio || return 1
  qp set determinants read_wf True || return 1
  qp set determinants n_det_max 20 || return 1
  qp set perturbation do_pt2 False || return 1
  qp set tc_keywords save_sorted_tc_wf False || return 1
  qp set davidson_keywords n_det_max_full 1000 || return 1
  if ! OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > life_dav_grow.log 2>&1; then
    cat life_dav_grow.log
    return 1
  fi
  # Davidson requires N_det >= 3*n_states_diag; the grow run reaches 20.
  qp set davidson_keywords n_det_max_full 1 || return 1
  run qp run lifecycle_check_tc
  echo "$output"
  [ "$status" -eq 0 ]
  echo "$output" | grep -Fq 'Computing the left-eigenvector'
  echo "$output" | grep -Fq 'Davidson Diagonalization'
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: psi_coef == abs(l*r) after diagonalize'
  echo "$output" | grep -Fq 'PASS lifecycle_check_tc: saved determinants/psi_coef == right coefficients'
}
