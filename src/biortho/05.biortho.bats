#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

# Unit test of the additive T3a core work: diag_nonsym_bi and
# diag_nonsym_right of src/utils/linear_algebra.irp.f, plus the bi_ortho_*
# utilities of src/bi_ortho/biortho.irp.f.
#
# It reads no EZFIO file and no keyword: the binary is run directly, so
# the case is numbered 05, before every test that needs an EZFIO
# (00.create) or an integral library (10.libcint, 10.hf).
#
# The program prints one 'PASS case_x' line per synthetic case and exits
# non-zero when one fails; the WARNING lines of cases c and d are part of
# the expected output.

function run_test_biortho() {
  local exe
  exe=$(awk '/^test_biortho / { print $2 }' < "$QP_ROOT"/data/executables)
  exe=$(echo "$exe" | sed "s|\$QP_ROOT|$QP_ROOT|")
  if [[ ! -x "$exe" ]]
  then
    skip
  fi
  run "$exe"
}

@test "five synthetic cases PASS" {
  run_test_biortho
  [ "$status" -eq 0 ]
  [ "$(echo "$output" | grep -c 'PASS case_')" -eq 5 ]
  echo "$output" | grep -q 'PASS case_a diagonalisable non-symmetric'
  echo "$output" | grep -q 'PASS case_b complex pair'
  echo "$output" | grep -q 'PASS case_c defective jordan block'
  echo "$output" | grep -q 'PASS case_d degenerate eigenvalues'
  echo "$output" | grep -q 'PASS case_e diag_nonsym_right pair adjacency'
}

@test "defective jordan block warns and does not stop" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'WARNING diag_nonsym_bi: ill-conditioned'
  echo "$output" | grep -q 'PASS case_c defective jordan block'
}

@test "degenerate defective block is reported, not fatal" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'WARNING bi_ortho_qr: biorthogonally rank deficient'
  echo "$output" | grep -q 'PASS case_d degenerate eigenvalues'
}

@test "diag_nonsym_right keeps a complex pair adjacent" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS case_e diag_nonsym_right pair adjacency'
}
