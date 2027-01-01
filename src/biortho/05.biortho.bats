#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

# Unit test of the additive T3a/T6d core work: diag_nonsym_bi and
# diag_nonsym_right of src/utils/linear_algebra.irp.f, plus the bi_ortho_*
# utilities of src/bi_ortho/biortho.irp.f.
#
# It reads no EZFIO file and no keyword: the binary is run directly, so
# the case is numbered 05, before every test that needs an EZFIO
# (00.create) or an integral library (10.libcint, 10.hf).
#
# The program prints one 'PASS case_x' line per synthetic case and exits
# non-zero when one fails. Warnings from cases c, d, g and h are expected;
# case i also checks the INFO and non-finite-input warnings. There are no
# skips: a missing executable is a test failure.

function run_test_biortho() {
  local exe
  exe=$(awk '/^test_biortho / { print $2 }' < "$QP_ROOT"/data/executables)
  exe=$(echo "$exe" | sed "s|\$QP_ROOT|$QP_ROOT|")
  if [[ ! -x "$exe" ]]
  then
    echo "missing test_biortho executable: $exe" >&2
    return 1
  fi
  run "$exe"
}

@test "nine synthetic cases PASS" {
  run_test_biortho
  [ "$status" -eq 0 ]
  [ "$(echo "$output" | grep -c 'PASS case_')" -eq 9 ]
  echo "$output" | grep -q 'PASS case_a diagonalisable non-symmetric'
  echo "$output" | grep -q 'PASS case_b complex pair'
  echo "$output" | grep -q 'PASS case_c defective jordan block'
  echo "$output" | grep -q 'PASS case_d degenerate eigenvalues'
  echo "$output" | grep -q 'PASS case_e diag_nonsym_right pair adjacency'
  echo "$output" | grep -q 'PASS case_f normalization gauge and idempotence'
  echo "$output" | grep -q 'PASS case_g complex and small-imaginary pairs'
  echo "$output" | grep -q 'PASS case_h sorted defective per-mode RCOND'
  echo "$output" | grep -q 'PASS case_i INFO and non-finite handling'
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

@test "normalization is idempotent and preserves the right gauge" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS case_f normalization gauge and idempotence'
}

@test "complex and small-imaginary pairs keep their mode maps and residuals" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS case_g complex and small-imaginary pairs'
}

@test "sorted RCOND diagnostics name the defective modes" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS case_h sorted defective per-mode RCOND'
  echo "$output" | grep -E 'eigenvalue.*3\.0'
  echo "$output" | grep -E 'eigenvector.*3\.0'
}

@test "INFO and non-finite inputs return zeroed outputs" {
  run_test_biortho
  [ "$status" -eq 0 ]
  echo "$output" | grep -q 'PASS case_i INFO and non-finite handling'
  echo "$output" | grep -q 'dgeevx returned INFO'
  echo "$output" | grep -q 'non-finite input'
}
