#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc


function get_e() {
  grep "eigval_right_tc_bi_orth" $1 | cut -d '=' -f 2 | xargs
}

function run_Ne() {
  qp set_file Ne_tc_scf
  qp run cisd
  qp run tc_bi_ortho | tee Ne_tc_scf.cisd_tc_bi_ortho.out
  eref=-128.77020441279302
  energy=$(get_e Ne_tc_scf.cisd_tc_bi_ortho.out)
  eq $energy $eref 2e-4
}


@test "Ne" {
 run_Ne
}


function run_C() {
  qp set_file C_tc_scf
  qp run cisd
  qp run tc_bi_ortho | tee C_tc_scf.cisd_tc_bi_ortho.out
  eref=-37.757536149952514
  energy=$(get_e C_tc_scf.cisd_tc_bi_ortho.out)
  eq $energy $eref 2e-4
}


@test "C" {
 run_C
}

function run_O() {
  qp set_file C_tc_scf
  qp run cisd
  qp run tc_bi_ortho | tee O_tc_scf.cisd_tc_bi_ortho.out
  eref=-74.908518517716161
  energy=$(get_e O_tc_scf.cisd_tc_bi_ortho.out)
  eq $energy $eref 2e-4
}


@test "O" {
 run_O
}

# Complex pairs of eigenvalues in the nonsymmetric Davidson: a pair is never cut
# at n_states_diag, and pairs with a small imaginary part or almost defective.
# The model matrices do not depend on the EZFIO file.
function run_complex_pairs() {
  rm -rf He_davidson_pairs
  echo He > He_davidson_pairs.xyz
  qp create_ezfio -b 6-31g He_davidson_pairs.xyz -o He_davidson_pairs
  file=He_davidson_pairs.out
  qp run test_tc_davidson_pairs | tee $file
  n_failed="$(grep 'Number of failed tests' $file | cut -d '=' -f 2 | xargs)"
  test "$n_failed" = 0
}

@test "Davidson complex pairs" {
 run_complex_pairs
}
