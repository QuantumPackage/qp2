#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

set -o pipefail


function run_O() {
  qp set_file O_tc_scf 
  FILE=O_tc_scf/tc_bi_ortho/psi_l_coef_bi_ortho.gz
  if test -f "$FILE"; then
    rm O_tc_scf/tc_bi_ortho/psi*
  fi
  qp set determinants n_det_max 20000
  file=${EZFIO_FILE}.fci_tc_bi_ortho.out
  qp run fci_tc_bi_ortho | tee $file || return $?
  eref=-74.971188861115309
  energy="$(grep '^ *E+rPT2  *=' $file | tail -1 | awk '{print $3}')"
  eq $energy $eref 1e-4
}


@test "O" {
 run_O 
}

# Singlet of the carbon atom: the triplet is lower, and only_expected_s2 must
# keep the Davidson diagonalization on the singlet.
function run_C_singlet() {
  rm -rf C_singlet_tc
  echo C > C_singlet.xyz
  qp create_ezfio -b 6-31g -m 1 C_singlet.xyz -o C_singlet_tc
  qp run scf
  qp set tc_keywords tc_integ_type numeric
  qp set tc_keywords noL_standard True
  qp set tc_keywords three_body_h_tc False
  qp set jastrow env_type None
  qp set jastrow j1e_type None
  qp set jastrow j2e_type Mu
  qp set hamiltonian mu_erf 0.87
  qp run tc_scf
  qp set determinants n_det_max 2000
  qp set davidson_keywords n_det_max_full 50
  qp set davidson_keywords only_expected_s2 True
  file=${EZFIO_FILE}.fci_tc_bi_ortho.out
  qp run fci_tc_bi_ortho | tee $file || return $?
  # the last diagonalization must be the Davidson one (N_det > n_det_max_full)
  ndet="$(grep '^ *N_det  *=' $file | tail -1 | awk '{print $3}')"
  test "$ndet" -gt "$(qp get davidson_keywords n_det_max_full)"
  grep -q 'Computing the right-eigenvector' $file
  s2="$(grep '<S2>' $file | tail -1 | awk '{print $3}')"
  eq $s2 0. 1e-6
  # n_det_max_full = 20000 (full diagonalization): -37.878400
  energy="$(grep '^ *E+rPT2  *=' $file | tail -1 | awk '{print $3}')"
  eq $energy -37.8784 3e-4
}

@test "C singlet" {
 run_C_singlet
}
