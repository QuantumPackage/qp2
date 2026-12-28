#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

# Jastrow without fitted parameter: erf two-body term with mu(r) from the
# HF density (mu_of_r_tc Rpa_density) and the Charge_Harmonizer one-body
# term with j1e_ch_scale = 2N/(N-1).
# Arguments: murho_type, env_type, reference energy

function run_O_rpa() {
  rm -rf O_tc_rpa
  echo O > O.xyz
  qp create_ezfio -b cc-pvdz O.xyz -o O_tc_rpa -m 3
  qp run scf

  qp set tc_keywords tc_integ_type numeric
  qp set jastrow env_type $2
  qp set jastrow env_expo "[19.763333333333333]"
  qp set jastrow env_coef "[1.0]"
  qp set jastrow j2e_type Mur
  qp set jastrow mu_of_r_tc Rpa_density
  qp set jastrow murho_type $1
  qp set jastrow mu_rho_min 0.2
  qp set jastrow j1e_type Charge_Harmonizer
  qp set jastrow j1e_ch_scale 2.285714285714286

  qp run tc_scf | tee ${EZFIO_FILE}.tc_scf.out
  energy="$(qp get tc_scf tcscf_energy)"
  eq $energy $3 1e-5
}


@test "O Rpa_density murho_type 0" {
 run_O_rpa 0 None -74.984573253578
}

@test "O Rpa_density murho_type 0, core envelope" {
 run_O_rpa 0 Sum_Gauss -74.929566239327
}

@test "O Rpa_density murho_type -1" {
 run_O_rpa -1 None -74.943490687079
}
