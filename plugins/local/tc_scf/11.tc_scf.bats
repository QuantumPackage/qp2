#!/usr/bin/env bats

# T1b repair (base c9af922d67dae7a5d25bc4a4a52abeda7b2017dc): the extraction
# key was `bitc_energy`, which exists in no EZFIO group anywhere in the tree;
# T6c: assertions read results/tc_scf/scf_tc_energy from the tc_scf JSON
# record; the EZFIO scalar remains only the fixture-completion marker.
# This file is the *producer* of Ne/C/O/ch2_tc_scf for 31 and 13: it is run
# first in the spec A2 order and keeps that role. The upstream reference
# refresh is integrated with the local extraction repair.
source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

set -o pipefail


function check_tc_scf_run() {
  local converged
  converged="$(qp get tc_scf converged_tcscf)" || return 1
  case "$converged" in
    True|T|true|1) ;;
    *)
      echo "TC-SCF did not converge: $converged"
      return 1
      ;;
  esac

  python3 - "$EZFIO_FILE" "$QP_ROOT/scripts/utility" <<'PY'
import sys

sys.path.insert(0, sys.argv[2])
import qp_json

doc = qp_json.load_last(sys.argv[1])
status = (doc.get('run') or {}).get('status')
if status != 'completed':
    raise SystemExit('TC-SCF run.status is %r, expected completed' % status)
PY
}


function get_tc_scf_energy() {
  python3 "$QP_ROOT/tests/tc/tools/json_extract.py" "$EZFIO_FILE" \
    tc_scf results/tc_scf/scf_tc_energy
}


function run_Ne() {
  rm -rf Ne_tc_scf
  echo Ne > Ne.xyz
  qp create_ezfio -b cc-pcvdz Ne.xyz -o Ne_tc_scf
  qp run scf

  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian env_type Sum_Gauss
  qp set hamiltonian mu_erf 0.87
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian env_coef "[1.]"
  qp set tc_hamiltonian env_expo "[1.5]"

  qp run tc_scf > "${EZFIO_FILE}.tc_scf.out" 2>&1
  rc=$?
  cat "${EZFIO_FILE}.tc_scf.out"
  test "$rc" -eq 0
  check_tc_scf_run || return 1
  eref=-128.552172718688
  energy="$(get_tc_scf_energy)"
  eq $energy $eref 2e-4
}


@test "Ne" {
 run_Ne
}

function run_C() {
  rm -rf C_tc_scf
  echo C  > C.xyz
  qp create_ezfio -b cc-pcvdz C.xyz -o C_tc_scf -m 3
  qp run scf

  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian env_type Sum_Gauss
  qp set hamiltonian mu_erf 0.87
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian env_coef "[1.]"
  qp set tc_hamiltonian env_expo "[1.5]"

  qp run tc_scf > "${EZFIO_FILE}.tc_scf.out" 2>&1
  rc=$?
  cat "${EZFIO_FILE}.tc_scf.out"
  test "$rc" -eq 0
  check_tc_scf_run || return 1
  eref=-37.691251454597
  energy="$(get_tc_scf_energy)"
  eq $energy $eref 2e-4
}


@test "C" {
 run_C
}


function run_O() {
  rm -rf O_tc_scf
  echo O  > O.xyz
  qp create_ezfio -b cc-pcvdz O.xyz -o O_tc_scf -m 3
  qp run scf

  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian env_type Sum_Gauss
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian env_coef "[1.]"
  qp set tc_hamiltonian env_expo "[1.5]"
  qp set hamiltonian mu_erf 0.87

  qp run tc_scf > "${EZFIO_FILE}.tc_scf.out" 2>&1
  rc=$?
  cat "${EZFIO_FILE}.tc_scf.out"
  test "$rc" -eq 0
  check_tc_scf_run || return 1
  eref=-74.814695221100
  energy="$(get_tc_scf_energy)"
  eq $energy $eref 2e-4
}


@test "O" {
 run_O
}



function run_ch2() {
  rm -rf ch2_tc_scf
  cp ${QP_ROOT}/tests/input/ch2.xyz .
  qp create_ezfio -b "C:cc-pcvdz|H:cc-pvdz" ch2.xyz -o ch2_tc_scf
  qp run scf

  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian env_type Sum_Gauss
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian env_coef "[1., 1., 1.]"
  qp set tc_hamiltonian env_expo '[1.5,10000,10000]'
  qp set hamiltonian mu_erf 0.87

  qp run tc_scf > "${EZFIO_FILE}.tc_scf.out" 2>&1
  rc=$?
  cat "${EZFIO_FILE}.tc_scf.out"
  test "$rc" -eq 0
  check_tc_scf_run || return 1
  eref=-38.903238089847
  energy="$(get_tc_scf_energy)"
  eq $energy $eref 2e-4
}


@test "ch2" {
 run_ch2
}

