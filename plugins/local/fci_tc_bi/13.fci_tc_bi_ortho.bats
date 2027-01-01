#!/usr/bin/env bats

# T1b repairs, base c9af922d67dae7a5d25bc4a4a52abeda7b2017dc. This file
# consumed O_tc_scf from 11.tc_scf.bats; it now recreates it when missing
# (ensure_tc_scf replays 11's protocol for the O case), so
# `bats 13.fci_tc_bi_ortho.bats` alone is valid on a clean tests/work, and it
# still takes the fast path when 11 and 31 ran first, as in the A2 order.
#
# T6c: the final E+rPT2 is read from the TC JSON method record.  The shared
# /results/cipsi history remains available, while
# /results/tc_bi_ortho/states/extrapolated_energy is the exact final summary
# quantity used by this assertion.  stdout is only the human log.
source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

set -o pipefail


# Self-sufficiency helper: recreate O_tc_scf only when it is missing,
# replaying 11.tc_scf.bats' protocol for O verbatim (cc-pcvdz, `-m 3`, SCF,
# then the tc_hamiltonian/hamiltonian block and tc_scf). The marker is
# the tc_scf scalar, which only a completed 11 writes.
# usage: ensure_tc_scf <case> [extra create_ezfio args...]
function ensure_tc_scf() {
  local case=$1; shift
  local ezfio=${case}_tc_scf
  if test -s "${ezfio}/tc_scf/tcscf_energy"; then
    return 0
  fi
  rm -rf "$ezfio"
  echo "$case" > "${case}.xyz"
  qp create_ezfio -b cc-pcvdz "${case}.xyz" -o "$ezfio" "$@"
  qp run scf

  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian env_type Sum_Gauss
  qp set hamiltonian mu_erf 0.87
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian env_coef "[1.]"
  qp set tc_hamiltonian env_expo "[1.5]"

  qp run tc_scf | tee "${ezfio}.tc_scf.out"
  return 0
}

function run_O() {
  ensure_tc_scf O -m 3
  qp set_file O_tc_scf
  FILE=O_tc_scf/bi_ortho/psi_l_coef_bi_ortho.gz
  if test -f "$FILE"; then
    rm O_tc_scf/bi_ortho/psi*
  fi
  qp set determinants n_det_max 20000
  file=${EZFIO_FILE}.fci_tc_bi_ortho.out
  qp run fci_tc_bi_ortho > "$file" 2>&1
  rc=$?
  cat "$file"
  test "$rc" -eq 0
  # Re-pinned in T1b at base c9af922d from the run this file performs
  # (forward/A2 order, binaries of 2026-12-17 12:32-12:33):
  #   -74.971156353262742   (N_det = 25064, stopped on |PT2| = 6.9e-5 < pt2_max)
  # Observed spread over three independent runs (forward x2, reverse x1):
  #   -74.97115624 / -74.97115635 / -74.97115638, i.e. 1.4e-7, with N_det
  #   32471 / 25064 / (reverse) -- the stopping point is the stochastic |PT2|,
  #   the energy is stable. The 2023 reference -74.971188861115309 is
  #   reproduced by today's code to +3.25e-5, so this re-pin is a provenance
  #   refresh, not a correction: no drift of the PT2 path was found.
  eref=-74.971156353262742
  energy="$(python3 "$QP_ROOT/tests/tc/tools/json_extract.py" \
    "$EZFIO_FILE" fci_tc_bi_ortho \
    results/tc_bi_ortho/states/extrapolated_energy --index 0 \
    --copy "${EZFIO_FILE}.fci_tc_bi_ortho.json")"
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
  qp set tc_hamiltonian tc_integ_type numeric
  qp set tc_hamiltonian noL_standard True
  qp set tc_hamiltonian three_body_h_tc False
  qp set tc_hamiltonian env_type None
  qp set tc_hamiltonian j1e_type None
  qp set tc_hamiltonian j2e_type Mu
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
