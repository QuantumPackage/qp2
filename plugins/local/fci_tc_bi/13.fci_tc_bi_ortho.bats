#!/usr/bin/env bats

# T1b repairs, base c9af922d67dae7a5d25bc4a4a52abeda7b2017dc. This file
# consumed O_tc_scf from 11.tc_scf.bats; it now recreates it when missing
# (ensure_tc_scf replays 11's protocol for the O case), so
# `bats 13.fci_tc_bi_ortho.bats` alone is valid on a clean tests/work, and it
# still takes the fast path when 11 and 31 ran first, as in the A2 order.
#
# D-e: the old extraction grepped 'E(before) +rPT2   =', a header that this
# tree never prints (and in BRE the parentheses are literal). What is printed,
# once per state and per CIPSI iteration, is
#   ` E+rPT2          =   -74.971049840223          +/-    1.1E-006`
# so the pattern below anchors on that leading space and `tail -1` keeps the
# last line, i.e. the final answer of the run. stdout is the only source
# today because neither fci_tc_bi_ortho nor diagonalize_tc_h calls json_init:
# AGENTS.md §9 says stdout is not a contract. T6/T8 replaces this extraction
# by a JSON record (/results/fci_tc_bi_ortho/...), not by a stricter grep.
source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc


# Self-sufficiency helper: recreate O_tc_scf only when it is missing,
# replaying 11.tc_scf.bats' protocol for O verbatim (cc-pcvdz, `-m 3`, SCF,
# then the tc_keywords/jastrow/hamiltonian block and tc_scf). The marker is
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

  qp set tc_keywords tc_integ_type numeric
  qp set jastrow env_type Sum_Gauss
  qp set hamiltonian mu_erf 0.87
  qp set jastrow j1e_type None
  qp set jastrow env_coef "[1.]"
  qp set jastrow env_expo "[1.5]"

  qp run tc_scf | tee "${ezfio}.tc_scf.out"
  return 0
}

function run_O() {
  ensure_tc_scf O -m 3
  qp set_file O_tc_scf
  FILE=O_tc_scf/tc_bi_ortho/psi_l_coef_bi_ortho.gz
  if test -f "$FILE"; then
    rm O_tc_scf/tc_bi_ortho/psi*
  fi
  qp set determinants n_det_max 20000
  file=${EZFIO_FILE}.fci_tc_bi_ortho.out
  qp run fci_tc_bi_ortho | tee $file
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
  energy="$(grep -E '^ E\+rPT2 +=' "$file" | tail -1 | sed -E 's/^ *E\+rPT2 *= *//; s/ .*//')"
  eq $energy $eref 1e-4
}


@test "O" {
 run_O 
}


