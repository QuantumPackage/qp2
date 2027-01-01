#!/usr/bin/env bats

# T1b repairs, base c9af922d67dae7a5d25bc4a4a52abeda7b2017dc. This file
# consumed Ne/C/O_tc_scf from 11.tc_scf.bats; it now recreates a missing
# EZFIO itself (see ensure_tc_scf), so `bats 31.tc_bi_ortho.bats` alone is
# valid on a clean tests/work, and it still takes the fast path (no setup)
# when 11 ran first, as in the spec A2 order.
#
# D-a: the program is `diagonalize_tc_h`, not `tc_bi_ortho`: a906a1ec
# ("Make plugins/local program names match their file names", 2026-10-22)
# renamed exactly that one line of plugins/local/tc_bi_ortho/
# diagonalize_tc_h.irp.f and left the body byte-identical, so the old name
# never resolves in data/executables (which is basename-derived).
# D-b: run_O used to `qp set_file C_tc_scf` -- the O case then ran cisd and
# the eigensolver on carbon's EZFIO. T6c: get_e reads the diagonalize_tc_h
# JSON states/energy record, never the human stdout eigenvalue line.
source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc


# Self-sufficiency helper: recreate <case>_tc_scf only when it is missing,
# replaying 11.tc_scf.bats' protocol for that case verbatim (basis, `-m 3`
# where 11 passes it, SCF, then the tc_hamiltonian/hamiltonian block and
# tc_scf). The marker is the tc_scf scalar, which only a completed 11 writes.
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

function get_e() {
  local ezfio=$1
  python3 "$QP_ROOT/tests/tc/tools/json_extract.py" "$ezfio" \
    diagonalize_tc_h results/tc_bi_ortho/states/energy --index 0 \
    --copy "${ezfio}.cisd_tc_bi_ortho.json"
}

# D-f trap: fci_tc_bi's diagonalize_ci saves determinants/psi_det and
# bi_ortho/psi_{l,r}_coef_bi_ortho at *its* N_det, while diagonalize_tc_h
# (read_wf = .True.) reads that group back with the current N_det. A group
# left by an earlier run at another N_det aborts the EZFIO read with rc = 0
# and no energy line. Same cure as 13.fci_tc_bi_ortho.bats. It cannot fire in
# the A2 order (11 then 31, nothing has written the group yet); it fires when
# 13.fci_tc_bi_ortho.bats ran before this file, which is what makes this test
# independent of the order the files are run in.
function drop_stale_tc_wf() {
  local ezfio=$1
  if test -f "${ezfio}/bi_ortho/psi_l_coef_bi_ortho.gz"; then
    echo "# dropping a stale ${ezfio}/bi_ortho/psi_* group (D-f trap; current N_det = $(cat ${ezfio}/determinants/n_det 2>/dev/null))"
    rm "${ezfio}"/bi_ortho/psi*
  fi
}

function run_Ne() {
  ensure_tc_scf Ne
  qp set_file Ne_tc_scf
  qp run cisd
  drop_stale_tc_wf Ne_tc_scf
  qp run diagonalize_tc_h > Ne_tc_scf.cisd_tc_bi_ortho.out 2>&1
  rc=$?
  cat Ne_tc_scf.cisd_tc_bi_ortho.out
  test "$rc" -eq 0
  # Re-pinned at base c9af922d, clean-room provenance
  # tests/tc/refs/corrected-clean-c9af922d/ (N_det 2592; control TC-SCF
  # tcscf_energy -128.55213168248406, i.e. 2.3e-6 from 11's -128.552134, so
  # the CI step moved and the Hamiltonian did not). The 2024 reference was
  # -128.77020441279302, which is 2.1e-5 away: either value passes 2e-4.
  eref=-128.77018303790430
  energy=$(get_e Ne_tc_scf)
  eq $energy $eref 2e-4
}


@test "Ne" {
 run_Ne
}


function run_C() {
  ensure_tc_scf C -m 3
  qp set_file C_tc_scf
  qp run cisd
  drop_stale_tc_wf C_tc_scf
  qp run diagonalize_tc_h > C_tc_scf.cisd_tc_bi_ortho.out 2>&1
  rc=$?
  cat C_tc_scf.cisd_tc_bi_ortho.out
  test "$rc" -eq 0
  # Re-pinned at base c9af922d, clean-room provenance
  # tests/tc/refs/corrected-clean-c9af922d/ (N_det 917; control TC-SCF
  # tcscf_energy -37.691249504407885, 4.9e-6 from 11's -37.691254356408791,
  # so the CI step moved and the Hamiltonian did not). The 2024 reference
  # -37.757536149952514 is stale by -4.3e-2 and cannot pass.
  eref=-37.800619849722821
  energy=$(get_e C_tc_scf)
  eq $energy $eref 2e-4
}


@test "C" {
 run_C
}

function run_O() {
  ensure_tc_scf O -m 3
  qp set_file O_tc_scf
  qp run cisd
  drop_stale_tc_wf O_tc_scf
  qp run diagonalize_tc_h > O_tc_scf.cisd_tc_bi_ortho.out 2>&1
  rc=$?
  cat O_tc_scf.cisd_tc_bi_ortho.out
  test "$rc" -eq 0
  # Re-pinned at base c9af922d, clean-room provenance
  # tests/tc/refs/corrected-clean-c9af922d/ (N_det 1567; control TC-SCF
  # tcscf_energy -74.814682535959776, 4.7e-6 from 11's -74.814687229354590,
  # so the CI step moved and the Hamiltonian did not). The 2024 reference
  # -74.908518517716161 is stale by -5.9e-2 and cannot pass.
  eref=-74.967341066168117
  energy=$(get_e O_tc_scf)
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
