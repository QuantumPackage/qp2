#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

function make_diis_case() {
  local dir=$1
  rm -rf "$dir"
  qp create_ezfio -b cc-pvdz "$QP_ROOT/tests/input/h2_1.xyz" -o "$dir"
  qp set_file "$dir"
  qp set scf_utils n_it_scf_max 50
}

function check_runtime_rejection() {
  local value=$1
  local dir=$2
  make_diis_case "$dir"
  printf '%s\n' "$value" > "$dir/scf_utils/max_dim_diis"
  run qp run scf
  [ "$status" -ne 0 ]
  [[ "$output" == *"scf_utils/max_dim_diis"* ]]
  ! grep -Eq 'Fortran runtime error|division by zero|below lower bound' \
    <<< "$output"
}

function check_editor_rejection() {
  local value=$1
  make_diis_case diis_invalid.ezfio
  printf '%s\n' "$value" > diis_invalid.ezfio/scf_utils/max_dim_diis
  run qp edit --check
  [ "$status" -ne 0 ]
  [[ "$output" == *"scf_utils/max_dim_diis"* ]]
  [[ "$output" == *"Strictly_positive_int"* ]]
  [ "$(qp get scf_utils max_dim_diis)" -eq "$value" ]
}

@test "max_dim_diis editor rejects nonpositive values" {
  test_exe scf || skip
  check_editor_rejection 0
  check_editor_rejection -1
}

@test "max_dim_diis runtime rejects zero" {
  test_exe scf || skip
  check_runtime_rejection 0 diis_zero.ezfio
}

@test "max_dim_diis runtime rejects negative values" {
  test_exe scf || skip
  check_runtime_rejection -1 diis_negative.ezfio
}

function check_valid_ring() {
  local cap=$1
  local dir=$2
  make_diis_case "$dir"
  qp set scf_utils max_dim_diis "$cap"
  run qp run scf
  [ "$status" -eq 0 ]
  printf '%s\n' "$output" > "$dir.scf.log"
  energy="$(ezfio get hartree_fock energy)"
  # This is the default-ring reference; matching it also checks that wrapped
  # slots pair each DIIS coefficient with the correct Fock matrix.
  eq "$energy" -1.005924963288527 1.e-5
  python3 - "$dir" "$cap" <<'PY'
import json
import sys
from pathlib import Path

directory = Path(sys.argv[1])
cap = int(sys.argv[2])
files = sorted((directory / "json").glob("*.json"))
assert files
doc = json.loads(files[-1].read_text())
scf = doc["results"]["scf"]
assert scf["converged"]
history = scf["history"]["dim_diis"]
assert len(history) > cap
assert all(1 <= value <= cap for value in history)
PY
}

@test "DIIS ring size one wraps correctly" {
  test_exe scf || skip
  check_valid_ring 1 diis_one.ezfio
}

@test "DIIS ring size two wraps correctly" {
  test_exe scf || skip
  check_valid_ring 2 diis_two.ezfio
}
