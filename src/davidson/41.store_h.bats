#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

function setup_store_case() {
  test_exe diagonalize_h || skip
  rm -rf store_h_case.ezfio store_h_walk.ezfio store_h_second.ezfio store_h_dir store_h_missing_dir
  rm -f store_h_case.fmtR store_h_case.fmtR.part* store_h_case.log store_h_case_second.log store_h_walk.log store_h_second.log
  reset_store_case
}

function reset_store_case() {
  # diagonalize_h saves a reordered determinant set.  Start the second
  # call from the same fixture so the test reaches cache validation rather
  # than failing on that unrelated fingerprint change.
  rm -rf store_h_case.ezfio
  cp -a h2_1.ezfio store_h_case.ezfio
  qp set_file store_h_case.ezfio
  qp set perturbation do_pt2 False
  qp set determinants n_states 1
  qp set davidson_keywords n_det_max_full 1
  qp set davidson_keywords threshold_davidson 1.e-19
  qp set davidson_keywords store_h True
  qp set davidson_keywords store_h_file "$PWD/store_h_case.fmtR"
  qp set davidson_keywords store_h_io 0
}

function teardown() {
  rm -rf store_h_case.ezfio store_h_walk.ezfio store_h_second.ezfio store_h_dir store_h_missing_dir
  rm -f store_h_case.fmtR store_h_case.fmtR.part* store_h_case.log store_h_case_second.log store_h_walk.log store_h_second.log
}

@test "stored H replay and JSON input records" {
  setup_store_case
  cp -a store_h_case.ezfio store_h_walk.ezfio
  qp set_file store_h_walk.ezfio
  qp set davidson_keywords store_h False
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_walk.log
  [ "$status" -eq 0 ]
  qp set_file store_h_case.ezfio
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  grep -q 'store_h: wrote' store_h_case.log
  grep -q 'store_h: apply rows' store_h_case.log
  [ -f store_h_case.fmtR ]
  python3 - <<'PY'
import json
from pathlib import Path
files = sorted(Path('store_h_case.ezfio/json').glob('*.json'))
doc = json.loads(files[-1].read_text())
keywords = doc['input']['davidson_keywords']
assert keywords['store_h_io'] == 0
assert keywords['store_h_file'].endswith('store_h_case.fmtR')
assert doc['run']['status'] == 'completed'
assert doc['run'].get('stop_reason', '') == ''
PY
  python3 - <<'PY'
import json
from pathlib import Path

def final_energy(directory):
    docs = [json.loads(path.read_text()) for path in sorted(Path(directory, 'json').glob('*.json'))]
    doc = next(doc for doc in reversed(docs) if 'davidson' in doc.get('results', {}))
    calls = doc['results']['davidson']['calls']
    return calls[sorted(calls)[-1]]['energy'][-1]

walk = final_energy('store_h_walk.ezfio')
stored = final_energy('store_h_case.ezfio')
assert abs(walk - stored) <= 1.e-10, (walk, stored)
PY
}

@test "disabled storage preserves cache sentinels" {
  setup_store_case
  mkdir -p store_h_case.ezfio/work
  printf 'sentinel\n' > store_h_case.fmtR
  printf 'sentinel\n' > store_h_case.fmtR.part
  printf 'sentinel\n' > store_h_case.ezfio/work/store_h.fmtR
  printf 'sentinel\n' > store_h_case.ezfio/work/store_h.part
  qp set davidson_keywords store_h False
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  grep -q sentinel store_h_case.fmtR
  grep -q sentinel store_h_case.fmtR.part
  grep -q sentinel store_h_case.ezfio/work/store_h.fmtR
  grep -q sentinel store_h_case.ezfio/work/store_h.part
}

@test "writer open failure falls back to the walk" {
  setup_store_case
  qp set davidson_keywords store_h_file "$PWD/store_h_missing_dir/store.fmtR"
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  grep -q 'cannot open for write' store_h_case.log
  ! grep -q 'STOP 1' store_h_case.log
}

@test "initial open failure preserves the existing path" {
  setup_store_case
  if [ "$(id -u)" -eq 0 ]; then skip; fi
  printf 'sentinel\n' > store_h_case.fmtR
  chmod 000 store_h_case.fmtR
  qp set davidson_keywords store_h_file "$PWD/store_h_case.fmtR"
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  chmod 644 store_h_case.fmtR
  grep -q sentinel store_h_case.fmtR
  grep -q 'cannot open store file' store_h_case.log
  ! grep -q 'store_h: wrote' store_h_case.log
}

@test "inconsistent block count is rejected before replay" {
  setup_store_case
  run qp run diagonalize_h
  [ "$status" -eq 0 ]
  [ -f store_h_case.fmtR ]
  python3 - <<'PY'
import struct
with open('store_h_case.fmtR', 'r+b') as stream:
    stream.seek(7 * 8)  # header slot 8: number of blocks
    stream.write(struct.pack('<q', 2))
PY
  reset_store_case
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case_second.log
  [ "$status" -eq 0 ]
  grep -q 'invalid store header' store_h_case_second.log
  grep -q 'store_h: wrote' store_h_case_second.log
}

@test "overflowing block count is ignored on initial load" {
  setup_store_case
  run qp run diagonalize_h
  [ "$status" -eq 0 ]
  [ -f store_h_case.fmtR ]
  python3 - <<'PY'
import struct
with open('store_h_case.fmtR', 'r+b') as stream:
    stream.seek(7 * 8)  # header slot 8: number of blocks
    stream.write(struct.pack('<q', 1 << 62))
PY
  reset_store_case
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case_second.log
  [ "$status" -eq 0 ]
  grep -q 'block count overflow' store_h_case_second.log
  grep -q 'store_h: wrote' store_h_case_second.log
}

@test "explicit cache is rebuilt rather than reused across calls" {
  setup_store_case
  run qp run diagonalize_h
  [ "$status" -eq 0 ]
  reset_store_case
  qp set mo_two_e_ints threshold_mo 1.0
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case_second.log
  [ "$status" -eq 0 ]
  grep -q 'store_h: wrote' store_h_case_second.log
}

@test "direct IO tier replays or falls back cleanly" {
  setup_store_case
  qp set davidson_keywords store_h_io 2
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  if ! grep -q 'apply io=direct' store_h_case.log; then
    grep -Eq 'O_DIRECT open failed|read failed|generation changed' store_h_case.log
  fi
}

@test "mmap tier replays or falls back cleanly" {
  setup_store_case
  qp set davidson_keywords store_h_io 1
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  if ! grep -q 'apply io=mmap' store_h_case.log; then
    grep -Eq 'mmap failed|read failed|generation changed' store_h_case.log
  fi
}

@test "open-shell Cholesky beta doubles match the walk" {
  fixture=oh.ezfio
  [[ -d oh_multi.ezfio ]] && fixture=oh_multi.ezfio
  [[ -d $fixture ]] || skip
  qp set_file "$fixture"
  [[ "$(ezfio get determinants n_det)" -gt 1 ]] || skip
  rm -rf store_h_case.ezfio store_h_walk.ezfio
  rm -f store_h_case.fmtR store_h_case.fmtR.part* store_h_case.log store_h_walk.log
  cp -a "$fixture" store_h_case.ezfio
  cp -a "$fixture" store_h_walk.ezfio
  for dir in store_h_case.ezfio store_h_walk.ezfio; do
    qp set_file "$dir"
    qp set perturbation do_pt2 False
    qp set determinants n_states 1
    qp set determinants s2_eig True
    qp set davidson_keywords n_det_max_full 1
    qp set davidson_keywords threshold_davidson 1.e-10
    qp set mo_two_e_ints do_mo_cholesky True
  done
  qp set_file store_h_walk.ezfio
  qp set davidson_keywords store_h False
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_walk.log
  [ "$status" -eq 0 ]
  qp set_file store_h_case.ezfio
  qp set davidson_keywords store_h True
  qp set davidson_keywords store_h_file "$PWD/store_h_case.fmtR"
  qp set davidson_keywords store_h_io 0
  run qp run diagonalize_h
  printf '%s\n' "$output" > store_h_case.log
  [ "$status" -eq 0 ]
  python3 - <<'PY'
import json
from pathlib import Path

def final_values(directory):
    docs = [json.loads(path.read_text()) for path in sorted(Path(directory, 'json').glob('*.json'))]
    doc = next(doc for doc in reversed(docs) if 'davidson' in doc.get('results', {}))
    calls = doc['results']['davidson']['calls']
    call = calls[sorted(calls)[-1]]
    return call['energy'][-1], (call.get('s2') or [None])[-1]

walk_e, walk_s2 = final_values('store_h_walk.ezfio')
stored_e, stored_s2 = final_values('store_h_case.ezfio')
assert abs(walk_e - stored_e) <= 1.e-10, (walk_e, stored_e)
if walk_s2 is not None and stored_s2 is not None:
    assert abs(walk_s2 - stored_s2) <= 1.e-10, (walk_s2, stored_s2)
PY
}

@test "shared explicit path isolates concurrent writer generations" {
  setup_store_case
  cp -a store_h_case.ezfio store_h_second.ezfio
  (
    qp set_file store_h_case.ezfio
    OMP_NUM_THREADS=1 QP_NTHREADS_DAVIDSON=1 qp run diagonalize_h
  ) > store_h_case.log 2>&1 &
  pid1=$!
  (
    qp set_file store_h_second.ezfio
    OMP_NUM_THREADS=1 QP_NTHREADS_DAVIDSON=1 qp run diagonalize_h
  ) > store_h_second.log 2>&1 &
  pid2=$!
  wait "$pid1"
  status1=$?
  wait "$pid2"
  status2=$?
  [ "$status1" -eq 0 ]
  [ "$status2" -eq 0 ]
  [ -f store_h_case.log ]
  [ -f store_h_second.log ]
  ! grep -Eq 'row out of order|STOP 1|Fortran runtime error' store_h_case.log store_h_second.log
  python3 - <<'PY'
import json
from pathlib import Path

def final_energy(directory):
    docs = [json.loads(path.read_text()) for path in sorted(Path(directory, 'json').glob('*.json'))]
    doc = next(doc for doc in reversed(docs) if 'davidson' in doc.get('results', {}))
    calls = doc['results']['davidson']['calls']
    return calls[sorted(calls)[-1]]['energy'][-1]

first = final_energy('store_h_case.ezfio')
second = final_energy('store_h_second.ezfio')
assert abs(first - second) <= 1.e-10, (first, second)
PY
}
