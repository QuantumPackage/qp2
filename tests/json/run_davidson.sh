#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname "$0")/../.." && pwd)
scratch_parent=$root/tests/json
TMPDIR=$scratch_parent
export TMPDIR
scratch=$(mktemp -d "$scratch_parent/.davidson-json-tests.XXXXXX")
trap 'rm -rf "$scratch"' EXIT HUP INT TERM

cc=${CC:-gcc}
fc=${FC:-gfortran}
yyjson=$root/external/yyjson
objects=$root/src/dav_general_mat/IRPF90_temp

$cc -std=c99 -Wall -Wextra -Werror -DQP_JSON_TEST_HOOKS -I"$yyjson" \
  -c "$root/src/json/qp_json_shim.c" -o "$scratch/qp_json_shim_hooks.o"
$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  -c "$yyjson/yyjson.c" -o "$scratch/yyjson.o"

$fc -std=f2008 -Wall -Wextra -Werror -ffree-line-length-none \
  -I"$objects" "$root/tests/json/test_davidson_json.f90" \
  "$objects/davidson/davidson_json_end.irp.o" \
  "$objects/davidson/davidson_json.o" \
  "$objects/json/qp_json.o" \
  "$objects/utils/c_functions.o" \
  "$objects/utils/c_funcs.o" \
  "$scratch/qp_json_shim_hooks.o" "$scratch/yyjson.o" \
  -L"$root/lib" -L"$root/lib64" -lopenblas -lpthread \
  -o "$scratch/test_davidson_json"

QP_JSON_MIN_INTERVAL=0 "$scratch/test_davidson_json" "$scratch/davidson.json"
python3 - "$scratch/davidson.json" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as stream:
    document = json.load(stream)

calls = document["results"]["davidson"]["calls"]
assert set(calls) == {"0001"}, calls.keys()
call = calls["0001"]
assert call["shape"] == [2, 2]
assert call["iteration"] == [0, 0, 3, 3]
assert call["energy"] == [1.0, 2.0, 3.0, 4.0]
assert call["residual"] == [0.1, 0.2, 0.3, 0.4]
assert call["s2"] == [0.01, 0.02, 0.03, 0.04]
assert call["commit"]["iteration"] == 1
assert call["commit"]["history_length"] == 2
assert call["commit"]["complete"] is True
assert document["results"]["test"]["sentinel"] == 42
assert document["run"]["status"] == "completed"
print("Davidson rollback regression passed")
PY
