#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname "$0")/../.." && pwd)
scratch_parent=$root/tests/json
TMPDIR=$scratch_parent
export TMPDIR
scratch=$(mktemp -d "$scratch_parent/.qp-json-tests.XXXXXX")
trap 'rm -rf "$scratch"' EXIT HUP INT TERM

cc=${CC:-gcc}
fc=${FC:-gfortran}
yyjson=$root/external/yyjson
run_failures=0
if [ "$(uname -s)" = "Linux" ]; then
  run_failures=1
else
  echo "Skipping GNU --wrap fault-injection tests on $(uname -s)" >&2
fi

$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  -c "$root/src/json/qp_json_shim.c" -o "$scratch/qp_json_shim.o"
$cc -std=c99 -Wall -Wextra -Werror -DQP_JSON_TEST_HOOKS -I"$yyjson" \
  -c "$root/src/json/qp_json_shim.c" -o "$scratch/qp_json_shim_hooks.o"
$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  -c "$yyjson/yyjson.c" -o "$scratch/yyjson.o"
$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  "$root/tests/json/test_qp_json.c" "$scratch/qp_json_shim.o" \
  "$scratch/yyjson.o" -pthread -o "$scratch/test_qp_json_c"
if [ "$run_failures" -eq 1 ]; then
  $cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
    "$root/tests/json/test_qp_json_failures.c" \
    "$scratch/qp_json_shim_hooks.o" "$scratch/yyjson.o" -pthread \
    -Wl,--wrap=malloc -Wl,--wrap=realloc \
    -o "$scratch/test_qp_json_failures"
fi
$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  "$root/tests/json/test_qp_json_concurrency.c" \
  "$scratch/qp_json_shim_hooks.o" "$scratch/yyjson.o" -pthread \
  -o "$scratch/test_qp_json_concurrency"
$cc -std=c99 -Wall -Wextra -Werror -I"$yyjson" \
  "$root/tests/json/test_qp_json_exit.c" \
  "$scratch/qp_json_shim_hooks.o" "$scratch/yyjson.o" -pthread \
  -o "$scratch/test_qp_json_exit"

$fc -std=f2008 -Wall -Wextra -Werror -J"$scratch" \
  -c "$root/src/json/qp_json.f90" -o "$scratch/qp_json.o"
$fc -std=f2008 -Wall -Wextra -Werror -I"$scratch" \
  "$root/tests/json/test_qp_json.f90" "$scratch/qp_json.o" \
  "$scratch/qp_json_shim.o" "$scratch/yyjson.o" -pthread \
  -o "$scratch/test_qp_json_f90"

"$scratch/test_qp_json_c" "$scratch/c.json"
"$scratch/test_qp_json_f90" "$scratch/f.json"
if [ "$run_failures" -eq 1 ]; then
  "$scratch/test_qp_json_failures" "$scratch/failures.json"
fi
"$scratch/test_qp_json_concurrency" "$scratch/concurrency.json"
"$scratch/test_qp_json_exit" "$scratch/exit.json"

python3 - "$scratch/f.json" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as stream:
    document = json.load(stream)

block = document["results"]["fortran"]
assert block["legacy"] == 9
assert block["strided"] == [11, 21, 31]
assert block["value"] == 7
assert block["nested"] == 8
assert block["commit"] == {
    "seq": 1,
    "iteration": 1,
    "history_length": 3,
    "complete": True,
}
assert block["inner"]["commit"] == {
    "seq": 1,
    "iteration": 2,
    "complete": True,
}
assert block["int64"]["commit"] == {
    "seq": 2,
    "iteration": 9223372036854775807,
    "history_length": 5000000000,
    "complete": False,
}
assert block["int64_min"]["commit"] == {
    "seq": 3,
    "complete": True,
}
assert document["run"]["status"] == "completed"
assert document["run"]["stop_reason"] == "done"
assert document["run"]["commit_seq"] == 3
assert document["schema"] == "qp3/1"
print("Fortran JSON wrapper tests passed")
PY
