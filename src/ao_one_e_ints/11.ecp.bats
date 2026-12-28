#!/usr/bin/env bats

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

# Keep the default suite focused on the production assembly and its golden
# path.  The full test_ecp_kernel parameter sweep remains a manual diagnostic.
function setup_ecp_case() {
  local input=$1
  local basis=$2
  local label=$3
  shift 3
  test_exe test_ecp || skip
  cp "$QP_ROOT/tests/input/$input" .
  rm -rf "$label.ezfio"
  qp create_ezfio -b "$basis" "$@" "$input" -o "$label.ezfio"
  qp set_file "$label.ezfio"
}

function teardown() {
  rm -rf ylm.ezfio cu_ecp.ezfio
  rm -f cu_ecp.out
}

@test "ECP YLM l=0 boundary and harmonics" {
  test_exe test_ecp_ylm || skip
  cp "$QP_ROOT/tests/input/ecp_h2o.xyz" .
  rm -rf ylm.ezfio
  qp create_ezfio -b cc-pvdz ecp_h2o.xyz -o ylm.ezfio
  qp set_file ylm.ezfio
  run qp run test_ecp_ylm
  [ "$status" -eq 0 ]
  grep -q 'ECP YLM boundary: PASS' <<< "$output"
}

@test "ECP l=1 assembly matches the Cu golden" {
  setup_ecp_case ecp_cu.xyz cc-pvdz_ecp_ccecp cu_ecp -p ccecp -m 2
  run qp run test_ecp
  [ "$status" -eq 0 ]
  printf '%s\n' "$output" > cu_ecp.out
  ! grep -q '^FAIL' cu_ecp.out
  [ -s "$QP_ROOT/tests/input/ecp_cu.golden" ]
  awk '
    function key(   i,s) {
      s=$1
      for (i=2; i<NF; i++) s=s " " $i
      return s
    }
    NR == FNR {
      if ($1 ~ /^ECP/) { ref[key()]=$NF; nref++ }
      next
    }
    $1 ~ /^ECP/ {
      k=key()
      if (!(k in ref)) { bad++; next }
      d=ref[k]-$NF
      if (d < 0) d=-d
      a=($NF < 0 ? -$NF : $NF)
      if (d > 1.e-8 && d > 1.e-8*a) bad++
      n++
    }
    END {
      if (n == 0 || n != nref) bad++
      if (bad) printf "%d ECP golden mismatches\n", bad > "/dev/stderr"
      exit (bad > 0)
    }
  ' "$QP_ROOT/tests/input/ecp_cu.golden" cu_ecp.out
}
