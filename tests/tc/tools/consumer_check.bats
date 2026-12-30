#!/usr/bin/env bats

# T6d bilinear wavefunction consumer checks. All EZFIO directories below are
# generated test copies; no input fixture is modified. The program under test
# only reads production providers and reports unsupported consumers.

source $QP_ROOT/tests/bats/common.bats.sh
source $QP_ROOT/quantum_package.rc

function have_prog() {
  grep -q "^$1 " "$QP_ROOT"/data/executables
}

function require_prog() {
  if ! have_prog "$1"; then
    echo "required program $1 is not built"
    return 1
  fi
}

# Build one tau=0, ten-determinant, one-state fixture (same protocol as the
# lifecycle tests). The marker only avoids repeating the expensive setup.
function ensure_cons_base() {
  local ezfio=cons_base.ezfio
  if test -f "$ezfio/.consumer_base"; then
    return 0
  fi
  rm -rf "$ezfio"
  qp create_ezfio -b cc-pVDZ "$QP_ROOT"/tests/input/h2o.xyz \
    -o "$ezfio" > cons_base_create.log 2>&1 || return 1
  qp set_file "$ezfio" || return 1
  qp run scf > cons_base_scf.log 2>&1 || return 1
  qp set tc_hamiltonian tc_integ_type numeric || return 1
  qp set tc_keywords tc_save_mem True || return 1
  qp set ao_two_e_ints io_ao_cholesky Write || return 1
  qp set tc_hamiltonian j1e_type None || return 1
  qp set tc_hamiltonian j2e_type Mu || return 1
  qp set tc_hamiltonian env_type Prod_Gauss || return 1
  qp set tc_hamiltonian env_coef "[1.0, 1.0, 1.0]" || return 1
  qp set tc_hamiltonian env_expo "[0.0, 0.0, 0.0]" || return 1
  qp set determinants read_wf False || return 1
  qp set determinants s2_eig False || return 1
  qp set determinants n_det_max 10 || return 1
  qp set perturbation do_pt2 False || return 1
  qp set davidson_keywords n_det_max_full 1000 || return 1
  qp set tc_keywords save_sorted_tc_wf False || return 1
  if ! OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > cons_base_fci.log 2>&1; then
    cat cons_base_fci.log
    return 1
  fi
  qp set ao_two_e_ints io_ao_cholesky Read || return 1
  qp set determinants read_wf True || return 1
  touch "$ezfio/.consumer_base"
}

function ensure_cons_n2() {
  local ezfio=cons_n2.ezfio
  if test -f "$ezfio/.consumer_n2"; then
    return 0
  fi
  ensure_cons_base || return 1
  rm -rf "$ezfio"
  cp -R cons_base.ezfio "$ezfio" || return 1
  rm -f "$ezfio"/determinants/psi_coef.gz \
    "$ezfio"/determinants/psi_coef_qp_edit.gz \
    "$ezfio"/determinants/state_average_weight.gz \
    "$ezfio"/bi_ortho/psi_l_coef_bi_ortho.gz \
    "$ezfio"/bi_ortho/psi_r_coef_bi_ortho.gz
  qp set_file "$ezfio" || return 1
  qp set determinants read_wf True || return 1
  qp set determinants n_states 2 || return 1
  qp set determinants n_det_max 10 || return 1
  qp set determinants s2_eig False || return 1
  qp set perturbation do_pt2 False || return 1
  qp set tc_keywords save_sorted_tc_wf False || return 1
  qp set davidson_keywords n_det_max_full 1000 || return 1
  if ! OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho > cons_n2_fci.log 2>&1; then
    cat cons_n2_fci.log
    return 1
  fi
  if grep -Eq 'EZFIO Error|NaN' cons_n2_fci.log; then
    cat cons_n2_fci.log
    return 1
  fi
  touch "$ezfio/.consumer_n2"
}

# Rewrite only bi_ortho/psi_l_coef_bi_ortho.gz: multiply each state column
# by an alternating 1.25/0.75 factor and rescale it so sum_i l(i,k) r(i,k)=1.
# determinants/psi_coef.gz and psi_r_coef_bi_ortho.gz stay byte-identical.
function make_synthetic_left() {
  local src="$1" dst="$2"
  rm -rf "$dst"
  cp -R "$src" "$dst" || return 1
  python3 - "$dst" <<'PY' || return 1
import gzip, pathlib, sys

root = pathlib.Path(sys.argv[1])
lp = root / 'bi_ortho/psi_l_coef_bi_ortho.gz'
rp = root / 'bi_ortho/psi_r_coef_bi_ortho.gz'
with gzip.open(lp, 'rt') as f:
    llines = f.readlines()
with gzip.open(rp, 'rt') as f:
    rlines = f.readlines()
dims = [int(x) for x in llines[1].split()]
ndet, nst = dims[0], dims[1]
lvals = [float(x) for x in llines[2:]]
rvals = [float(x) for x in rlines[2:]]
assert len(lvals) == ndet * nst and len(rvals) == ndet * nst
out = list(lvals)
for k in range(nst):
    base = k * ndet
    for i in range(ndet):
        factor = 1.25 if (i % 2 == 0) else 0.75
        out[base + i] = lvals[base + i] * factor
    ov = sum(out[base + i] * rvals[base + i] for i in range(ndet))
    assert abs(ov) > 1e-12
    for i in range(ndet):
        out[base + i] /= ov
assert max(abs(out[i] - rvals[i]) for i in range(len(out))) > 1e-4
with gzip.open(lp, 'wt') as f:
    f.write(llines[0])
    f.write(llines[1])
    for v in out:
        f.write('%24.15E\n' % v)
PY
}

# Keep only the first determinant and its first-state coefficient in all
# determinant/coefficient artefacts; remove the qp_edit copies.
function make_ndet1() {
  local src="$1" dst="$2"
  rm -rf "$dst"
  cp -R "$src" "$dst" || return 1
  python3 - "$dst" <<'PY' || return 1
import gzip, pathlib, sys

root = pathlib.Path(sys.argv[1])
(root / 'determinants/n_det').write_text('%20d\n' % 1)
for rel in ('determinants/n_det_qp_edit',
            'determinants/psi_det_qp_edit.gz',
            'determinants/psi_coef_qp_edit.gz'):
    p = root / rel
    if p.exists():
        p.unlink()

p = root / 'determinants/psi_det.gz'
with gzip.open(p, 'rt') as f:
    dl = f.readlines()
nint, nspin, ndet = [int(x) for x in dl[1].split()]
assert ndet > 1
vals = [int(x) for x in dl[2:]]
first = vals[:nint * nspin]
with gzip.open(p, 'wt') as f:
    f.write(dl[0])
    f.write('%20d %20d %20d \n' % (nint, nspin, 1))
    for v in first:
        f.write('%20d\n' % v)

for rel in ('determinants/psi_coef.gz',
            'bi_ortho/psi_l_coef_bi_ortho.gz',
            'bi_ortho/psi_r_coef_bi_ortho.gz'):
    p = root / rel
    with gzip.open(p, 'rt') as f:
        cl = f.readlines()
    dims = [int(x) for x in cl[1].split()]
    assert dims == [ndet, 1], (rel, dims)
    with gzip.open(p, 'wt') as f:
        f.write(cl[0])
        f.write('%20d %20d \n' % (1, 1))
        f.write(cl[2])
PY
}

@test "TC consumers: base Hermitian fixture" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog consumer_check_tc || return 1
  ensure_cons_base || return 1
  qp set_file cons_base.ezfio || return 1
  run qp run consumer_check_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 MO transition matrices match determinant loop'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 transition trace invariants'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C2 AO transition matrices match L*T*R^T'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C3 natorb eigen/overlap invariants'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C4 left QMC permutation matches psi_l_coef_bi_ortho'
  echo "$output" | grep -Fq 'UNSUPPORTED consumer_check_tc: generic one-body density uses psi_coef (right only), mismatch = '
}

@test "TC consumers: synthetic non-Hermitian N_states=1" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog consumer_check_tc || return 1
  ensure_cons_base || return 1
  make_synthetic_left cons_base.ezfio cons_synth.ezfio || return 1
  qp set_file cons_synth.ezfio || return 1
  run qp run consumer_check_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 MO transition matrices match determinant loop'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 transition trace invariants'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C2 AO transition matrices match L*T*R^T'
  echo "$output" | grep -Fq 'SKIP consumer_check_tc: C3 natorb on non-Hermitian fixture'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C4 left QMC permutation matches psi_l_coef_bi_ortho'
  echo "$output" | grep -Fq 'UNSUPPORTED consumer_check_tc: generic one-body density uses psi_coef (right only), mismatch = '
}

@test "TC consumers: N_det=1 left QMC shortcut" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog consumer_check_tc || return 1
  ensure_cons_base || return 1
  make_ndet1 cons_base.ezfio cons_ndet1.ezfio || return 1
  qp set_file cons_ndet1.ezfio || return 1
  run qp run consumer_check_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C4 N_det=1 shortcut value is exactly 1.0'
  echo "$output" | grep -Fq 'UNSUPPORTED consumer_check_tc: N_det=1 left QMC shortcut writes 1.0'
  echo "$output" | grep -Fq 'UNSUPPORTED consumer_check_tc: generic one-body density uses psi_coef (right only), mismatch = '
}

@test "TC consumers: synthetic non-Hermitian N_states=2" {
  require_prog fci_tc_bi_ortho || return 1
  require_prog consumer_check_tc || return 1
  ensure_cons_n2 || return 1
  make_synthetic_left cons_n2.ezfio cons_n2_synth.ezfio || return 1
  qp set_file cons_n2_synth.ezfio || return 1
  run qp run consumer_check_tc
  echo "$output"
  [ "$status" -eq 2 ]
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 MO transition matrices match determinant loop'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 off-diagonal state transitions checked'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C1 transition trace invariants'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C2 AO transition matrices match L*T*R^T'
  echo "$output" | grep -Fq 'SKIP consumer_check_tc: C3 natorb on non-Hermitian fixture'
  echo "$output" | grep -Fq 'PASS consumer_check_tc: C4 left QMC permutation matches psi_l_coef_bi_ortho'
  echo "$output" | grep -Fq 'UNSUPPORTED consumer_check_tc: generic one-body density uses psi_coef (right only), mismatch = '
}
