#!/usr/bin/env python3
"""Compare the native dense SR boundary with the Python reference."""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = Path(os.environ.get(
    'QP3_SR_REFERENCE',
    str(Path.home() / 'OpenCode/QP3/steps/005-sr-from-paper')))
sys.path.insert(0, str(REFERENCE))
sys.path.insert(0, str(REFERENCE.parent / '002-ccsd-open-shell' / 'psa'))
from srtab import Space, TableII  # noqa: E402
from srccsd import Blocks, _gauge_arrays, diag_m  # noqa: E402


def make_case(n=2, m=3):
    space = Space(t=n + 1, closed=range(1, n + 1),
                  virt=range(n + 2, n + 2 + m))
    orb = SimpleNamespace(
        nO=2 * n + 1, nV=2 * m + 1, space=space,
        ot=n, oA=list(range(n)), oB=list(range(n + 1, 2 * n + 1)),
        vA=list(range(m)), vB=list(range(m + 1, 2 * m + 1)), vt=m)
    tp = space.zeros()
    for name, shape in space.shapes().items():
        grid = np.indices(shape, dtype=float) + 1.0
        if name == 's':
            tp[name] = 0.01 * grid[0] - 0.02
        elif name == 'u':
            tp[name] = -0.03 * grid[0] + 0.01
        elif name == 'd1':
            tp[name] = 0.1 * grid[0] + 0.01 * grid[1]
        elif name == 'd2':
            tp[name] = -0.07 * grid[0] + 0.02 * grid[1]
        elif name == 'e1':
            tp[name] = (0.03 * grid[0] + 0.02 * grid[1]
                        - 0.01 * grid[2])
        elif name == 'e2':
            tp[name] = (-0.02 * grid[0] + 0.01 * grid[1]
                        + 0.03 * grid[2])
        elif name == 'f1':
            tp[name] = (0.04 * grid[0] - 0.02 * grid[1]
                        + 0.01 * grid[2])
        elif name == 'f2':
            tp[name] = (-0.01 * grid[0] + 0.03 * grid[1]
                        - 0.02 * grid[2])
        elif name == 'g1':
            tp[name] = (0.01 * grid[0] + 0.02 * grid[1]
                        - 0.03 * grid[2] + 0.04 * grid[3])
        elif name == 'g2':
            tp[name] = (-0.02 * grid[0] + 0.01 * grid[1]
                        + 0.02 * grid[2] - 0.01 * grid[3])
    for name, mask in space.masks().items():
        values = np.zeros(space.shapes()[name])
        values[mask] = tp[name][mask]
        tp[name] = values
    f_o = -0.5 + 0.07 * np.arange(1, 2 * n + 2)
    f_v = 0.2 + 0.03 * np.arange(1, 2 * m + 2)
    return space, orb, tp, f_o, f_v


def parse_value(token):
    return float(token.replace('D', 'E').replace('d', 'e'))


def read_output(path, specs):
    tokens = path.read_text().split()
    position = 0
    result = {}
    for name, shape in specs:
        if position >= len(tokens) or tokens[position] != name:
            raise AssertionError('missing label ' + name)
        position += 1
        count = math.prod(shape)
        values = []
        while len(values) < count:
            if position >= len(tokens):
                raise AssertionError('truncated ' + name)
            token = tokens[position]
            position += 1
            if '*' in token:
                repeat, value = token.split('*', 1)
                values.extend([parse_value(value)] * int(repeat))
            else:
                values.append(parse_value(token))
        if len(values) != count:
            raise AssertionError('too many values in ' + name)
        result[name] = np.asarray(values).reshape(shape, order='F')
    if position != len(tokens):
        raise AssertionError('unexpected trailing output')
    return result


def check_case(executable, scratch, n, m, saved_vec=None):
    output = scratch / ('dense_%d_%d.output' % (n, m))
    args = [str(executable), str(output), str(n), str(m)]
    if saved_vec is not None:
        vector_file = scratch / ('vector_%d_%d.txt' % (n, m))
        np.savetxt(vector_file, saved_vec, fmt='%.17e')
        args.append(str(vector_file))
    subprocess.run(args, cwd=ROOT, check=True)
    space, orb, tp, f_o, f_v = make_case(n, m)
    if saved_vec is not None:
        tp = space.unpack(saved_vec)
    tab = TableII(space)
    built = tab.build(tp)
    blocks = Blocks(orb)
    blocks.gB2, blocks.gC2, blocks.gD3 = _gauge_arrays(space.n, space.m)
    ref_t1, ref_t2 = blocks.fill(built)
    ref_extracted = blocks.extract(ref_t1, ref_t2)
    ref_d = diag_m(orb, SimpleNamespace(f_o=f_o, f_v=f_v))
    specs = [('vec', (space.count_independent(),)),
             ('vec2', (space.count_independent(),)),
             ('t1', ref_t1.shape), ('t2', ref_t2.shape)]
    specs += [('x_' + name, ref_extracted[name].shape)
              for name in ('t1_t', 't1_tb', 'tA3', 'tA1', 'tA2',
                           'tB1', 'tB2', 'tB3', 'tC1', 'tC2', 'tC3',
                           'tD1', 'tD2', 'tD3')]
    specs += [('dvec', (space.count_independent(),))]
    got = read_output(output, specs)
    expected = {'vec': space.pack(tp), 'vec2': space.pack(tp),
                't1': ref_t1, 't2': ref_t2,
                'dvec': space.pack(ref_d)}
    expected.update({'x_' + name: ref_extracted[name]
                     for name in ref_extracted})
    worst = 0.0
    print('case n=%d m=%d' % (n, m))
    for name, shape in specs:
        error = float(np.max(np.abs(got[name] - expected[name])))
        worst = max(worst, error)
        print('  %-8s %.3e' % (name, error))
        if not np.isfinite(error) or error > 1.0e-12:
            raise AssertionError('%s exceeds 1e-12: %.3e' % (name, error))
    print('  PASS: dense fill/extract, packed vectors, and denominators; '
          'worst %.3e' % worst)


def main():
    module = ROOT / 'src/ccsd/ccsd_sr_map.f90'
    program = ROOT / 'tests/ccsd_sr_map/test_ccsd_sr_dense.f90'
    compiler = os.environ.get('FC', 'gfortran')
    scratch_base = Path.home() / 'OpenCode/tmp'
    scratch_base.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='ccsd_sr_dense_',
                                     dir=scratch_base) as temporary:
        scratch = Path(temporary)
        executable = scratch / 'test_ccsd_sr_dense'
        command = [compiler, '-std=f2008', '-Wall', '-Wextra',
                   '-fcheck=all', '-ffree-line-length-none',
                   '-J', str(scratch), '-I', str(scratch),
                   str(module), str(program), '-o', str(executable)]
        print('compile:', ' '.join(command))
        subprocess.run(command, cwd=ROOT, check=True)
        for n, m in ((2, 3), (1, 1)):
            check_case(executable, scratch, n, m)
        saved = Path.home() / 'OpenCode/tmp/sr-spacefix-cn.npz'
        if saved.exists():
            with np.load(saved) as state:
                check_case(executable, scratch, 6, 53,
                           saved_vec=state['tvec'])
    print('PASS: all dense SR boundary comparisons <= 1e-12')
    return 0


if __name__ == '__main__':
    sys.exit(main())
