#!/usr/bin/env python3
"""Compile and check the native Table II map against srtab.py.

No QP configuration is needed.  The reference directory defaults to
~/OpenCode/QP3/steps/005-sr-from-paper and can be overridden with
QP3_SR_REFERENCE.  Set FC to choose the Fortran compiler.
"""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
REFERENCE = Path(os.environ.get(
    'QP3_SR_REFERENCE',
    str(Path.home() / 'OpenCode/QP3/steps/005-sr-from-paper')))
sys.path.insert(0, str(REFERENCE))
LINEAR_REFERENCE = Path(os.environ.get(
    'QP3_SR_LINEAR_REFERENCE',
    str(Path.home() / 'OpenCode/tmp/sr-subspace')))
sys.path.insert(0, str(LINEAR_REFERENCE))
from srtab import Projector, Space, TableII  # noqa: E402
from srtab_check import spin_equations  # noqa: E402
from srenf import LinearTable  # noqa: E402


INDEPENDENT = ('s', 'u', 'd1', 'd2', 'e1', 'e2', 'f1', 'f2', 'g1', 'g2')
SPIN = ('t1_t', 't1_tb', 'tA3', 'tA1', 'tA2', 'tB1', 'tB2', 'tB3',
        'tC1', 'tC2', 'tC3', 'tD1', 'tD2', 'tD3')
TOLERANCE = 1.0e-12


def make_space(n, m):
    return Space(t=0, closed=range(1, n + 1),
                 virt=range(n + 1, n + 1 + m))


def make_input(space, seed, zero=False):
    rng = np.random.RandomState(seed)
    tp = space.zeros()
    if zero:
        return tp
    for name in INDEPENDENT:
        mask = space.masks()[name]
        values = np.zeros(space.shapes()[name])
        values[mask] = rng.uniform(-1.0, 1.0, int(mask.sum()))
        tp[name] = values
    return tp


def write_input(path, n, m, tp):
    with path.open('w') as stream:
        stream.write('%d %d\n' % (n, m))
        for name in INDEPENDENT:
            stream.write(name + '\n')
            values = np.asarray(tp[name]).flatten(order='F')
            stream.write(' '.join(format(float(x), '.17e') for x in values))
            stream.write('\n')


def parse_value(token):
    return float(token.replace('D', 'E').replace('d', 'e'))


def read_output(path, spin_shapes, independent_shapes):
    """Read the Fortran list-directed output, including n*value repeats."""
    tokens = path.read_text().split()
    position = 0
    if len(tokens) < 2:
        raise ValueError('empty Fortran output')
    n, m = int(tokens[0]), int(tokens[1])
    position = 2
    result = {}
    for name, shape in list(spin_shapes) + list(independent_shapes):
        if position >= len(tokens) or tokens[position] != name:
            raise ValueError('missing or misordered array ' + name)
        position += 1
        count = math.prod(shape)
        values = []
        while len(values) < count:
            if position >= len(tokens):
                raise ValueError('truncated array ' + name)
            token = tokens[position]
            position += 1
            if '*' in token:
                repeat, value = token.split('*', 1)
                values.extend([parse_value(value)] * int(repeat))
            else:
                values.append(parse_value(token))
        if len(values) != count:
            raise ValueError('too many values in array ' + name)
        result[name] = np.asarray(values).reshape(shape, order='F')
    if position != len(tokens):
        raise ValueError('unexpected trailing Fortran output')
    return n, m, result


def max_error(actual, expected):
    if actual.shape != expected.shape:
        raise ValueError('shape mismatch: %s versus %s'
                         % (actual.shape, expected.shape))
    if actual.size == 0:
        return 0.0
    if not (np.all(np.isfinite(actual)) and
            np.all(np.isfinite(expected))):
        return float('inf')
    return float(np.max(np.abs(actual - expected)))


def compare_case(label, n, m, seed, zero, executable, scratch, linear=False):
    space = make_space(n, m)
    tp = make_input(space, seed, zero=zero)
    if linear:
        reference_spin = LinearTable(space).build_linear(tp)
    else:
        reference_spin = TableII(space).build(tp)
    reference_projected = Projector(space).project(reference_spin)
    input_file = scratch / (label + '.input')
    output_file = scratch / (label + '.output')
    write_input(input_file, n, m, tp)
    command = [str(executable), str(input_file), str(output_file)]
    if linear:
        command.append('linear')
    subprocess.run(command, cwd=ROOT, check=True)
    spin_shapes = [(name, reference_spin[name].shape) for name in SPIN]
    independent_shapes = [(name, reference_projected[name].shape)
                          for name in INDEPENDENT]
    got_n, got_m, got = read_output(output_file, spin_shapes,
                                    independent_shapes)
    if (got_n, got_m) != (n, m):
        raise AssertionError('dimension mismatch in ' + label)

    errors = []
    print('case %s (%s): n=%d m=%d seed=%d' %
          (label, 'linear' if linear else 'sr', n, m, seed))
    for name in SPIN:
        error = max_error(got[name], reference_spin[name])
        errors.append(error)
        print('  build    %-5s %.3e' % (name, error))
    for name in INDEPENDENT:
        error = max_error(got[name], reference_projected[name])
        errors.append(error)
        print('  project  %-5s %.3e' % (name, error))
    spin_blocks = {name: got[name] for name in SPIN}
    # Linear PSA does not satisfy the nonlinear SR spin identities.
    equations = {} if linear else spin_equations(
        space, spin_blocks, got['t1_t'], got['t1_tb'], got['tA3'])
    for equation, values in equations.items():
        error = max_error(values, np.zeros_like(values))
        errors.append(error)
        print('  spin    %-3s %.3e' % (equation, error))
    parity = (
        ('tB3 transpose', got['tB3'], got['tB2'].transpose(0, 2, 1)),
        ('tC3 transpose', got['tC3'], got['tC2'].transpose(1, 0, 2)),
        ('tB1(a,b)', got['tB1'], -got['tB1'].transpose(0, 2, 1)),
        ('tC1(i,j)', got['tC1'], -got['tC1'].transpose(1, 0, 2)),
        ('tD1(i,j)', got['tD1'], -got['tD1'].transpose(1, 0, 2, 3)),
        ('tD1(a,b)', got['tD1'], -got['tD1'].transpose(0, 1, 3, 2)),
        ('tD2(a,b)', got['tD2'], -got['tD2'].transpose(0, 1, 3, 2)),
        ('g2(i,j)', got['g2'], got['g2'].transpose(1, 0, 2, 3)),
        ('g2(a,b)', got['g2'], got['g2'].transpose(0, 1, 3, 2)),
    )
    for name, actual, expected in parity:
        error = max_error(actual, expected)
        errors.append(error)
        print('  parity  %-14s %.3e' % (name, error))
    for name in INDEPENDENT:
        mask = space.masks()[name]
        error = max_error(got[name][mask], tp[name][mask])
        reference_error = max_error(reference_projected[name][mask],
                                    tp[name][mask])
        errors.extend((error, reference_error))
        print('  roundtrip %-5s %.3e (reference %.3e)'
              % (name, error, reference_error))
    worst = max(errors)
    print('  worst error %.3e' % worst)
    if worst > TOLERANCE:
        raise AssertionError('%s exceeds %.1e' % (label, TOLERANCE))


def check_nonfinite_rejection(executable, scratch):
    """The native linear map must reject NaN and infinite inputs."""
    space = make_space(1, 1)
    for label, value in (('nan', np.nan), ('inf', np.inf),
                         ('negative-inf', -np.inf)):
        tp = make_input(space, 0, zero=True)
        tp['d1'][0, 0] = value
        input_file = scratch / ('nonfinite-' + label + '.input')
        output_file = scratch / ('nonfinite-' + label + '.output')
        write_input(input_file, 1, 1, tp)
        result = subprocess.run(
            [str(executable), str(input_file), str(output_file), 'linear'],
            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True)
        if result.returncode == 0:
            raise AssertionError(label + ' input was not rejected')
        if 'sr_build_linear failed' not in result.stdout:
            raise AssertionError('unexpected non-finite failure: ' +
                                 result.stdout)
    print('non-finite input rejection: PASS')


def main():
    module = ROOT / 'src/ccsd/ccsd_sr_map.f90'
    program = ROOT / 'tests/ccsd_sr_map/test_ccsd_sr_map.f90'
    compiler = os.environ.get('FC', 'gfortran')
    scratch_base = Path.home() / 'OpenCode/tmp'
    scratch_base.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='ccsd_sr_map_',
                                     dir=scratch_base) as temporary:
        scratch = Path(temporary)
        executable = scratch / 'test_ccsd_sr_map'
        command = [compiler, '-std=f2008', '-Wall', '-Wextra',
                   '-fcheck=all', '-ffree-line-length-none',
                   '-J', str(scratch), '-I', str(scratch),
                   str(module), str(program), '-o', str(executable)]
        print('compile:', ' '.join(command))
        subprocess.run(command, cwd=ROOT, check=True)
        cases = (('random', 2, 3, 11, False),
                 ('single-pair', 1, 1, 23, False),
                 ('zero', 2, 3, 0, True),
                 ('cn-shaped', 6, 53, 31, False))
        for case in cases:
            compare_case(*case, executable, scratch)
        linear_cases = (
            ('linear-random', 2, 3, 11, False),
            ('linear-single-pair', 1, 1, 23, False),
            ('linear-zero', 2, 3, 0, True),
            ('linear-cn-shaped', 6, 53, 31, False),
        )
        for case in linear_cases:
            compare_case(*case, executable, scratch, linear=True)
        check_nonfinite_rejection(executable, scratch)
    print('PASS: all SR and linear PSA block, mask round-trip, parity, '
          'and non-finite rejection checks <= 1e-12')
    return 0


if __name__ == '__main__':
    sys.exit(main())
