#!/usr/bin/env python3
"""tau = 0 limit of the transcorrelated path: reproducible check (spec A4).

What is claimed
---------------
With a Jastrow that is identically zero, ``u(r1,r2) = j(r12) v(r1) v(r2) = 0``
everywhere, so every ``u``-dependent term of the TC Hamiltonian vanishes and
``H_tc`` must coincide with the plain electronic Hamiltonian ``H``.  On one
and the same determinant list, ``qp run fci`` (which diagonalises ``H``) and
``qp run diagonalize_tc_h`` (which diagonalises ``H_tc`` and prints
``eigval_right_tc_bi_orth``, nuclear repulsion included) must therefore give
the same total energy,

    |E_tc - E_fci| < 1e-10   (default tolerance, ``--tol``).

That is acceptance check A4 of ``docs/specs/tc-core-integration.md``.

How the Jastrow is made exactly zero
------------------------------------
Not with ``j2e_type``: the value ``None`` is documented in the plugin's
``EZFIO.cfg`` but ``j12_mu``, ``grad1_j12_mu`` and ``get_deriv_r12_j12`` all
``stop`` on it (``plugins/local/non_h_ints_mu/jast_deriv_utils.irp.f:25,100,
185``).  Not with ``mu_erf = 0`` either: the Jastrow divides by ``mu``.
``env_type = "None"`` has no branch in ``env_nucl`` (same file, ``:197``) and
stops as well.

The exact zero is the *envelope* factor.  With ``env_type = "Prod_Gauss"``,

    env(r) = prod_i ( 1 - exp(-env_expo_i |r - R_i|^2) )

so ``env_expo = 0`` at every nucleus makes each factor ``1 - exp(0) = 0``
*bitwise*, at any nucleus count, and ``u`` vanishes identically.  ``mu_erf``
(the default 0.5, from ``src/hamiltonian/EZFIO.cfg``) is then multiplied by
zero and cannot matter.  ``j2e_type`` stays at its default ``Mu``.

Why this is a real comparison and not a self-fulfilling one
-----------------------------------------------------------
``ao_two_e_tc_tot = tc_grad_and_lapl_ao + tc_grad_square_ao + ao_two_e_coul``
(``plugins/local/non_h_ints_mu/total_tc_int.irp.f``).  The two grid terms are
zero *integrands*: their providers are still evaluated on the Becke grid, and
a sum of exact zeros is an exact zero whatever the grid, so the grid sizes
cannot influence the answer once ``u = 0`` (that is why this check may use a
small grid for the H2O case -- see ``CASES`` below).  What remains is the
Coulomb part, which by default is assembled from the pivoted Cholesky
representation of the AO ERIs (``get_ao_integ_chol``, threshold
``ao_cholesky_threshold`` = 1e-12), whereas ``qp run fci`` uses the exact
analytic MO integrals.  Any residual above the tolerance that survives a
``--tc-save-mem`` rerun (which assembles the Coulomb part from
``ao_integrals_map`` instead, i.e. the exact AO ERIs) is therefore operator
mismatch in the ERI representation, not a bug in the TC algebra; a residual
that survives *that* is a genuine ``H_tc != H`` defect.  Both numbers are
reported, so the diagnosis is in the log either way.

Cases
-----
``h2`` / cc-pVDZ
    10 spatial MOs, 2 electrons, no ECP, geometry ``tests/input/h2_1.xyz``.
    The selection is driven to a *closed* list (``n_det_max`` far above it,
    ``pt2_max`` = 1e-12 so the run stops because no determinant H couples to
    is left to add).  It stops at **32** determinants with ``|PT2| = 0``
    exactly: ``H`` conserves a determinant's spatial irrep, so a CIPSI grown
    from the RHF ``Sigma_g+`` reference only reaches that sector -- the 100
    alpha-beta determinants of the 2-electron/10-MO space are *not* what one
    reference reaches.  ``N_det = 32`` is pinned and the closure is asserted
    through ``|PT2| < 1e-10``; the claim is then ``closed_space``, the
    strongest form available: no truncation enters the comparison, both codes
    diagonalise the same complete list in LAPACK, and a disagreement can only
    come from the operators.

``h2o`` / cc-pVDZ
    Spec A4's literal system.  Its full-CI space is unreachable here, so
    ``n_det_max`` is fixed and the claim is ``same_list``:
    ``qp run fci`` builds and diagonalises that list, then
    ``qp run diagonalize_tc_h`` reads the stored ``psi_det``
    (``read_wf = .True.``) and diagonalises ``H_tc`` on exactly that list.  No
    expectation about the size of the space is made; the script only asserts
    that both runs saw the same ``N_det`` -- otherwise the comparison is void
    and it exits 2 with the two numbers.  ``tests/input/h2o.xyz`` does exist
    in the tree (added by ``a03f2996``: 3 atoms, O at 0,0,0.1173 A, H at
    +-0.7572,-0.4692 A, i.e. R(O-H) = 0.9578 A, H-O-H = 104.48 deg), but it is
    a *different frame* from the geometry used here, so the geometry is still
    written out from ``H2O_XYZ`` below (nominal R(O-H) = 0.9584 A, angle
    104.45 deg; the coordinates as written give R = 0.9573 A) and its
    provenance is recorded.  Switching to the file would change the recorded
    numbers by a frame rotation, not by physics, and is deliberately not done
    here.

Both cases use the same keyword set otherwise: deterministic CIPSI
(``do_pt2 = False``), ``threshold_davidson = 1e-12``, ``n_det_max_full``
above ``N_det`` so *both* codes take the full-diagonalisation (LAPACK) path
and the comparison is between two exact eigenvalues of two matrices, and the
TC flags ``var_tc`` / ``three_body_h_tc`` asserted to be at their default
``False`` (a silent ``True`` would change the operator and void the check).

Outputs
-------
For each case, in ``tests/tc/refs/tau0/<case>/``:

``commands.txt``  the exact shell script that was executed (``bash`` re-runs
                  it verbatim; it is not a paraphrase).
``run.log``       its full stdout + stderr.
``result.txt``    human summary and the machine-readable line.
``result.json``   the same numbers plus provenance (QP_ROOT, git HEAD,
                  keywords, JSON record paths, elapsed time).

The scratch EZFIO stays in ``tests/tc/tau0/<case>/`` (untracked).

stdout carries exactly one machine-readable line::

    TAU0 case=<name> e_fci=<..> e_tc=<..> delta=<..> ndet=<..> claim=.. verdict=..

Exit status: 0 PASS, 1 FAIL (delta >= tol), 2 the comparison is void (space
mismatch, unparsable energy, program failure) or the check could not run.

Runtime
-------
H2/cc-pVDZ: seconds.  H2O/cc-pVDZ: minutes -- the TC driver builds the
``N_det x N_det`` TC Hamiltonian matrix and then applies ``H_tc`` to each of
its ``N_det`` eigenvectors, both O(N_det^2) in matrix-element evaluations.
Everything here is heavier than a minute, so run it under the machine lock::

    machine-reserve run --who gvs5h-tc --wait 5 -- python3 tests/tc/tools/tau0_check.py --system h2

(use ``--wait 5``, not ``--wait 0``: in the machine-reserve build of
2026-12-16 ``--wait 0`` fails with ``flock: timeout must be greater than 0``
and exits **75** even when the machine is free.  A 75 from ``--wait 5`` does
mean another session holds the lock -- not a bug, just wait.)

Only the Python standard library is used; every subprocess gets ``LC_ALL=C``.
"""

import argparse
import glob
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
# <root>/tests/tc/tools -> <root>
DEFAULT_QP_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))

TOL = 1.0e-10

# tests/input/h2o.xyz exists (a03f2996) but in a different frame (its
# R(O-H) = 0.9578 A, H-O-H = 104.48 deg, O at 0,0,0.1173), so this is the
# geometry used and the reason is recorded in result.json.  Angstrom, as
# `qp create_ezfio` expects.  Nominal R(O-H) = 0.9584 A, H-O-H = 104.45 deg,
# the usual QP water (the coordinates written below give R = 0.9573 A).
H2O_XYZ = """3
H2O R=0.9584A angle=104.45deg
O    0.0000000000    0.0000000000    0.0000000000
H    0.0000000000   -0.7570000000    0.5860000000
H    0.0000000000    0.7570000000    0.5860000000
"""

# `tc_grid` is (r1, a1, r2, a2) for the four `tc_keywords` grid sizes, or None
# to keep the code defaults (radial 30 / angular 50 for r1, 70 / 266 for r2).
# A small grid is legitimate here and only here: with u = 0 the integrands of
# both grid terms are exact zeros, so the grid size cannot change the answer
# -- it only sets how long "summing zeros" takes.  H2 is cheap enough to keep
# the default grid, H2O is not.
CASES = {
    "h2": {
        "label": "H2/cc-pVDZ",
        "geometry_file": "tests/input/h2_1.xyz",
        "geometry_inline": None,
        "geometry_note": "repo test geometry tests/input/h2_1.xyz",
        "nucl_num": 2,
        "n_det_max": 100000,
        "n_det_max_full": 10000,
        # 32 = the closed determinant list QP's selection reaches from the RHF
        # reference: H conserves a determinant's spatial irrep, so the RHF
        # Sigma_g+ reference only generates the Sigma_g+ sector, not the 100
        # alpha-beta determinants of the 2-electron/10-MO space.  The
        # operational proof that the list is complete is |PT2| = 0 exactly
        # (the last selection found nothing outside it that H couples to);
        # the count is pinned so that a silent change of the space is caught.
        "expected_ndet": 32,
        "require_closed": True,
        "tc_grid": None,
    },
    "h2o": {
        "label": "H2O/cc-pVDZ",
        "geometry_file": None,
        "geometry_inline": H2O_XYZ,
        "geometry_note": "inline H2O_XYZ (tests/input/h2o.xyz exists since a03f2996 but in a different frame)",
        "nucl_num": 3,
        "n_det_max": 2000,
        "n_det_max_full": 5000,
        # truncated selected space: the claim is "same list", the size depends
        # on the selection growth and is not pinned (only |dE| < tol is).
        "expected_ndet": None,
        "require_closed": False,
        "tc_grid": (10, 14, 10, 14),
    },
}

# ---------------------------------------------------------------------------
# script generation
# ---------------------------------------------------------------------------


def keyword_lines(case, opts):
    """`qp set` lines: the zero Jastrow and the two-run setup."""
    n = case["nucl_num"]
    lines = [
        "# --- zero Jastrow: env_type=Prod_Gauss with env_expo=0 gives",
        "#     env(r) = prod_i (1-exp(0)) = 0 exactly, so u(r1,r2) = 0.",
        "#     j2e_type stays at its default Mu (none of the 'None' paths",
        "#     exist: they stop), and mu_erf stays at its default.",
        "qp set tc_keywords tc_integ_type numeric",
        "qp set jastrow j2e_type Mu",
        "qp set jastrow j1e_type None",
        "qp set jastrow env_type Prod_Gauss",
        'qp set jastrow env_coef "[%s]"' % ", ".join(["1.0"] * n),
        'qp set jastrow env_expo "[%s]"' % ", ".join(["0.0"] * n),
        "# --- H diagonalisation: deterministic CIPSI, LAPACK on the list",
        "qp set determinants n_states 1",
        "qp set determinants read_wf False",
        "qp set determinants n_det_max %d" % case["n_det_max"],
        "qp set perturbation do_pt2 False",
        "qp set perturbation pt2_max 1e-12",
        "qp set davidson_keywords threshold_davidson %s" % opts.threshold_davidson,
        "qp set davidson_keywords n_det_max_full %d" % case["n_det_max_full"],
    ]
    if case["tc_grid"]:
        r1, a1, r2, a2 = case["tc_grid"]
        lines += [
            "# --- small TC grid (exact for u=0, see the module docstring)",
            "qp set tc_keywords tc_grid1_r %d" % r1,
            "qp set tc_keywords tc_grid1_a %d" % a1,
            "qp set tc_keywords tc_grid2_r %d" % r2,
            "qp set tc_keywords tc_grid2_a %d" % a2,
        ]
    if opts.tc_save_mem:
        lines += [
            "# --- --tc-save-mem: assemble the Coulomb part from",
            "#     ao_integrals_map (exact) instead of the Cholesky vectors",
            "qp set tc_keywords tc_save_mem True",
        ]
    return lines


def assertion_lines(case, opts):
    """`qp get` lines with their expected value, as shell `test` guards."""
    n = case["nucl_num"]
    expected = [
        ("tc_keywords", "var_tc", "False"),
        ("tc_keywords", "three_body_h_tc", "False"),
        ("jastrow", "env_type", "'Prod_Gauss'"),
        ("jastrow", "j2e_type", "'Mu'"),
        ("jastrow", "j1e_type", "'None'"),
        ("jastrow", "env_coef", "[%s]" % ", ".join(["1.0"] * n)),
        ("jastrow", "env_expo", "[%s]" % ", ".join(["0.0"] * n)),
        ("determinants", "n_states", "1"),
        ("perturbation", "do_pt2", "False"),
        ("davidson_keywords", "n_det_max_full", str(case["n_det_max_full"])),
    ]
    if opts.tc_save_mem:
        expected.append(("tc_keywords", "tc_save_mem", "True"))
    lines = ["# --- asserts: a silent change of one of these voids the check ---"]
    for module, param, want in expected:
        lines.append(
            'got="$(qp get %s %s)" || exit 3' % (module, param)
        )
        lines.append(
            'test "$got" = "%s" || { echo "TAU0_ASSERT_FAIL %s/%s'
            ' got=[$got] want=%s"; exit 3; }' % (want, module, param, want)
        )
    return lines


def build_script(case_name, case, opts, ez_dir, xyz_path, commands_path):
    """The exact shell script that is executed, as a list of lines."""
    if case["geometry_inline"] is not None:
        xyz_block = [
            "# geometry: %s" % case["geometry_note"],
            "cat > \"%s\" <<'XYZ'" % xyz_path,
        ] + case["geometry_inline"].rstrip("\n").split("\n") + ["XYZ"]
    else:
        xyz_block = ["# geometry: %s" % case["geometry_note"]]

    lines = [
        "#!/bin/bash",
        "# tau=0 check of the TC path -- written by %s" % os.path.relpath(
            os.path.abspath(__file__), opts.qp_root
        ),
        "# " + case["label"] + "   spec A4   |dE| < %g" % opts.tol,
        "# Re-generate with:",
        "#   python3 %s --system %s --basis %s%s"
        % (
            os.path.relpath(os.path.abspath(__file__), opts.qp_root),
            case_name,
            opts.basis,
            " --tc-save-mem" if opts.tc_save_mem else "",
        ),
        "# Re-run this exact script with:",
        "#   bash %s" % os.path.relpath(commands_path, opts.qp_root),
        "",
        "export LC_ALL=C",
        'export QP_ROOT="%s"' % opts.qp_root,
        'source "$QP_ROOT/quantum_package.rc"',
        "set -eo pipefail",
        'cd "$QP_ROOT"',
        "",
        'EZ="%s"' % ez_dir,
        "",
    ]
    lines += xyz_block
    lines += [
        "",
        "# --- fresh EZFIO (never reused: a modified EZFIO is not an input) ---",
        'rm -rf "$EZ"',
        'qp create_ezfio -b %s "%s" -o "$EZ"' % (opts.basis, xyz_path),
        'qp set_file "$EZ"',
        "",
    ]
    lines += keyword_lines(case, opts)
    lines += [""]
    lines += assertion_lines(case, opts)
    lines += [
        "",
        "# --- the three programs: H, then H_tc on the same stored psi_det ---",
        'echo "TAU0_PHASE scf begin seconds=$SECONDS"',
        "qp run scf",
        'echo "TAU0_PHASE scf end seconds=$SECONDS"',
        'echo "TAU0_PHASE fci begin seconds=$SECONDS"',
        "qp run fci",
        'echo "TAU0_PHASE fci end seconds=$SECONDS"',
        'echo "TAU0_PHASE tc begin seconds=$SECONDS"',
        "qp run diagonalize_tc_h",
        'echo "TAU0_PHASE tc end seconds=$SECONDS"',
        'echo "TAU0_PHASE json $(ls "$EZ"/json/*.json 2>/dev/null | tr "\\n" " ")"',
        'echo "TAU0_PHASE done seconds=$SECONDS"',
        "",
    ]
    return lines


# ---------------------------------------------------------------------------
# parsing
# ---------------------------------------------------------------------------

# `print_summary` row, single state: (1X,I5,I9,F16.8,F16.8,...)
# (src/iterations/print_summary.irp.f).  Anchoring on the 8 decimals of the
# F16.8 fields keeps unrelated stdout numbers out.
RE_FCI_ROW = re.compile(r"^\s+(\d+)\s+(\d+)\s+(-?\d+\.\d{8})\s+(-?\d+\.\d{8})", re.M)
RE_TC_NDET = re.compile(r"nb of det\s*=\s*(\d+)")
RE_TC_E = re.compile(r"eigval_right_tc_bi_orth\s*=\s*(\S+)")
RE_ASSERT_FAIL = re.compile(r"^TAU0_ASSERT_FAIL (.*)$", re.M)
RE_POINT_GROUP = re.compile(r"State irreps: group (\S+),\s*(\d+) irreps")


def fortran_float(text):
    """Parse a Fortran list-directed real (`1.234`, `1.2E+01`, `1.2D+01`)."""
    return float(text.strip().replace("D", "E").replace("d", "e"))


def parse_fci_stdout(log):
    """(n_det, E_var, E_plus_pt2) of the last CIPSI table row, or None."""
    start = log.rfind("CIPSI")
    if start < 0:
        return None
    rows = RE_FCI_ROW.findall(log[start:])
    if not rows:
        return None
    _it, n_det, e_var, e_pt2 = rows[-1]
    return int(n_det), float(e_var), float(e_pt2)


def parse_tc_stdout(log):
    """(n_det, E_tc) from diagonalize_tc_h, or (None, None)."""
    ndet = RE_TC_NDET.findall(log)
    energies = RE_TC_E.findall(log)
    n = int(ndet[-1]) if ndet else None
    e = fortran_float(energies[0]) if len(energies) == 1 else None
    return n, e, len(energies)


def cipsi_json(ez_dir):
    """(path, document) of the newest JSON record holding a cipsi result."""
    for path in sorted(glob.glob(os.path.join(ez_dir, "json", "*.json")), reverse=True):
        try:
            with open(path) as handle:
                doc = json.load(handle)
        except (ValueError, OSError):
            continue
        if isinstance(doc, dict) and "cipsi" in doc.get("results", {}):
            return path, doc
    return None, None


def first(value):
    """First element of a JSON record that may be a scalar or a list."""
    if isinstance(value, list):
        return value[0] if value else None
    return value


def git_head(qp_root):
    try:
        out = subprocess.run(
            ["git", "-C", qp_root, "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            env=dict(os.environ, LC_ALL="C"),
            check=False,
        )
    except OSError:
        return None
    return out.stdout.strip() if out.returncode == 0 else None


# ---------------------------------------------------------------------------
# the check
# ---------------------------------------------------------------------------


def run_case(case_name, opts):
    case = CASES[case_name]
    if opts.ndet_max is not None:
        case = dict(case, n_det_max=opts.ndet_max)
    if opts.ndet_max_full is not None:
        case = dict(case, n_det_max_full=opts.ndet_max_full)
    if opts.tc_grid is not None:
        case = dict(case, tc_grid=None if opts.tc_grid == "code" else (10, 14, 10, 14))

    work_dir = os.path.join(opts.work_root, case_name)
    refs_dir = os.path.join(opts.refs_root, case_name)
    ez_dir = os.path.join(work_dir, case_name + ".ezfio")
    xyz_path = (
        os.path.join(opts.qp_root, case["geometry_file"])
        if case["geometry_file"]
        else os.path.join(work_dir, case_name + ".xyz")
    )
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(refs_dir, exist_ok=True)

    commands_path = os.path.join(refs_dir, "commands.txt")
    log_path = os.path.join(refs_dir, "run.log")
    result_txt = os.path.join(refs_dir, "result.txt")
    result_json = os.path.join(refs_dir, "result.json")

    script = build_script(case_name, case, opts, ez_dir, xyz_path, commands_path)
    with open(commands_path, "w") as handle:
        handle.write("\n".join(script))

    if opts.print_commands:
        print("\n".join(script))
        return None

    print("tau0_check: %s -> %s" % (case["label"], ez_dir), flush=True)
    started = time.time()
    try:
        proc = subprocess.run(
            ["bash", commands_path],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=dict(os.environ, LC_ALL="C"),
            timeout=opts.timeout,
            check=False,
        )
        log, rc = proc.stdout, proc.returncode
    except subprocess.TimeoutExpired as expired:
        log = (expired.stdout or "") if isinstance(expired.stdout, str) else ""
        log += "\nTAU0_ERROR timeout after %s s\n" % opts.timeout
        rc = -9
    elapsed = time.time() - started

    with open(log_path, "w") as handle:
        handle.write(log)

    # ---- parse ---------------------------------------------------------
    fci_json_path, fci_doc = cipsi_json(ez_dir)
    n_det_json = e_fci_json = pt2_json = None
    if fci_doc is not None:
        blob = fci_doc["results"]["cipsi"]
        n_det_json = blob.get("n_det")
        e_fci_json = first(blob.get("states", {}).get("energy"))
        pt2_json = first(blob.get("states", {}).get("pt2"))

    fci_stdout = parse_fci_stdout(log)
    n_det_tc, e_tc, n_tc_e_lines = parse_tc_stdout(log)
    asserts_failed = RE_ASSERT_FAIL.findall(log)
    point_group_match = RE_POINT_GROUP.search(log)
    point_group = point_group_match.group(1) if point_group_match else None

    n_det_fci = n_det_json if n_det_json is not None else (
        fci_stdout[0] if fci_stdout else None
    )
    e_fci = e_fci_json if e_fci_json is not None else (
        fci_stdout[1] if fci_stdout else None
    )

    # ---- verdict -------------------------------------------------------
    problems = []
    if rc != 0:
        problems.append("a command exited with status %d" % rc)
    if asserts_failed:
        problems.append("assert failed: " + "; ".join(asserts_failed))
    if n_det_fci is None or e_fci is None:
        problems.append("could not read E_fci / N_det (JSON and stdout both)")
    if n_det_tc is None or e_tc is None:
        problems.append("could not read E_tc / N_det from diagonalize_tc_h stdout")
    if n_tc_e_lines != 1:
        problems.append(
            "diagonalize_tc_h printed %d 'eigval_right_tc_bi_orth' lines, expected 1"
            % n_tc_e_lines
        )
    if n_det_fci is not None and n_det_tc is not None and n_det_fci != n_det_tc:
        problems.append(
            "different determinant spaces: fci N_det=%d, diagonalize_tc_h N_det=%d"
            % (n_det_fci, n_det_tc)
        )

    delta = abs(e_tc - e_fci) if (e_tc is not None and e_fci is not None) else None
    if delta is not None and delta >= opts.tol:
        problems.append("|dE| = %.3e >= %g" % (delta, opts.tol))

    closed = pt2_json is not None and abs(pt2_json) < 1e-10
    claim = "closed_space" if closed else "same_list"
    if case["expected_ndet"] is not None and n_det_fci != case["expected_ndet"]:
        problems.append(
            "the h2 determinant space changed: N_det=%s (pinned %d) -- the"
            " closed-space claim is void"
            % (n_det_fci, case["expected_ndet"])
        )
    elif pt2_json is not None and abs(pt2_json) > 1e-10 and case["require_closed"]:
        problems.append(
            "N_det is the pinned closed space but |PT2| = %s > 1e-10: the fci"
            " Hamiltonian disagrees with its own determinant list"
            % pt2_json
        )

    if delta is not None and delta < opts.tol and not problems:
        verdict, exit_code = "PASS", 0
    elif delta is not None and delta >= opts.tol:
        verdict, exit_code = "FAIL", 1
    else:
        verdict, exit_code = "VOID", 2

    machine = (
        "TAU0 case=%s e_fci=%s e_tc=%s delta=%s ndet=%s claim=%s verdict=%s"
        % (
            case_name,
            "%.17g" % e_fci if e_fci is not None else "nan",
            "%.17g" % e_tc if e_tc is not None else "nan",
            "%.6e" % delta if delta is not None else "nan",
            n_det_fci if n_det_fci is not None else "nan",
            claim,
            verdict,
        )
    )

    # ---- result.json ---------------------------------------------------
    record = {
        "case": case_name,
        "system": case["label"],
        "basis": opts.basis,
        "claim": claim,
        "claim_meaning": (
            "the determinant list is closed under H (|PT2| = 0 exactly): every"
            " determinant H couples to the reference is in it, so no truncation"
            " enters the comparison"
            if claim == "closed_space"
            else "the two programs diagonalised the same stored determinant list;"
            " it is a truncated selected space and no completeness is claimed"
        ),
        "geometry": case["geometry_note"],
        "e_fci": e_fci,
        "e_tc": e_tc,
        "delta": delta,
        "tol": opts.tol,
        "ndet": n_det_fci,
        "ndet_fci": n_det_fci,
        "ndet_tc": n_det_tc,
        "ndet_pinned": case["expected_ndet"],
        "pt2_fci": pt2_json,
        "space_closed": closed,
        "point_group": point_group,
        "verdict": verdict,
        "problems": problems,
        "stdout_table": {
            "n_det": fci_stdout[0] if fci_stdout else None,
            "e_var": fci_stdout[1] if fci_stdout else None,
            "e_plus_pt2": fci_stdout[2] if fci_stdout else None,
        },
        "json_records": {
            "fci": fci_json_path,
            "tc": None,
            "tc_note": "diagonalize_tc_h does not call json_init: no JSON record"
            " exists for the TC driver, the energy is the stdout line"
            " 'eigval_right_tc_bi_orth' (the value the .bats grep for)",
        },
        "keywords": {
            "tc_keywords/tc_integ_type": "numeric",
            "jastrow/j2e_type": "Mu (default)",
            "jastrow/j1e_type": "None",
            "jastrow/env_type": "Prod_Gauss",
            "jastrow/env_coef": [1.0] * case["nucl_num"],
            "jastrow/env_expo": [0.0] * case["nucl_num"],
            "hamiltonian/mu_erf": "untouched default",
            "tc_keywords/var_tc": False,
            "tc_keywords/three_body_h_tc": False,
            "tc_keywords/tc_save_mem": bool(opts.tc_save_mem),
            "tc_keywords/tc_grid": case["tc_grid"],
            "determinants/n_states": 1,
            "determinants/n_det_max": case["n_det_max"],
            "perturbation/do_pt2": False,
            "perturbation/pt2_max": 1e-12,
            "davidson_keywords/threshold_davidson": opts.threshold_davidson,
            "davidson_keywords/n_det_max_full": case["n_det_max_full"],
        },
        "provenance": {
            "qp_root": opts.qp_root,
            "git_head": git_head(opts.qp_root),
            "script": os.path.relpath(os.path.abspath(__file__), opts.qp_root),
            "machine_line": machine,
            "elapsed_s": round(elapsed, 1),
            "exit_code": rc,
        },
        "paths": {
            "ezfio": ez_dir,
            "commands": commands_path,
            "log": log_path,
            "result_txt": result_txt,
            "result_json": result_json,
        },
    }
    with open(result_json, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")

    # ---- result.txt ----------------------------------------------------
    human = [
        "tau=0 check of the TC path -- %s, basis %s" % (case["label"], opts.basis),
        "",
        "geometry          : %s" % case["geometry_note"],
        "EZFIO             : %s" % ez_dir,
        "determinant list  : %s determinants, seen by both programs"
        % n_det_fci,
        "point group       : %s" % (point_group or "n/a"),
        "claim             : %s (%s)" % (claim, record["claim_meaning"]),
        "E(H)   qp run fci : %s   (json record: %s)"
        % ("%.17g" % e_fci if e_fci is not None else "nan", fci_json_path),
        "E(Htc) diagonalize: %s   (stdout eigval_right_tc_bi_orth)"
        % ("%.17g" % e_tc if e_tc is not None else "nan"),
        "|dE|              : %s   (tolerance %g)"
        % ("%.3e" % delta if delta is not None else "nan", opts.tol),
        "|PT2| of the FCI  : %s"
        % ("%.3e" % abs(pt2_json) if pt2_json is not None else "n/a"),
        "TC ERI assembly   : %s"
        % (
            "exact ao_integrals_map (tc_save_mem=True)"
            if opts.tc_save_mem
            else "pivoted Cholesky (tc_save_mem=False, the default path)"
        ),
        "elapsed           : %.1f s" % elapsed,
        "verdict           : %s" % verdict,
    ]
    if problems:
        human.append("")
        human.append("problems:")
        human += ["  - " + problem for problem in problems]
    human += ["", machine]
    text = "\n".join(human) + "\n"
    with open(result_txt, "w") as handle:
        handle.write(text)
    print(text, end="")
    return exit_code


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="tau0_check.py",
        description="tau=0 check of the transcorrelated path (spec A4):"
        " with a zero Jastrow, H_tc must reproduce the FCI energy on the same"
        " determinant list to |dE| < 1e-10.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Outputs\n-------")[1],
    )
    parser.add_argument(
        "--system", default="h2", choices=sorted(CASES),
        help="test system (default: %(default)s)",
    )
    parser.add_argument(
        "--basis", default="cc-pvdz",
        help="basis set passed to qp create_ezfio (default: %(default)s;"
        " only cc-pvdz is validated -- the h2 N_det=100 assertion assumes it)",
    )
    parser.add_argument(
        "--ndet-max", type=int, default=None,
        help="override determinants/n_det_max (default: per case)",
    )
    parser.add_argument(
        "--ndet-max-full", type=int, default=None,
        help="override davidson_keywords/n_det_max_full, must stay above N_det"
        " so both codes take the LAPACK path (default: per case)",
    )
    parser.add_argument(
        "--threshold-davidson", default="1e-12",
        help="davidson_keywords/threshold_davidson (default: %(default)s)",
    )
    parser.add_argument(
        "--tol", type=float, default=TOL,
        help="tolerance on |dE| in hartree (default: %(default)g)",
    )
    parser.add_argument(
        "--tc-save-mem", action="store_true",
        help="set tc_keywords/tc_save_mem=True: assemble the Coulomb part of"
        " ao_two_e_tc_tot from ao_integrals_map (exact AO ERIs) instead of the"
        " pivoted Cholesky vectors. Diagnosis mode: a residual that closes"
        " under this flag is an ERI representation effect, not the TC operator",
    )
    parser.add_argument(
        "--tc-grid", default=None, choices=["code", "min"],
        help="TC Becke grid: 'code' keeps the code defaults (30/50, 70/266),"
        " 'min' sets 10/14, 10/14. Exact for u=0 by construction (the"
        " integrands are identically zero); default: per case",
    )
    parser.add_argument(
        "--qp-root", default=os.environ.get("QP_ROOT") or DEFAULT_QP_ROOT,
        help="Quantum Package root of the built tree (default: the tree this"
        " script lives in, or $QP_ROOT)",
    )
    parser.add_argument(
        "--work-root", default=None,
        help="scratch root for the EZFIO (default: <qp-root>/tests/tc/tau0)",
    )
    parser.add_argument(
        "--refs-root", default=None,
        help="root for commands.txt/run.log/result.* (default:"
        " <qp-root>/tests/tc/refs/tau0)",
    )
    parser.add_argument(
        "--timeout", type=int, default=900,
        help="wall-clock limit on the generated script, seconds"
        " (default: %(default)s)",
    )
    parser.add_argument(
        "--print-commands", action="store_true",
        help="write commands.txt, print it, and stop before running anything",
    )
    opts = parser.parse_args(argv)

    opts.qp_root = os.path.abspath(opts.qp_root)
    if not os.path.isfile(os.path.join(opts.qp_root, "quantum_package.rc")):
        parser.error("%s is not a Quantum Package tree (no quantum_package.rc)"
                     % opts.qp_root)
    opts.work_root = opts.work_root or os.path.join(opts.qp_root, "tests/tc/tau0")
    opts.refs_root = opts.refs_root or os.path.join(opts.qp_root, "tests/tc/refs/tau0")

    return run_case(opts.system, opts)


if __name__ == "__main__":
    sys.exit(main() or 0)
