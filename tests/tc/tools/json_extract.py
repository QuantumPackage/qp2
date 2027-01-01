#!/usr/bin/env python3
"""Print one value from the newest QP3 JSON record of a given program.

Usage:
    json_extract.py EZFIO RUN_KIND PATH [--index N]

``PATH`` is slash-separated below the document root, for example
``results/tc_bi_ortho/states/energy``.  Only valid ``qp3/1`` documents are
considered, and the newest document whose ``run.kind`` equals ``RUN_KIND``
is used.  A missing record or key is an error; there is deliberately no
stdout fallback.  ``--copy PATH`` preserves the selected document as a
sidecar for the order-dependent 11/31/13 suites.
"""

import argparse
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "utility"))
import qp_json  # noqa: E402


def newest_document(ezfio, kind):
    """Return the newest valid document written by *kind*, or None.

    The 11/31/13 suites can recreate an EZFIO after an earlier driver ran.
    In that case the sidecar written by the driver's extraction is the only
    remaining record; it is used only when the fixture has no such document.
    """
    for name in reversed(qp_json.files(ezfio)):
        path = os.path.join(ezfio, "json", name)
        try:
            document = qp_json.load(path)
        except (OSError, ValueError):
            continue
        if document.get("schema") != "qp3/1":
            continue
        if document.get("run", {}).get("kind") != kind:
            continue
        return path, document
    suffix = {
        "diagonalize_tc_h": ".cisd_tc_bi_ortho.json",
        "fci_tc_bi_ortho": ".fci_tc_bi_ortho.json",
    }.get(kind)
    if suffix:
        path = ezfio + suffix
        try:
            document = qp_json.load(path)
        except (OSError, ValueError):
            return None, None
        if (document.get("schema") == "qp3/1"
                and document.get("run", {}).get("kind") == kind):
            return path, document
    return None, None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ezfio")
    parser.add_argument("run_kind")
    parser.add_argument("path")
    parser.add_argument("--index", type=int, default=None,
                        help="index into a JSON array before printing")
    parser.add_argument("--copy", default=None,
                        help="also copy the selected document to this path")
    args = parser.parse_args(argv)

    path, document = newest_document(args.ezfio, args.run_kind)
    if document is None:
        parser.error("no valid qp3/1 JSON record for run.kind=%r in %s"
                     % (args.run_kind, args.ezfio))
    value = document
    try:
        for component in args.path.strip("/").split("/"):
            value = value[component]
        if args.index is not None:
            value = value[args.index]
    except (KeyError, IndexError, TypeError) as error:
        parser.error("cannot read %s in %s: %s" % (args.path, path, error))
    if value is None:
        parser.error("%s is null (not available) in %s" % (args.path, path))
    if args.copy:
        shutil.copyfile(path, args.copy)
    if isinstance(value, bool):
        print("true" if value else "false")
    elif isinstance(value, (int, float)):
        print(format(value, ".17g"))
    else:
        print(value)
    return 0


if __name__ == "__main__":
    sys.exit(main())
