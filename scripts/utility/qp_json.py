#!/usr/bin/env python3

"""Strict reader of the QP3 JSON result documents.

Every run writes one complete, valid JSON document to
``<EZFIO>/json/NNNNN.json`` (see ``src/json/README.rst``).  Nothing here
repairs files: a file that does not parse is skipped, never rewritten.
"""

import json
import os
import re

_NAME = re.compile(r'^\d{5}\.json$')


def files(ezfio_filename):
    """Names of the JSON documents of an EZFIO, oldest first."""
    prefix = os.path.join(ezfio_filename, 'json')
    if not os.path.isdir(prefix):
        return []
    return sorted(n for n in os.listdir(prefix) if _NAME.match(n))


def load(filename):
    """Parses one document."""
    with open(filename) as f:
        return json.load(f)


def _valid_documents(ezfio_filename):
    """Yield ``(name, document)`` for readable, valid ``qp3/1`` objects."""
    prefix = os.path.join(ezfio_filename, 'json')
    for name in files(ezfio_filename):
        try:
            document = load(os.path.join(prefix, name))
        except (OSError, ValueError):
            continue
        if isinstance(document, dict) and document.get('schema') == 'qp3/1':
            yield name, document


def load_all(ezfio_filename):
    """All highest-valid documents of an EZFIO, keyed by file name."""
    return dict(_valid_documents(ezfio_filename))


def load_last(ezfio_filename):
    """The newest valid ``qp3/1`` document, or a clear not-found error."""
    valid = list(_valid_documents(ezfio_filename))
    if valid:
        return valid[-1][1]
    raise FileNotFoundError(
        os.path.join(ezfio_filename, 'json', 'NNNNN.json'))


def check(filename):
    """Return whether ``filename`` is a complete ``qp3/1`` object."""
    try:
        document = load(filename)
    except (OSError, ValueError):
        return False
    return isinstance(document, dict) and document.get('schema') == 'qp3/1'


def main(argv=None):
    """Command-line validation used by generated qp_mcp scripts."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', metavar='FILE', help='validate one result document')
    args = parser.parse_args(argv)
    if args.check is None:
        parser.error('one of --check FILE is required')
    if not check(args.check):
        print(f'{args.check}: not a complete qp3/1 document', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
