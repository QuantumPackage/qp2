#!/usr/bin/env python3
"""Print the immutable dependency-cache key for this checkout.

The key covers the configure inputs and the superproject's submodule
gitlinks.  Consumers and the cache producer must call this same helper.
"""

from hashlib import sha256
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[2]


def add_file(digest, relative_path):
    """Add a path and its bytes without ambiguous concatenations."""
    path = ROOT / relative_path
    digest.update(str(relative_path).encode())
    digest.update(b"\0")
    digest.update(path.read_bytes())
    digest.update(b"\0")


def main():
    digest = sha256()
    for name in (
            "configure", ".gitmodules", "VERSION",
            "scripts/utility/dependency_cache_key.py"):
        add_file(digest, name)

    # Compilation flags affect the dependencies' build and installed ABI.
    for path in sorted((ROOT / "config").glob("*.cfg")):
        add_file(digest, path.relative_to(ROOT))

    # In particular, a gitlink-only update must not reuse an older entry.
    pins = subprocess.check_output(
        ["git", "-C", str(ROOT), "ls-tree", "HEAD", "external/"],
        text=True,
    )
    digest.update(b"submodule-pins\0")
    digest.update(pins.encode())
    digest.update(b"\0")
    print("qp3-deps-" + digest.hexdigest())


if __name__ == "__main__":
    main()
