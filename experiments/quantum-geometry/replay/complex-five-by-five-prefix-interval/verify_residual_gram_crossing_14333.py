#!/usr/bin/env python3
"""Replay the accepted exact cover for the complex product-cap trial 14333/1000."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parent
MANIFEST = SOURCE / "14333-inputs" / "manifest.json"
PARTS = ("left", "central-0", "central-1", "central-2", "residual", "central", "right")


def read_pinned(pin):
    path = SOURCE / pin["path"]
    data = path.read_bytes()
    if sha256(data).hexdigest() != pin["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {pin['path']}")
    return data


def stage_inputs(directory, manifest):
    """Restore the accepted replay's relative paths inside a temporary directory."""
    provenance = {"inputs": {}, "correction_git_blobs": {},
                  "left_leaf_table_sha256": manifest["left_leaf_table_sha256"]}
    for alias, pin in manifest["inputs"].items():
        target = directory / alias
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(read_pinned(pin))
        provenance["inputs"][alias] = {"package_sha256": pin["sha256"]}
        if alias.startswith("sources/correction/"):
            provenance["correction_git_blobs"][target.name] = pin["git_blob"]
    (directory / "provenance.json").write_text(json.dumps(provenance))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", choices=("full", "composition", *PARTS), default="full")
    args = parser.parse_args()
    manifest = json.loads(MANIFEST.read_bytes())
    expected = read_pinned(manifest["replay_fixture"])
    with TemporaryDirectory(prefix="complex-14333-") as temp:
        directory = Path(temp)
        stage_inputs(directory, manifest)
        replay = runpy.run_path(str(directory / "replay.py"))
        provenance = replay["check_inputs"]()
        if args.part == "full":
            for part in PARTS:
                replay["check_part"](part, provenance)
        elif args.part != "composition":
            replay["check_part"](args.part, provenance)
            return
        actual = replay["encode"](replay["compose"]())
        if actual != expected:
            raise ValueError("Composition does not match the pinned replay fixture")
        sys.stdout.buffer.write(actual)


if __name__ == "__main__":
    main()
