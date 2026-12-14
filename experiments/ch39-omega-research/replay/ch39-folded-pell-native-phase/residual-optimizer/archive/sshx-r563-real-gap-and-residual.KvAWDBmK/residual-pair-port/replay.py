"""Reproduce the archived residual Pell calculation from pinned inputs."""

import argparse
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
from subprocess import PIPE, run
import sys
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
REPOSITORY_REPLAY = Path("experiments/ch39-omega-research/replay")


def checked(data, digest, label):
    actual = sha256(data).hexdigest()
    if actual != digest:
        raise ValueError(f"SHA-256 mismatch for {label}: expected {digest}, got {actual}")
    return data


def read_experiments(repo, source):
    env = dict(os.environ, GIT_ALLOW_PROTOCOL="", GIT_NO_LAZY_FETCH="1")
    files = {}
    for name, digest in source["sha256"].items():
        ref = f"{source['commit']}:{name}"
        data = run(
            ["git", "--no-replace-objects", "-C", str(repo), "cat-file", "blob", ref],
            env=env,
            stdout=PIPE,
            check=True,
        ).stdout
        files[Path(name)] = checked(data, digest, ref)
    return files


def load_module(data, filename):
    namespace = {"__name__": Path(filename).stem, "__file__": str(filename)}
    exec(compile(data, str(filename), "exec"), namespace)
    return namespace


def compute(experiments_root):
    manifest = json.loads((HERE / "inputs.json").read_bytes())
    archive = {
        Path(name): checked((HERE / name).read_bytes(), digest, name)
        for name, digest in manifest["archive_sha256"].items()
    }
    experiments = read_experiments(experiments_root, manifest["experiments"])
    residual_path = Path(manifest["residual_source"])
    residual = load_module(archive[residual_path], HERE / residual_path)

    # The original absolute names remain as provenance keys in both receipts.
    # Rebase their reads to the packaged archives and pinned Git blobs.
    def archive_key(original):
        return Path("archive") / original.relative_to(residual["EVIDENCE"])

    raw = {
        original: checked(archive[archive_key(original)], digest, archive_key(original))
        for original, digest in residual["PINS"].items()
    }
    frontier_path = residual["ARCHIVE"] / "frontier.py"
    frontier = load_module(raw[frontier_path], HERE / archive_key(frontier_path))

    def frontier_bytes(original):
        if original.is_relative_to(frontier["REPLAY"]):
            path = REPOSITORY_REPLAY / original.relative_to(frontier["REPLAY"])
            return experiments[path]
        return archive[archive_key(original)]

    inputs = {
        original: checked(frontier_bytes(original), digest, original)
        for original, digest in frontier["PINS"].items()
    }
    phase = frontier["PHASE"]
    phase_ref = REPOSITORY_REPLAY / phase.relative_to(frontier["REPLAY"])
    endpoint_path = residual["ENDPOINT"] / "endpoint-data.json"
    endpoint = json.loads(raw[endpoint_path])
    tie_window = json.loads(inputs[phase / "tie-124/endpoint-window.json"])
    audit_path = residual["INCLUSIVE_AUDIT"].with_name("independent-audit.json")
    audit = json.loads(archive[archive_key(audit_path)])
    assert tie_window["source_sha256"]["R547 endpoint-data.json"] == residual["PINS"][endpoint_path]
    assert endpoint["strength_bracket"] == tie_window["strength_bracket"]
    assert endpoint["dyadic_denominator"] == tie_window["dyadic_denominator"] == audit["dyadic_denominator"]
    assert endpoint["terminal_window_numerators"] == tie_window["terminal_window_numerators"] == audit["target_dyadic"]
    assert audit["cut_counts"] == [39, 169, 107] and max(audit["cut_maxima_e105"]) < 0
    assert experiments[phase_ref / "closure-124/original/tail.exit"] == b"0\n"

    matched_path = phase / "tie-124/matched.py"
    matched_ref = phase_ref / "tie-124/matched.py"
    matched = load_module(inputs[matched_path], matched_ref)

    # Run both original numerical entry points with only their I/O rebound.
    frontier["source_bytes"] = lambda: inputs
    frontier["run_path"] = {str(matched_path): matched}.__getitem__
    frontier_stdout = StringIO()
    with redirect_stdout(frontier_stdout):
        frontier["main"]()
    frontier_receipt = raw[residual["ARCHIVE"] / "frontier-receipt.json"]
    if frontier_stdout.getvalue().encode("utf-8") != frontier_receipt:
        raise ValueError("Recomputed frontier receipt differs from the frozen bytes")

    residual["load_sources"] = lambda: (
        raw, SimpleNamespace(**frontier), inputs, SimpleNamespace(**matched)
    )
    report = residual["main"]()
    receipt = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("utf-8")
    if receipt != archive[residual_path.with_name("residual-receipt.json")]:
        raise ValueError("Recomputed residual receipt differs from the frozen bytes")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--experiments-root", required=True, type=Path,
        help="Git checkout or bare repository containing the pinned experiments commit",
    )
    args = parser.parse_args()
    if sys.version_info < (3, 10) or not __debug__:
        parser.error("Python 3.10 or later with assertions enabled is required")
    sys.stdout.buffer.write(compute(args.experiments_root))


if __name__ == "__main__":
    main()
