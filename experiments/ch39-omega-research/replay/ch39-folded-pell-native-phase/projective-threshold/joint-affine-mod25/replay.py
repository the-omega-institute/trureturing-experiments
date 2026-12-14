"""Replay the exact joint-affine evidence from a copy of the source packet."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

PACKET = Path(__file__).resolve().parent
ORIGINAL = PACKET / "original"
AUTHOR = Path("R605/joint-affine-lean")
ADDRESSED = Path("R605/point-residue-audit")
REVIEW = Path("R606/joint-affine-native-review")
MODULE = Path("D5/S3/Quantum/AURICOmega/SheetBeat")
PYTHON = [sys.executable, "-IBS"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def match(actual, expected):
    if actual.read_bytes() != expected.read_bytes():
        raise ValueError(f"{actual} differs from {expected}")


def verify_inputs():
    provenance = read_json(PACKET / "source-provenance.json")
    original_files = {path.relative_to(PACKET).as_posix()
                      for path in ORIGINAL.rglob("*") if path.is_file()}
    assert original_files == set(provenance)
    for name, record in provenance.items():
        path = PACKET / name
        assert path.stat().st_size == record["bytes"] and digest(path) == record["sha256"], path
    summaries = {}
    for batch, name, verdict in (
        ("R605", AUTHOR.name, "propose"),
        ("R605", ADDRESSED.name, "comment"),
        ("R606", REVIEW.name, "approve"),
    ):
        attempt = ORIGINAL / batch / "runner" / name
        status = read_json(attempt / "status.json")
        envelope = read_json(attempt / "result.json")
        report = read_json(ORIGINAL / batch / "batch-report.json")
        worker, = [w for w in report["workers"] if w["flight_id"] == status["flight_id"]]
        assert report["all_workers_waited"] and not report["interrupted"]
        assert worker["runner_exit_code"] == 0 and worker["receipt_error"] is None
        assert worker["attempt"] == status["attempt"]
        assert worker["status_ref"] == provenance[(attempt / "status.json").relative_to(PACKET).as_posix()]["original"]
        assert status["result_ref"] == provenance[(attempt / "result.json").relative_to(PACKET).as_posix()]["original"]
        assert status["completion_sentinel_ref"] == provenance[(attempt / "completion.sentinel").relative_to(PACKET).as_posix()]["original"]
        assert (attempt / "carrier.exit").read_bytes() == b"0\n"
        assert (attempt / "completion.sentinel").read_bytes() == b"complete\n"
        assert status["status"] == "COMPLETE" and status["carrier_exit"] == 0
        assert envelope["conclusion"]["verdict"] == status["verdict"] == verdict
        assert envelope["log_ref"] == status["log_refs"]["stdout"]
        summaries[name] = {"status": status["status"], "carrier_exit": 0, "verdict": verdict}
    return len(provenance), summaries


def run(name, argv, cwd, receipts, env):
    directory = receipts / name
    directory.mkdir()
    (directory / "invocation.json").write_text(json.dumps(
        {"argv": list(map(str, argv)), "cwd": str(cwd),
         "environment": {key: env[key] for key in ("TMPDIR", "LEAN_PATH") if key in env}},
        indent=2) + "\n")
    result = subprocess.run(argv, cwd=cwd, env=env, capture_output=True)
    (directory / "stdout").write_bytes(result.stdout)
    (directory / "stderr").write_bytes(result.stderr)
    (directory / "exit").write_text(f"{result.returncode}\n")
    if result.returncode:
        raise RuntimeError(f"{name} exited {result.returncode}. See {directory}")
    return directory


def compare(result, expected):
    for name in ("stdout", "stderr", "exit"):
        match(result / name, expected / name)


def python_replay(scratch, receipts, env):
    author = scratch / AUTHOR
    review = scratch / REVIEW
    root = scratch / "root"
    shutil.copyfile(author / "inputs/root/count.py", root / "count.py")
    result = run("root", [*PYTHON, "affine-residue-closure.py"], root, receipts, env)
    for stream, suffix in (("stdout", "original.json"), ("stderr", "stderr"), ("exit", "exit")):
        match(result / stream, root / f"affine-residue-closure.{suffix}")
    compare(result, ORIGINAL / REVIEW / "runs/root-original")
    result = run("generator", [*PYTHON, "replay.py"], author, receipts, env)
    compare(result, ORIGINAL / AUTHOR / "runs/replay-chunks")
    match(author / "JointAffine.lean", ORIGINAL / AUTHOR / "JointAffine.lean")

    # Relocate the three input roots of the historical R606 checker in scratch.
    # The checker and its exact original receipt remain preserved under original/.
    native_snapshot = review / "fresh" / MODULE / "PellLaboratoryMod25Threshold.lean"
    registered = scratch / "registered" / MODULE / native_snapshot.name
    shutil.copyfile(native_snapshot, registered)
    audit = (review / "audit.py").read_text()
    replacements = {
        'here.parents[1] / "sshx-r605-c18-residue-followup.qjrvdkLH"':
            'here.parents[1] / "R605"',
        'here.parents[1] / "43990-mod25-unit-quotient.oMgxBYM4"':
            'here.parents[1] / "root"',
        'Path("/home/heca/trureturing-ch39-mod25-threshold-43990")':
            '(here.parents[1] / "registered")',
    }
    for old, new in replacements.items():
        assert audit.count(old) == 1, old
        audit = audit.replace(old, new)
    (review / "audit-relocated.py").write_text(audit)
    result = run("independent-table", [*PYTHON, "audit-relocated.py"], review, receipts, env)
    compare(result, ORIGINAL / REVIEW / "runs/table-audit")
    result = run("addressed", [*PYTHON, "check.py"], scratch / ADDRESSED, receipts, env)
    compare(result, ORIGINAL / REVIEW / "runs/addressed-audit-retry")
    compare(result, ORIGINAL / ADDRESSED / "runs/final")

    for label, owner in read_json(PACKET / "predecessor.json").items():
        bundle = scratch / "predecessor" / label
        replay = bundle / "source" / owner["owner_path"]
        result = run(label, [*PYTHON, "replay.py"], replay, receipts, env)
        match(result / "stdout", bundle / "landed-replay.stdout")
        prefix = "landed-replay" if (bundle / "landed-replay.exit").exists() else "replay"
        for stream in ("stderr", "exit"):
            match(result / stream, bundle / f"{prefix}.{stream}")
        match(result / "stdout", bundle / "replay.stdout")


def lean_replay(scratch, receipts, env, lean, lake):
    library = lake / "build/lib/lean"
    packages = sorted((lake / "packages").glob("*/.lake/build/lib/lean"))
    pins = {
        lean: "bf8d54e4714cc4b03d3f6bb34c83b7202b87e49c8bfcbff6895c085bb90ceb38",
        library / MODULE / "PellLaboratoryDyadicBlockTransport.olean":
            "910b63006bdffaecdb1af05bd684764ed5bb582b76b83c15feb01e4fd586c4d1",
        lake / "packages/mathlib/.lake/build/lib/lean/Mathlib/Data/ZMod/Basic.olean":
            "184e41a946bee128b6f25075800c65c7306082fdfc1db11f3c6353cf08174d59",
    }
    for path, expected in pins.items():
        assert digest(path) == expected, path
    build = scratch / "lean-build"
    (build / MODULE).mkdir(parents=True)
    for name, expected in read_json(PACKET / "native-imports.json").items():
        source = library / name
        assert digest(source) == expected, source
        link = build / name
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to(source)
    env = dict(env, LEAN_PATH=os.pathsep.join(map(str, (build, library, *packages))))
    compare(run("lean-version", [lean, "--version"], build, receipts, env),
            ORIGINAL / REVIEW / "runs/version")
    original_review = ORIGINAL / REVIEW
    jobs = [
        (MODULE / "PellLaboratoryDyadicThreshold.lean", original_review / "fresh", "bridge-retry"),
        (MODULE / "PellLaboratoryMod25Threshold.lean", original_review / "fresh", "one-point-retry"),
        (Path("JointAffine.lean"), scratch / AUTHOR, "side"),
        (Path("NativeConsumer.lean"), scratch / AUTHOR, "full"),
        (Path("ReviewTypes.lean"), original_review, "typed-comparison-retry"),
    ]
    for name, source, receipt in jobs:
        shutil.copyfile(source / name, build / name)
        obj = name.with_suffix(".olean")
        result = run(receipt, [lean, "-o", obj, name], build, receipts, env)
        expected = original_review / "runs" / receipt
        if name.name == "ReviewTypes.lean":
            evidence = read_json(original_review / "evidence.json")
            old_paths = {Path(obj["path"]).name: obj["path"] for obj in evidence["resolved_objects"]}
            stdout = (expected / "stdout").read_bytes()
            for imported in (MODULE / "PellLaboratoryDyadicThreshold.olean", Path("JointAffine.olean")):
                before = os.fsencode(old_paths[imported.name])
                assert before in stdout
                stdout = stdout.replace(before, os.fsencode(build / imported))
            assert (result / "stdout").read_bytes() == stdout
            for stream in ("stderr", "exit"):
                match(result / stream, expected / stream)
        else:
            compare(result, expected)
        reference = original_review / ("fresh" if name.parent == MODULE else "") / obj
        match(build / obj, reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for scratch files and receipts")
    parser.add_argument("--lean", type=Path, help="pinned Lean executable for the native checks")
    parser.add_argument("--lake", type=Path, help="pinned prebuilt .lake dependency directory")
    args = parser.parse_args()
    if bool(args.lean) != bool(args.lake):
        parser.error("--lean and --lake must be supplied together")
    if not __debug__:
        parser.error("assertions must be enabled")
    output = args.output.resolve()
    count, workers = verify_inputs()
    output.mkdir()
    scratch = output / "scratch"
    shutil.copytree(ORIGINAL, scratch)
    receipts = output / "receipts"
    receipts.mkdir()
    temp = output / "tmp"
    temp.mkdir()
    env = dict(os.environ, TMPDIR=str(temp))
    env.pop("LEAN_PATH", None)
    python_replay(scratch, receipts, env)
    if args.lean:
        lean_replay(scratch, receipts, env, args.lean.resolve(), args.lake.resolve())
    print(json.dumps({"verified_originals": count, "runner_checks": workers,
                      "native_lean_replayed": bool(args.lean),
                      "replayed": sorted(p.name for p in receipts.iterdir())}, indent=2))


if __name__ == "__main__":
    main()
