"""Replay retained arithmetic and save each invocation, stream and exit."""
from argparse import ArgumentParser
from datetime import datetime, timezone
from hashlib import sha1, sha256
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
AUDIT = HERE / "originals/r639/pell-shortest-audit"
R638 = AUDIT / "inputs/r638/pell-native-shortest"
LOSS_BOUNDS = HERE / "originals/r636/c39-loss-bounds"
ENVELOPE = HERE / "envelope"
R642 = ENVELOPE / "inputs/r642"


def retained_stream(reference, name):
    return reference.with_name(reference.name.removesuffix("stdout") + name)


def check_native_inputs():
    manifest = json.loads((HERE / "native-inputs.json").read_bytes())
    model = manifest["model"]
    for name in model["bundled_copies"]:
        content = (HERE / name).read_bytes()
        if sha256(content).hexdigest() != model["sha256"]:
            raise SystemExit(f"{name} differs from the pinned native model SHA-256")
        header = f"blob {len(content)}\0".encode()
        if sha1(header + content).hexdigest() != model["git_blob_sha1"]:
            raise SystemExit(f"{name} differs from the pinned Git blob")
    for name, digest in manifest["arithmetic_inputs_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"{name} differs from the retained arithmetic input")
    print("native inputs: pinned Git blob and SHA-256 hashes verified")


def capture(destination, script, cwd, reference, *, args=(), expected_exit=0):
    destination.mkdir()
    argv = [sys.executable, "-I", "-B", str(script), *args]
    supplied_input = retained_stream(reference, "stdin").read_bytes() if reference else b""
    started = datetime.now(timezone.utc)
    result = subprocess.run(argv, cwd=cwd, input=supplied_input, capture_output=True)
    finished = datetime.now(timezone.utc)
    (destination / "stdin").write_bytes(supplied_input)
    (destination / "stdout").write_bytes(result.stdout)
    (destination / "stderr").write_bytes(result.stderr)
    observed_exit = f"{result.returncode}\n".encode()
    (destination / "exit").write_bytes(observed_exit)
    (destination / "invocation.json").write_text(json.dumps({
        "argv": argv, "cwd": str(cwd), "started_at": started.isoformat(),
        "finished_at": finished.isoformat(), "python": sys.version,
        "script_sha256": sha256(script.read_bytes()).hexdigest(),
        "reference": str(reference.relative_to(HERE)) if reference else None,
        "expected_exit": expected_exit,
    }, indent=2) + "\n")
    if result.returncode != expected_exit:
        raise SystemExit(f"{destination.name}: expected exit {expected_exit}, got {result.returncode}")
    if reference:
        comparisons = {"stdout": result.stdout, "stderr": result.stderr, "exit": observed_exit}
        for stream, content in comparisons.items():
            if content != retained_stream(reference, stream).read_bytes():
                raise SystemExit(f"{destination.name} differs from retained {stream}")
    print(f"{destination.name}: exit {expected_exit}"
          + (", byte-identical streams and exit" if reference else ""))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for replay records")
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True)
    check_native_inputs()
    capture(output / "r638", R638 / "verify.py", AUDIT, R638 / "replay-verified/stdout")
    capture(output / "r639", AUDIT / "audit.py", AUDIT, AUDIT / "replay/stdout")
    bounds_workspace = LOSS_BOUNDS / "workspace"
    capture(output / "c39-jets", bounds_workspace / "check_jets.py",
            bounds_workspace, R638 / "inputs/C39-jets/stdout")
    capture(output / "c39-loss-bounds", bounds_workspace / "check_bounds.py",
            bounds_workspace, LOSS_BOUNDS / "original.stdout")
    guard = HERE / "r641/guard.py"
    guard_record = HERE / "r641/runs/guard"
    original_hash = json.loads((guard_record / "invocation.json").read_bytes())["script_sha256"]
    if sha256(guard.read_bytes()).hexdigest() != original_hash:
        raise SystemExit("R641 guard differs from the retained invocation")
    capture(output / "independent", HERE / "verify.py", HERE, HERE / "runs/independent/stdout")
    capture(output / "r641-guard", guard, HERE, guard_record / "stdout",
            args=("--r640-root", "."))
    capture(output / "physical-window", HERE / "verify.py", HERE,
            HERE / "runs/physical-window/stdout", args=("--require-physical-window",),
            expected_exit=3)
    capture(output / "r635-envelope-bounds", R642 / "inputs/r635/replay/check_bounds.py",
            R642, R642 / "runs/r635-bounds/stdout")
    for name, script, reference in (
        ("r642-envelope", R642 / "certify.py", R642 / "runs/envelope-verified/stdout"),
        ("r643-independent", ENVELOPE / "audit.py", ENVELOPE / "runs/verified/stdout"),
    ):
        if script.read_bytes() != reference.with_name("source.py").read_bytes():
            raise SystemExit(f"{name} source differs from the retained invocation")
        capture(output / name, script, script.parent, reference)


if __name__ == "__main__":
    main()
