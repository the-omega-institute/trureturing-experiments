"""Capture exact replay inputs, source fingerprints, raw streams, and exits."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE.parents[2]
PRIOR = EVIDENCE / "sshx-r634-finite-classification-and-delivery.gOWcakBi" / "c38-uniform-lower"
RANK = EVIDENCE / "sshx-r631-order35-and-depth804.8cU2kBLW" / "alternating-analytic-series" / "PROOF.md"
ARCHIVE = {
    "goal.json": HERE.parents[1] / "goal.json",
    "brief.md": HERE.parent / "brief.md",
    "r634-proof.md": PRIOR / "PROOF.md",
    "r631-rank-proof.md": RANK,
    "r634-coefficients.json": PRIOR / "coefficients.json",
    **{f"r634-{check}-{name}": PRIOR / "replay" / check / name
       for check in ("jets", "bounds") for name in ("invocation.json", "stdin", "stdout", "stderr", "exit")},
    **{name: PRIOR / "replay" / "inputs" / name
       for name in ("order37.py", "order32.py", "native-graph.py", "interval.py", "pinned.lean")},
}


def fingerprint(data):
    return {"bytes": len(data), "sha256": sha256(data).hexdigest()}


def capture(check):
    inputs = HERE / "inputs"
    if not inputs.exists():
        inputs.mkdir()
        for name, source in ARCHIVE.items():
            (inputs / name).write_bytes(source.read_bytes())
    receipts = {}
    for name, source in ARCHIVE.items():
        original = source.read_bytes()
        assert (inputs / name).read_bytes() == original
        receipts[name] = fingerprint(original) | {"origin": str(source)}
    inherited = json.loads((inputs / "r634-jets-invocation.json").read_bytes())
    for name in ("order37.py", "order32.py", "native-graph.py", "interval.py", "pinned.lean"):
        assert fingerprint((inputs / name).read_bytes()) == {
            key: inherited["inputs"][name][key] for key in ("bytes", "sha256")
        }
    for name in ("jets", "bounds"):
        assert (inputs / f"r634-{name}-exit").read_bytes() == b"0\n"
        assert (inputs / f"r634-{name}-stderr").read_bytes() == b""

    output = HERE / check
    output.mkdir()
    script = f"check_{check}.py"
    argv = [sys.executable, "-I", "-B", script]
    if check in ("bounds", "symbolic"):
        prerequisite = HERE / "jets"
        assert (prerequisite / "exit").read_bytes() == b"0\n"
        receipts["jets/stdout"] = fingerprint((prerequisite / "stdout").read_bytes())
    receipt = dict(argv=argv, cwd=str(HERE), python=sys.version, stdin=fingerprint(b""),
                   inputs=receipts, source={name: fingerprint((HERE / name).read_bytes())
                                            for name in ("capture.py", script)})
    (output / "invocation.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    (output / "stdin").write_bytes(b"")
    with (output / "stdin").open("rb") as stdin, (output / "stdout").open("xb") as stdout, (output / "stderr").open("xb") as stderr:
        result = subprocess.run(argv, cwd=HERE, stdin=stdin, stdout=stdout, stderr=stderr)
    (output / "exit").write_text(f"{result.returncode}\n")
    return result.returncode


if __name__ == "__main__":
    name = sys.argv[1]
    assert name in ("jets", "bounds", "symbolic")
    sys.exit(capture(name))
