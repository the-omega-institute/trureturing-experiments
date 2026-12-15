"""Capture the independent audit and the original R638 verifier replay."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
inputs = root / "inputs"
old = inputs / "r638/pell-native-shortest"


def capture(script, destination):
    folder = root / destination
    folder.mkdir()
    argv = [sys.executable, "-B", str(script)]
    started = datetime.now(timezone.utc).isoformat()
    (folder / "stdin").write_bytes(b"")
    with (folder / "stdin").open("rb") as stdin, (folder / "stdout").open("wb") as stdout, (folder / "stderr").open("wb") as stderr:
        run = subprocess.run(argv, cwd=root, stdin=stdin, stdout=stdout, stderr=stderr)
    record = {
        "argv": argv, "cwd": str(root), "started_at": started,
        "finished_at": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "script_sha256": sha256(script.read_bytes()).hexdigest(),
        "inputs_manifest_sha256": sha256((inputs / "origins.json").read_bytes()).hexdigest(),
    }
    (folder / "invocation.json").write_text(json.dumps(record, indent=2) + "\n")
    (folder / "exit").write_text(f"{run.returncode}\n")
    run.check_returncode()


capture(root / "audit.py", "replay")
capture(old / "verify.py", "r638-rerun")
assert (root / "r638-rerun/stdout").read_bytes() == (old / "replay-verified/stdout").read_bytes()
