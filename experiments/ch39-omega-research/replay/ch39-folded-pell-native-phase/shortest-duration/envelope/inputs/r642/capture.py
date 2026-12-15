"""Capture the original input, streams, exit and invocation for a replay."""

from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    name, script, *arguments = sys.argv[1:]
    run = ROOT / "runs" / name
    run.mkdir(parents=True, exist_ok=False)
    source = (ROOT / script).read_bytes()
    (run / "source.py").write_bytes(source)
    (run / "stdin").write_bytes(b"")
    argv = [sys.executable, "-I", "-B", script, *arguments]
    started = datetime.now(timezone.utc)
    with (run / "stdin").open("rb") as stdin, (run / "stdout").open("wb") as stdout, (
        run / "stderr"
    ).open("wb") as stderr:
        result = subprocess.run(argv, cwd=ROOT, stdin=stdin, stdout=stdout, stderr=stderr)
    ended = datetime.now(timezone.utc)
    (run / "exit").write_text(f"{result.returncode}\n")
    invocation = {
        "argv": argv,
        "cwd": str(ROOT),
        "python": sys.version,
        "source_sha256": sha256(source).hexdigest(),
        "inputs_origins_sha256": sha256((ROOT / "inputs/origins.json").read_bytes()).hexdigest(),
        "started_at": started.isoformat(),
        "finished_at": ended.isoformat(),
    }
    (run / "invocation.json").write_text(json.dumps(invocation, indent=2) + "\n")
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
