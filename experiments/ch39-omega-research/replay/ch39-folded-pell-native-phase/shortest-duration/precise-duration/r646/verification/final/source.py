"""Verify proof links and the exact run receipts without opening runner logs."""
from hashlib import sha256
from pathlib import Path
import json
import re

root = Path(__file__).resolve().parent
runs = root / "runs"
inputs = root / "inputs/r645/runs/certificate"

for run in sorted(runs.iterdir()):
    receipt = json.loads((run / "invocation.json").read_bytes())
    assert (run / "exit").read_bytes() == b"0\n", run
    assert (run / "stderr").read_bytes() == b"", run
    assert (run / "stdin").read_bytes() == b"", run
    assert sha256((run / "source.py").read_bytes()).hexdigest() == receipt["source_sha256"]
for filename in ("stdin", "stdout", "stderr", "exit", "source.py"):
    assert (runs / "r645-replay" / filename).read_bytes() == (inputs / filename).read_bytes()
    assert (runs / "certificate-final" / filename).read_bytes() == (
        runs / "certificate-repeat" / filename
    ).read_bytes()
for link in re.findall(r"\[[^\]\n]+\]\(([^)\n]+)\)", (root / "PROOF.md").read_text()):
    assert (root / link.split("#", 1)[0]).exists(), link
for record in (root / "evidence.sha256").read_text().splitlines():
    digest, name = record.split("  ", 1)
    assert sha256((root / name).read_bytes()).hexdigest() == digest, name
print("R645 bytes, new certificate repeat, run receipts, proof links and evidence hashes verified.")
