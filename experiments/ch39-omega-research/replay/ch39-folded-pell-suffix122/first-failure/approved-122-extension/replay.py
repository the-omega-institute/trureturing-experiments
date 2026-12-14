"""Replay the approved increment and optionally the pinned baseline."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
ORIGINAL = ROOT / "original"
PYTHON = [sys.executable, "-EBS"]


def verify_inputs(directory):
    for line in (directory / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        checksum, name = line.split("  ", 1)
        if sha256((directory / name).read_bytes()).hexdigest() != checksum:
            raise SystemExit(f"SHA-256 mismatch for {directory / name}")


def compare(command, receipt):
    output = subprocess.check_output(command, cwd=ORIGINAL)
    if output != (ORIGINAL / receipt).read_bytes():
        sys.stderr.buffer.write(output)
        raise SystemExit(f"Exact stdout mismatch for original/{receipt}")
    print(f"original/{receipt} matches {sha256(output).hexdigest()}", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="path to r544's approved-122 directory")
    baseline = parser.parse_args().baseline

    verify_inputs(ROOT)
    with TemporaryDirectory(prefix="pell-122-increment-") as scratch:
        binary = Path(scratch) / "certify-centered"
        for flags, receipt in (
            ([], "increment-replay.txt"),
            (["-fsanitize=undefined", "-fno-sanitize-recover=undefined"],
             "increment-ubsan-replay.txt"),
        ):
            subprocess.run(
                ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", *flags,
                 "certify_centered.cpp", "-o", str(binary)],
                cwd=ORIGINAL, env={**os.environ, "TMPDIR": scratch}, check=True,
            )
            compare([str(binary), "819203862"], receipt)
    compare(PYTHON + ["check_prior_obstruction.py"], "prior-obstruction.json")

    if baseline is not None:
        baseline = baseline.resolve()
        subprocess.run(PYTHON + [str(baseline / "replay.py")], cwd=baseline, check=True)


if __name__ == "__main__":
    main()
