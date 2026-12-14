"""Verify the pinned repository inputs and compare the five replay outputs byte for byte."""
from hashlib import sha1, sha256
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
REPOSITORY = ROOT.parents[5]
REACHABLE = ROOT.parents[1]
MERGE = "195717e155f4abaa7c856dcc9f7b1692f47f3f7d"


def verify_inputs():
    commit, *entries = (ROOT / "MERGED-BLOBS").read_text(encoding="ascii").splitlines()
    if commit != MERGE:
        raise SystemExit("Unexpected merge commit")
    for entry in entries:
        blob, name = entry.split("  ", 1)
        content = (REPOSITORY / name).read_bytes()
        header = f"blob {len(content)}\0".encode("ascii")
        if sha1(header + content).hexdigest() != blob:
            raise SystemExit(f"Merged Git blob mismatch for {name}")


def compare(command, receipt):
    output = subprocess.check_output(command, cwd=ROOT)
    expected = (ROOT / "expected" / receipt).read_bytes()
    if output != expected:
        sys.stderr.buffer.write(output)
        raise SystemExit(f"Exact stdout mismatch for expected/{receipt}")
    print(f"{receipt} matches {sha256(output).hexdigest()}", flush=True)


def main():
    verify_inputs()
    python = [sys.executable, "-EBS"]
    compare(python + [str(REACHABLE / "replay_native.py")], "reachable-native.txt")
    compare(python + [str(REACHABLE / "certify_reachable.py")], "reachable-interval.txt")
    compare(python + ["certify_extension.py"], "extension-replay.txt")
    with TemporaryDirectory(prefix="pell-122-") as scratch:
        binary = Path(scratch) / "certify-nonbare31"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-fsanitize=undefined",
             "-fno-sanitize-recover=undefined", "certify_nonbare31.cpp", "-o", str(binary)],
            cwd=ROOT, env={**os.environ, "TMPDIR": scratch}, check=True,
        )
        compare([str(binary), "8192037"], "nonbare31-cpp-replay.txt")


if __name__ == "__main__":
    main()
