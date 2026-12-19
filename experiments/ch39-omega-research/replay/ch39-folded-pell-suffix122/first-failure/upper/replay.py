"""Verify the 399 addressed gates with integer and independent decimal bounds."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
BASELINE = ROOT.parent / "approved-122"
PYTHON = [sys.executable, "-EBS"]


def checked_report(source, args, name, pins):
    output = subprocess.check_output(PYTHON + [str(source), *map(str, args)])
    digest = sha256(output).hexdigest()
    if digest != pins[name]:
        raise SystemExit(f"Report digest mismatch for {name}: {digest}")
    print(f"{name} matches {digest}", flush=True)
    return output


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    pins = {}
    for entry in (ROOT / "report-pins.sha256").read_text(encoding="ascii").splitlines():
        digest, name = entry.split("  ", 1)
        pins[name] = digest
    run_path(str(BASELINE / "replay.py"))["verify_inputs"]()
    prefix = ROOT / "witness-prefix.txt"
    with TemporaryDirectory(prefix="pell-122-witness-") as scratch:
        address_report = Path(scratch) / "exact-native-all-frames.json"
        address_report.write_bytes(checked_report(
            ROOT / "exact_native.py", [prefix], address_report.name, pins
        ))
        copyfile(prefix, Path(scratch) / prefix.name)
        for precision, name in (
            (900, "replay-396-data.json"),
            (1050, "replay-396-confirmation.json"),
        ):
            checked_report(ROOT / "replay_396.py", [scratch, "--precision", precision], name, pins)


if __name__ == "__main__":
    main()
