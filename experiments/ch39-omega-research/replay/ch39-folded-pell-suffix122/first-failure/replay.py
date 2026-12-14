"""Run the rooted suffix-122 lower certificate and upper witness offline."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("part", nargs="?", choices=("all", "lower", "upper"), default="all")
    part = parser.parse_args().part
    python = [sys.executable, "-EBS"]

    if part in ("all", "lower"):
        subprocess.run(
            python + [str(ROOT / "approved-122-extension/replay.py"),
                      "--baseline", str(ROOT / "approved-122")],
            check=True,
        )
    if part in ("all", "upper"):
        subprocess.run(python + [str(ROOT / "upper/replay.py")], check=True)


if __name__ == "__main__":
    main()
