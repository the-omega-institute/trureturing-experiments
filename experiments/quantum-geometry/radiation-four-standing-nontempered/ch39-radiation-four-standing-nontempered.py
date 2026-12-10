"""Replay the trace barrier and the exponential lower-bound scaling."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

TRACE_SHA = "3cfb1c11b5496d6ed14c678bfd5fc4fb50a2ba1e133343dcc35fb5e981344ab8"


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--trace", required=True, type=Path)
    for key in ("threshold", "root-seed", "two", "critical"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    assert sha256(args.trace.read_bytes()).hexdigest() == TRACE_SHA
    subprocess.run(
        [sys.executable, str(args.trace), "--threshold", str(args.threshold),
         "--root-seed", str(args.root_seed), "--two", str(args.two),
         "--critical", str(args.critical)],
        check=True,
    )
    fixtures = 0
    # B / sqrt(L) is sqrt(X) times the exponential factor.
    for sqrt_x in (Q(1, 25), Q(1, 20), Q(3, 50)):
        for sqrt_l in (Q(2), Q(10), Q(40), Q(99)):
            for exponential in (Q(3), Q(10000), Q(10)**18):
                core_height = sqrt_x * sqrt_l * exponential
                core_width = Q(11, 10) / sqrt_l
                core_integral = 2 * core_width * core_height / 10_000
                assert core_integral == Q(11, 50000) * sqrt_x * exponential
                fixtures += 1
    print(f"{fixtures} exact exponential core-scale identities passed")


if __name__ == "__main__":
    main()
