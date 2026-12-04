"""Eliminate the length and reset conditions over all acute sign branches."""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def scan(first, mounting, original_three_arm, first3_choices):
    elimination = run_path(str(Path(__file__).with_name("waist-four-three-elimination.py")))
    equations = elimination["equations"]
    remove = elimination["remove_nonzero_factors"]
    total = 0
    for first3, first4, last3, last4, second4 in product(first3_choices, *((1, -1),)*4):
        signs = iter((first3, first4, last3, 1, last4, -1, 1, second4))
        reset, phase, nonzero = equations(first, mounting, original_three_arm,
                                          lambda expression: next(signs) * expression)
        reset, phase = (remove(poly, nonzero) for poly in (reset, phase))
        result = reset.resultant(phase, "s")
        if not result:
            print("zero resultant for signs", first3, first4, last3, last4, second4, flush=True)
            continue
        _, factors = result.factor()
        linear = [(str(factor), power) for factor, power in factors if factor.degrees() == (1, 0)]
        print(f"{first}, {mounting:+d}, original three-leg arm={original_three_arm}, "
              f"signs {(first3, first4, last3, last4, second4)}, degree {result.degrees()[0]}, "
              f"linear factors {linear}", flush=True)
        total += not linear
    print(f"{total}/{16*len(first3_choices)} branches have a nonzero resultant with no linear factor.",
          flush=True)
    return total


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verified-first", action="store_true",
                        help="reuse the completed + branch on the first case")
    args = parser.parse_args()
    replay = Path(__file__).with_name("waist-four-three-real.py")
    passed = 0
    for index, (first, mounting, original_three_arm, _) in enumerate(run_path(str(replay))["CASES"]):
        first3_choices = (-1,) if not index and args.verified_first else (1, -1)
        passed += scan(first, mounting, original_three_arm, first3_choices)
    expected = 256 - 16*int(args.verified_first)
    assert passed == expected
