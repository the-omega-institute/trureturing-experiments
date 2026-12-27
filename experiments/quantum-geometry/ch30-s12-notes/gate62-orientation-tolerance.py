#!/usr/bin/env python3
"""Orientation tolerance of the gate-62 Robin threshold reversal
(section 30.12 of Geometric Intuition for Quantum Computing).

The replay ../replay/robin-gate62-margin-switch.py finds the 180 prefixes of
79 blueprint frames in gates 0 and 21 whose address N, after gate 62, is
divisible by 3^13 7^7, and certifies the least Robin margin R(64N) of each ray.
This program reuses its functions.  For each threshold theta in {6, 31/5} it
sums the vector moments m = int v dOmega of the accepted direction cells
(least margin below theta), normalizes them to u_6 and u_31/5, and checks:
  * 33 and 35 cells are accepted;
  * the angle between u_6 and u_31/5 lies in (0.93225483149, 0.93225483150);
  * for the two preparations with cell Bloch vectors +-(1,-2,0)/3 the two
    differences of click probabilities have opposite signs, and every rotation
    by less than 0.2521548690 radians (more than 14.44 degrees) keeps both signs.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/gate62-orientation-tolerance.py
"""
import sys
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def main():
    replay = run_path(str(Path(__file__).resolve().parents[1] / "replay" / "robin-gate62-margin-switch.py"))
    ctx.prec = 1200
    blueprint = replay["blueprint"]
    depth, gate, modulus = replay["DEPTH"], replay["GATE"], replay["MODULUS"]
    primes = [i for i in range(3, replay["CUTOFF"] + 1, 2)
              if all(i % d for d in range(3, int(i ** 0.5) + 1, 2))]
    masks = sorted(replay["passing_masks"]())
    check("180 passing prefixes", len(masks) == len(set(masks)) == 180)
    thresholds = (arb(6), arb(31) / 5)
    counts = [0, 0]
    sums = [[arb(0)] * 3, [arb(0)] * 3]
    for mask in masks:
        cell, address = blueprint["ROOT"], 1
        for j in reversed(range(depth)):
            digit = 21 * ((mask >> j) & 1)
            cell = blueprint["frame"](cell, digit)
            address = 64 * address + digit
        address = 64 * address + gate
        assert address % modulus == 0
        lo, hi = replay["margin_at_minimum"](address, primes)
        _, moment = blueprint["geometry"]["effect"](blueprint["frame"](cell, gate))
        for i, theta in enumerate(thresholds):
            if hi < theta:
                counts[i] += 1
                sums[i] = [x + y for x, y in zip(sums[i], moment)]
            else:
                assert lo > theta
    check("accepted cells 33 and 35", counts == [33, 35])

    def unit(v):
        length = sum(x * x for x in v).sqrt()
        return [x / length for x in v]

    u0, u1 = unit(sums[0]), unit(sums[1])
    print("     u_6     =", [x.str(9) for x in u0])
    print("     u_31/5  =", [x.str(9) for x in u1])
    alpha = sum(x * y for x, y in zip(u0, u1)).acos()
    print("     angle   =", alpha.str(15))
    check("angle in (0.93225483149, 0.93225483150)",
          arb("0.93225483149") < alpha < arb("0.93225483150"))

    s = unit([arb(1), arb(-2), arb(0)])
    d0 = sum(x * y for x, y in zip(s, u0))
    d1 = sum(x * y for x, y in zip(s, u1))
    check("the two thresholds give click differences of opposite sign", d0 < 0 < d1)
    tolerance = (-d0).asin() if (-d0).asin() < d1.asin() else d1.asin()
    print("     tolerance =", tolerance.str(15), "rad =", (tolerance * 180 / arb.pi()).str(10), "deg")
    check("tolerance rounds to 0.2521548690", abs(tolerance - arb("0.2521548690")) < arb("5e-11"))
    check("tolerance exceeds 14.44 degrees", tolerance > arb("14.44") * arb.pi() / 180)
    check("tolerance is at most half the angle", tolerance <= alpha / 2)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
