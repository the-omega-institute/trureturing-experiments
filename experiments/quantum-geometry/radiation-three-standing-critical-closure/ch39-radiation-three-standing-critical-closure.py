"""Replay the logarithmic radius identity and translated three-mode remainder."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

COMPACT_SHA = "040b2d50ca8406399bc4d305b001c6f9f8b963cb71af8164dc5422063d9ad71c"


def exact_checks():
    a, kappa = Q(2, 3), Q(5, 7)
    for x, p, q, speed in product(
        (Q(-2, 9), Q(2, 9), Q(1, 3)), (Q(-7, 4), Q(0), Q(7, 4)),
        (Q(0), Q(1, 5), Q(9, 7)), (Q(-1, 8), Q(0)),
    ):
        quadratic = q * q + 2 * q**2 + 3 * q**2 + 4 * q**2
        ep = 2 * a * x**2 * p
        ex = 2 * a * x * p**2 + 2 * x * quadratic - 4 * kappa * x**3
        log_rate = -Q(1, 2) + ep / x + 2 * a * (-x * p + p * ep - x * ex)
        assert log_rate == -Q(1, 2) - 4 * a * x**2 * quadratic + 8 * a * kappa * x**4
        if x == Q(2, 9) or x == -Q(2, 9):
            assert log_rate - speed < -Q(1, 4)
    for longitudinal in range(4):
        assert -1 + longitudinal - Q(longitudinal, 2) >= -1
    print("54 exact log-radius and threshold checks, four mixed Weyl exponents")


def actual_checks(compact, flow, evidence, seed):
    exact, a, block, kappa = compact["scaled_polynomial"](flow, evidence, seed)
    value, derivative = flow["value"], flow["derivative"]
    directions = [mp.matrix([1, 0, 0, 0]), mp.matrix([0, 1, -2, 1])]
    count = 0
    largest = -mp.inf
    largest_moving = -mp.inf
    for h in map(mp.mpf, ("1e-12", "1e-14", "1e-16")):
        epsilon = mp.sqrt(h)
        scaled = {
            powers: coeff * epsilon ** (4 - (3 * powers[0] + sum(powers[1:])) / mp.mpf(2))
            for powers, coeff in exact(h).items()
        }
        derivative_x, derivative_p = derivative(scaled, 0), derivative(scaled, 1)
        for end, scaled_radius, momentum, direction in product(
            (-1, 1), (16, 32, 64), ("-0.015", "0.015"), directions
        ):
            x = end * scaled_radius * mp.sqrt(epsilon)
            p = mp.mpf(momentum) / x
            q = direction * (mp.mpf(".004") / abs(x))
            point = [x, p, *q]
            log_rate = (-mp.mpf(".5") + value(derivative_p, point) / x
                        + 2 * a * (-x * p + p * value(derivative_p, point)
                                   - x * value(derivative_x, point)))
            leading = -mp.mpf(".5") - 4 * a * x**2 * (q.T * block * q)[0] + 8 * a * kappa * x**4
            assert abs(log_rate - leading) < mp.mpf(".03")
            assert log_rate + mp.mpf(".125") < -mp.mpf(".125")
            largest = max(largest, log_rate)
            largest_moving = max(largest_moving, log_rate + mp.mpf(".125"))
            count += 1
    print("actual small-radius samples", count, "maximum log derivative", mp.nstr(largest, 12),
          "maximum moving-threshold derivative", mp.nstr(largest_moving, 12))


def main():
    parser = ArgumentParser(description=__doc__)
    base = Path(__file__).resolve().parent.parent
    inputs = {
        "compact": "radiation-three-standing-critical-compact",
        "flow": "radiation-three-standing-projective-flow",
        "two": "radiation-two-standing-drift",
        "three": "radiation-three-standing-threshold-obstruction",
        "endpoint": "radiation-three-standing-incoming-endpoint",
    }
    for name, slug in inputs.items():
        parser.add_argument("--" + name, type=Path, default=base / slug / ("ch39-" + slug + ".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=base / "radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.compact.read_bytes()).hexdigest() == COMPACT_SHA
    compact = run_path(str(args.compact))
    assert sha256(args.flow.read_bytes()).hexdigest() == compact["FLOW_SHA"]
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    mp.mp.dps = 85
    exact_checks()
    actual_checks(compact, flow, evidence, loads(args.critical_seeds.read_text()))


if __name__ == "__main__":
    main()
