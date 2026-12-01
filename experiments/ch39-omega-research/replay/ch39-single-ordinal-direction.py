"""Certify the two endpoint preparations driven by one inverse-square zeta ordinal."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def certify(directory):
    ctx.prec, ctx.cap = 192, 3
    xi = run_path(str(directory / "ch39-six-of-seven-arrival-times.py"))["xi"]
    counting = run_path(str(directory / "ch39-xi-common-ordinal.py"))["counting_terms"]
    centre = xi(arb_series([arb(1) / 2, 1], prec=3))
    mass = centre[2] / centre[0]
    heights = [zero.imag for zero in acb.zeta_zeros(1, 1200)]
    base = arb(1500)
    assert heights[-1] > base
    weights = [1 / (mass * height**2) for height in heights]
    assert weights[0] > arb(".216")
    remaining = [arb(1)]
    for weight in weights:
        remaining.append(remaining[-1] - weight)

    groups = 4 * 72
    for i in range(175, len(weights)):
        assert remaining[i] > groups * weights[i]
    low, lower_error = counting(base)
    high, upper_error = counting(2 * base)
    assert high - low - lower_error - upper_error > 1377 > 4 * groups
    main_derivative = (2 * base / arb.pi()).log() / (2 * arb.pi())
    error_derivative = (2 * arb(".1038") + arb(".2573") / (2 * base).log()
                        + arb(".2573") / base.log()) / base
    assert main_derivative > error_derivative

    tilts = []
    for start, flags, parts, cubic in (
        (111, ("100", "011", "101", "110"), (3, 1, 2, 2), Fraction(-9, 2)),
        (154, ("100", "010", "001", "111"), (9, 9, 9, 5), Fraction(27, 4)),
    ):
        gains = [[3 if bit == "1" else -1 for bit in flag] for flag in flags]
        for i, j in combinations(range(3), 2):
            assert sum(p * u[i] * u[j] for p, u in zip(parts, gains)) == 0
        assert sum(p * prod(u) for p, u in zip(parts, gains)) == sum(parts) * cubic
        endpoint = Fraction(4, 3)**3 * cubic / 24

        active_mass = remaining[start]
        slots = [active_mass * p / (72 * sum(parts)) for p in parts for _ in range(72)]
        for i in range(start, 175):
            # Floating-point ranking only proposes a slot. Arb certifies its strict slack.
            j = max(range(groups), key=lambda j: float(slots[j]))
            assert slots[j] > weights[i]
            slots[j] -= weights[i]
        tilt = active_mass * endpoint.numerator / endpoint.denominator
        tilts.append(tilt)
        print("neutral prefix, active mass and attained tilt",
              start, active_mass.str(16), tilt.str(16))

    assert tilts[0] < arb("-.05634") and tilts[1] > arb(".06968")
    gap = (tilts[1] - tilts[0]) / 384
    assert gap > arb(".00032820")
    print("positive parity probability gap", gap.str(18))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("replay_dir", nargs="?", type=Path, default=Path(__file__).parent,
                        help="directory containing the shared replay modules (default: next to this script)")
    certify(parser.parse_args().replay_dir.resolve())
