"""Exact first-order reset constraints for two positive four-edge mountings."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx


def check_case(model, order, second_control, expected):
    prime = 23
    modulus = prime**2
    ring = fmpq_mpoly_ctx.get(("tau", "t", "s"), "lex")
    tau, t, s = ring.gens()
    start, end, lines = model["geometry"](order, 1, model["exact"])
    left, right = (model["arm"](start, end, line, angle, tau)
                   for line, angle in zip(lines, (t, s), strict=True))
    controls = 3, 6, second_control

    def reduce(value):
        return int(value.numerator) * pow(int(value.denominator), -1, modulus) % modulus

    for arm in (left, right):
        assert all(int(value.denominator) % prime for polynomial in arm[-2:]
                   for value in polynomial.to_dict().values())
        assert reduce(arm[-1](*controls)) % prime

    def reset_difference(values):
        left_reset = left[-2](*values) / left[-1](*values)
        right_reset = right[-2](*values) / right[-1](*values)
        return reduce(left_reset - right_reset)

    baseline = reset_difference(controls)
    differences = []
    for position in range(3):
        probe = list(controls)
        probe[position] += prime
        differences.append((reset_difference(probe) - baseline) % modulus)
    assert all(value % prime == 0 for value in (baseline, *differences))
    observed = tuple(5*(value//prime) % prime for value in (baseline, *differences))
    assert observed == expected
    assert baseline
    print(f"{order}, +1: controls {controls}, reset coefficients {observed} modulo 23.")


if __name__ == "__main__":
    helper = Path(__file__).with_name("waist-four-four-equal-first-elimination.py")
    source = run_path(str(helper))
    check_case(source, Q(3, 14), 9, (12, 8, 17, 18))
    check_case(source, Q(1, 3), 14, (22, 8, 17, 5))
