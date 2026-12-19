#!/usr/bin/env python3
"""Replay the coefficients of the logarithmic-time integral and proper-time tail."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import exp, isclose
from pathlib import Path


def simpson(function, end, cells=4096):
    step = end / cells
    values = [function(step * index) for index in range(cells + 1)]
    return step * (
        values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    ) / 3


def renewal_kernel(lag):
    return 3 / 8 * (exp(-lag / 4) - exp(-3 * lag / 4))


def check_renewal():
    for through in (1., 3., 9., 12.):
        closed = 3 / 16 * (1 - exp(-through))
        convolved = simpson(
            lambda lag: renewal_kernel(lag) * 3 / 16 * (1 - exp(lag - through)),
            through,
        )
        assert isclose(renewal_kernel(through) + convolved, closed, abs_tol=1e-12)

    for decay in (Fraction(1, 8), Fraction(3, 8), Fraction(3, 4), Fraction(7, 8)):
        exact = Fraction(3, 8) * (1 / (Fraction(5, 4) - decay) - 1 / (Fraction(7, 4) - decay))
        numeric = simpson(lambda lag: renewal_kernel(lag) * exp((float(decay) - 1) * lag),
                          128., 32768)
        assert 0 < exact < 1
        assert isclose(numeric, float(exact), abs_tol=1e-9)

    for power, multiplier in ((Fraction(1, 4), 0), (Fraction(3, 4), 0),
                              (Fraction(7, 4), Fraction(8, 7))):
        assert 1 - Fraction(3, 16) * (1 / power + 1 / (1 - power)) == multiplier


def check_metric_tail():
    conformal_kernel_factor = (1 - Fraction(1, 4)) * (2 - Fraction(1, 4)) / 2
    coefficient = -conformal_kernel_factor * Fraction(8, 7)
    assert coefficient == Fraction(-3, 4)
    # At W=t^-11/4 the missing first moment contributes -2/3
    # and the missing second moment contributes +1 to the metric tail.
    metric_factor = -1 / (Fraction(11, 4) - Fraction(1, 4) - 1) + (
        1 / (Fraction(11, 4) - Fraction(3, 4) - 1)
    )
    assert metric_factor == Fraction(1, 3)
    # Check the constant from the exact main integral for W=t^-2.
    constant = 2 * (1 / (1 - Fraction(3, 4)) - 1 / (1 - Fraction(1, 4)))
    assert constant == Fraction(16, 3)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-retarded-symbol" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "ae5a8fa35ca25b00c56212fdaea61930b70169a81416f04a331d4f9d8df7e899"
    )
    check_renewal()
    check_metric_tail()
    print("Fourteen logarithmic-time and metric-tail checks passed")


if __name__ == "__main__":
    main()
