#!/usr/bin/env python3
"""Verify the displaced oscillator moment comparison in exact arithmetic."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def normal_moments(displacement):
    mean_q = displacement
    mean_q_squared = 1 + displacement**2
    mean_q_cubed = 3 * displacement + displacement**3
    mean_q_fourth = 3 + 6 * displacement**2 + displacement**4
    return mean_q, mean_q_squared, mean_q_cubed, mean_q_fourth


def bivariate_covariance(law, first, second):
    moments = [
        sum(weight * normal_moments(amplitude)[degree] for amplitude, weight in law)
        for degree in range(4)
    ]
    first_linear, first_quadratic = first
    second_linear, second_quadratic = second
    mean_first = first_linear * moments[0] + first_quadratic * moments[1]
    mean_second = second_linear * moments[0] + second_quadratic * moments[1]
    product = (
        first_linear * second_linear * moments[1]
        + (first_linear * second_quadratic + first_quadratic * second_linear) * moments[2]
        + first_quadratic * second_quadratic * moments[3]
    )
    return product - mean_first * mean_second, moments[:2]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-state-momentum": "f66df7896e0c1fb4c33fb3ef23c85679c17a12070376858f3681cb4833a6f297",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    simple = ((-1, Fraction(1, 2)), (1, Fraction(1, 2)))
    for span in (1, 2, 3, 5):
        theta = Fraction(1, span**2)
        rare = ((-span, theta / 2), (span, theta / 2), (0, 1 - theta))
        for first, second in (
            ((0, 1), (0, 1)),
            ((2, -3), (-1, 5)),
            ((7, 0), (1, 2)),
        ):
            reference, reference_moments = bivariate_covariance(simple, first, second)
            observed, observed_moments = bivariate_covariance(rare, first, second)
            assert reference_moments == observed_moments == [0, 2]
            assert observed - reference == first[1] * second[1] * (span**2 - 1)
    print("Twelve exact displacement and connected moment fixtures passed")


if __name__ == "__main__":
    main()
