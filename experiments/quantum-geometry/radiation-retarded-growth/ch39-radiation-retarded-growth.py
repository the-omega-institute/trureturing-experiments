#!/usr/bin/env python3
"""Replay the retarded operator on its asymptotic comparison functions."""

import argparse
from hashlib import sha256
from math import exp, expm1, isclose, log, log1p
from pathlib import Path


def integrate(function, end, cells=16384):
    step = end / cells
    values = [function(index * step) for index in range(cells + 1)]
    return step / 3 * (
        values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    )


def correction(time, growth, constant, adjustment):
    inverse_square = time**-2

    def log_shape(position):
        ratio = 1 - inverse_square * position
        return (
            .5 * log1p(-inverse_square * position)
            + growth * position**2 * inverse_square / 2
            + adjustment * inverse_square * (ratio**-2 - 1)
        )

    # The omitted interval beyond x=64 is exponentially small for k>=1.
    def integrand(position):
        if not position:
            return -inverse_square / 2 + 2 * adjustment * inverse_square**2
        scaled = inverse_square * position
        change = expm1(log_shape(position))
        shape = change + 1
        # Factor the difference (1-scaled)^-4 - 1 to retain its
        # leading small value in ordinary floating-point arithmetic.
        fraction = expm1(-4 * log1p(-scaled))
        kernel = (time**-2) * (1 - scaled)**2 * fraction / 60
        return exp(-growth * position) * (
            change / position
            + constant * position * (change - scaled * shape)
            - kernel * shape
        )

    return integrate(integrand, 64) / inverse_square**2


def check_growth_comparison():
    for growth, constant in ((1., .6), (2., 4.)):
        reference = growth * exp(-constant / growth**2)
        assert isclose(log(reference / growth) + constant / growth**2, 0., abs_tol=1e-14)
        for adjustment in (-1., .5, 1.):
            target = (
                1 / (8 * growth**2) - 3 * constant / (4 * growth**4)
                - 1 / (15 * growth**2) + 2 * adjustment * (1 / growth + 2 * constant / growth**3)
            )
            differences = []
            for time in (16., 24., 48.):
                value = correction(time, growth, constant, adjustment)
                differences.append(abs(value - target))
            assert differences[2] < differences[0] / 4
            assert isclose(value, target, rel_tol=.004, abs_tol=.002)
            print(f"k={growth:g} q={adjustment:+g}, scaled correction={value:.8f}, limit={target:.8f}")


def check_positive_kernel():
    for start in (1., 2., 4.):
        constant = 1 / (15 * start**4)
        for source, time in ((start, 2 * start), (2 * start, 3 * start)):
            primary = constant * time * (1 / source - 1 / time)
            subtraction = (source**-4 - time**-4) / 60
            assert primary > subtraction > 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-linear-retarded-constraint" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "61a48f2fdc0af26e7778e0f8326cb5945cea9400ef549bc613a9f4221ee29897"
    )
    check_growth_comparison()
    check_positive_kernel()
    print("Twenty-four comparison and kernel fixtures passed")


if __name__ == "__main__":
    main()
