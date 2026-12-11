#!/usr/bin/env python3
"""Replay the projection measure and the sign of a separated pair."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import isclose, pi
from pathlib import Path


def check_projection_measure():
    # A=2 gives t=eta² and (2/A)^(1/4)=1. Use a polynomial weight
    # in place of the adjoint solution to check both time measures.
    quantum = Fraction(5, 3)
    for eta in map(Fraction, (1, 2, 3, 5)):
        time = eta**2
        scale = 2 * eta
        switch = (time - 1)**2
        weight = -1 / (1 + time**2)
        energy = 1 / (1 + time)
        conformal_source = scale**4 * switch * energy
        proper_measure = 4 / quantum * scale**3 * weight * switch * energy
        assert proper_measure * scale == 4 / quantum * weight * conformal_source
        assert proper_measure <= 0


def simpson_weights(cells):
    return [1] + [4 if index % 2 else 2 for index in range(1, cells)] + [1]


def check_separated_pair():
    # q(z) and q(v) are two reflected nonnegative polynomial bumps.
    # Compute the imaginary ordered covariance before and after
    # transferring the derivatives to the time-separation kernel.
    cells = 256
    width = .25
    step = width / cells
    weights = simpson_weights(cells)

    def profile(start):
        samples = []
        for index in range(cells + 1):
            offset = step * index
            location = start + offset
            polynomial = offset * (width - offset) / width**2
            q = polynomial**4
            derivative = 4 * polynomial**3 * (width - 2 * offset) / width**2
            samples.append((location, q, derivative + q / location, weights[index]))
        return samples

    for left_start, right_start in ((2., 2.4), (3., 3.6), (5., 5.35)):
        left = profile(left_start)
        right = profile(right_start)
        differentiated = 0.
        integrated = 0.
        for z, qz, bz, wz in left:
            for v, qv, bv, wv in right:
                gap = v - z
                assert gap**2 < z * v
                differentiated += wz * wv * bz * bv / gap
                integrated += 2 * wz * wv * qz * qv * (1 / (z * v * gap) - 1 / gap**3)
        factor = (step / (3 * pi))**2
        actual, expected = differentiated * factor, integrated * factor
        assert actual < 0
        assert isclose(actual, expected, rel_tol=3e-7)
        print(f"optical supports at {left_start:g}, {right_start:g}, imaginary part {actual:.9g}")

        # Two different nonzero signed coefficients cannot cancel the
        # variance of a combination with disjoint profile supports.
        weights_squared = (1., 4.)
        variance = step / (3 * pi) * sum(
            coefficient * sum(weight * b**2 for _, _, b, weight in samples)
            for coefficient, samples in zip(weights_squared, (left, right))
        )
        assert variance > 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    inputs = {
        "radiation-retarded-source-weight":
            "5b138e3150bff88ca4652b3e0536604be4dc37df43a5453fd895895ff0e718d8",
        "radiation-window-joint-rate":
            "cc1100e75c64d66314d4064daa2858f45ac6d438fde3ebe5bc1152a4b8458375",
        "radiation-window-sharp-weak-limit":
            "bb5873dd4c199fb42c230486970ae9beba5724d0261af95918e2b661fefabd02",
    }
    for slug, digest in inputs.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_projection_measure()
    check_separated_pair()
    print("Ten projection-measure and separated-window fixtures passed")


if __name__ == "__main__":
    main()
