#!/usr/bin/env python3
"""Replay the resonant material transient and three-dimensional shell threshold."""

from fractions import Fraction as F


def cosine_coefficients(frequency):
    return {frequency: F(1, 2), -frequency: F(1, 2)}


def multiply(left, right):
    result = {}
    for a, coefficient_a in left.items():
        for b, coefficient_b in right.items():
            result[a + b] = result.get(a + b, F(0)) + coefficient_a * coefficient_b
    return result


def check_frozen_resonance():
    # Frozen oscillator control with fixed nonzero source, positive member
    # k=(3N,4N,12N), and F(0)=F'(0)=0. Factor out the radiation normalization
    # and momentum standard deviation. Time phases are exact Laurent modes.
    envelope = {0: F(1), 1: F(-1, 2), -1: F(-1, 2)}
    for scale in (1, 2, 4, 8, 16, 32, 64):
        frequency, horizontal = 13 * scale, 5 * scale
        forced = {0: F(1, frequency**2)}
        forced.update({n: -a / frequency**2 for n, a in cosine_coefficients(frequency).items()})
        positive_creation = {frequency: F(1)}
        pair_product = multiply(multiply(positive_creation, forced), envelope)
        mode_average = horizontal**4 * pair_product.get(0, F(0))
        assert mode_average == -F(horizontal**4, 2 * frequency**2)
        assert mode_average / scale**2 == -F(625, 338)
        quasi_static = multiply(multiply(positive_creation, {0: forced[0]}), envelope)
        assert quasi_static.get(0, F(0)) == 0
    print("Verified the negative mixed constant term on seven frozen oscillator scales.")


def count_shell(radius):
    return (2 * radius + 1)**3 - (2 * radius - 1)**3


def check_shells():
    # Max-norm shell bounds transfer to the Euclidean weights by equivalence
    # of norms. For a fixed open oblique cone use the integer cube [N,2N)^3.
    for s in (0, 7, 8, 9, 10):
        for level in range(8):
            lower = 2**level
            exponent = 5 - s
            lower_weight = min(F(lower)**exponent, F(2 * lower - 1)**exponent)
            upper_weight = max(F(lower)**exponent, F(2 * lower - 1)**exponent)
            cube_sum = sum(
                (3 * (m - lower)**2 + 3 * (m - lower) + 1) * F(m)**exponent
                for m in range(lower, 2 * lower)
            )
            # Number of cube points of max norm m is the difference of
            # the cubes with respective sides m-lower+1 and m-lower.
            assert lower**3 * lower_weight <= cube_sum <= lower**3 * upper_weight
            assert lower**3 * lower_weight >= F(lower)**(8 - s) / 2**abs(exponent)
            assert cube_sum <= F(lower)**(8 - s) * 2**abs(exponent)
            if s == 8:
                assert F(1, 8) <= cube_sum <= 1
        for n in range(1, 16):
            assert count_shell(n) == 24 * n**2 + 2
    print("Verified exact three-dimensional shell bounds below, at, and above s=8.")


if __name__ == "__main__":
    check_frozen_resonance()
    check_shells()
