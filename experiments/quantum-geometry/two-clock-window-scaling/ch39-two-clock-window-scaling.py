#!/usr/bin/env python3
"""Replay the exact Wick moments and the clock-separation scaling."""

from collections import defaultdict
from fractions import Fraction
from math import factorial
from math import log1p
from math import sinh


def complex_product(first, second):
    a, b = first
    c, d = second
    return a * c - b * d, a * d + b * c


def apply_quadratic(vector, shear):
    """Apply X/c in the unnormalized monomial basis."""
    diagonal = shear**2
    create = (-diagonal / 2, -shear)
    annihilate = (create[0], -create[1])
    total = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for level, amplitude in vector.items():
        actions = [(level, (diagonal * level, 0)), (level + 2, create)]
        if level >= 2:
            actions.append((level - 2, tuple(v * level * (level - 1) for v in annihilate)))
        for output, factor in actions:
            real, imaginary = complex_product(amplitude, factor)
            before_real, before_imaginary = total[output]
            total[output] = before_real + real, before_imaginary + imaginary
    return total


def squared_norm(vector):
    return sum(factorial(level) * (real**2 + imaginary**2)
               for level, (real, imaginary) in vector.items())


def test_moments():
    for shear in (Fraction(0), Fraction(1, 7), Fraction(-3, 4), Fraction(2)):
        first = apply_quadratic({0: (Fraction(1), Fraction(0))}, shear)
        second = apply_quadratic(first, shear)
        squared_pairing = shear**2 + shear**4 / 4
        assert squared_norm(first) == 2 * squared_pairing
        assert squared_norm(second) == 28 * squared_pairing**2 + 8 * shear**4 * squared_pairing
    print("Vacuum variance and fourth moment verified using exact occupation amplitudes.")


def test_critical_scale():
    material = Fraction(3, 2)
    shift = Fraction(1, 3)
    density = Fraction(2, 3)
    variance_limit = 4 * material**2 / 5
    fourth_limit = 56 * material**4 / 9
    for square_root in (4, 8, 16, 32):
        cutoff = square_root**2
        separation = Fraction(1, square_root**5)
        variance = Fraction(0)
        fourth = Fraction(0)
        for n in range(1, cutoff + 1):
            weight = n**2 / density
            shear = -density * separation * (material + shift / n**2)
            squared_pairing = shear**2 + shear**4 / 4
            variance += 4 * weight**2 * squared_pairing
            fourth += 2 * weight**4 * (
                28 * squared_pairing**2 + 8 * shear**4 * squared_pairing
            )
        assert abs(variance - variance_limit) < Fraction(20, cutoff)
        assert abs(cutoff * fourth - fourth_limit) < Fraction(240, cutoff)
        print(f"N={cutoff:4d}, critical variance {float(variance):.9f}, "
              f"N times fourth-moment sum {float(cutoff * fourth):.9f}")


def test_overlap():
    time = 0.7
    for cutoff in (64, 256, 1024):
        logs = []
        for exponent in (3, 2.5, 2):
            separation = cutoff**(-exponent)
            log_modulus = 0
            for n in range(1, cutoff + 1):
                weight = n**2
                shear = -separation
                flow = time * weight * shear
                log_modulus -= log1p((1 + shear**2 / 4) * sinh(2 * flow)**2) / 2
            logs.append(log_modulus)
        assert logs[0] > logs[1] > logs[2]
        assert abs(logs[1] + 2 * time**2 / 5) < 2 / cutoff
        print(f"N={cutoff:4d}, log overlap moduli "
              f"{logs[0]:.9f}, {logs[1]:.9f}, {logs[2]:.9f}")


if __name__ == "__main__":
    test_moments()
    test_critical_scale()
    test_overlap()
