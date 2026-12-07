#!/usr/bin/env python3
"""Replay the two clock moment directions and their exact Fourier traces."""

from fractions import Fraction


def moment_weights(c, k):
    """Use the strictly concave test moment curve (t,-t²) at t=1,2,3."""
    first = -(k + 5 * c) / 2
    third = first + c
    middle = -first - third
    return tuple(Fraction(1, 3) + change for change in (first, middle, third))


def test_clock_moments():
    material = (1, 2, 3)
    shift = (-1, -4, -9)
    reference_material = Fraction(sum(material), 3)
    reference_shift = Fraction(sum(shift), 3)
    for root in (16, 32, 64):
        for a, b in ((1, 0), (0, 1), (1, -1), (-2, 3)):
            c = Fraction(a, root**5)
            k = Fraction(b, root)
            weights = moment_weights(c, k)
            assert sum(weights) == 1 and min(weights) > 0
            assert sum(w * value for w, value in zip(weights, material)) - reference_material == c
            assert sum(w * value for w, value in zip(weights, shift)) - reference_shift == k
    print("Positive calibrated clock weights realize the two moments exactly.")


def trace_entry(cutoff, lag):
    material_squared = Fraction(0)
    mixed = Fraction(0)
    shift_squared = Fraction(0)
    for n in range(-cutoff, cutoff + 1):
        m = n - lag
        if n and 0 < abs(m) <= cutoff:
            material = Fraction(abs(n * m), cutoff**2)
            shift = (Fraction(abs(n), abs(m)) + Fraction(abs(m), abs(n))) / 2
            material_squared += material**2
            mixed += material * shift
            shift_squared += shift**2
    return tuple(entry / cutoff for entry in (material_squared, mixed, shift_squared))


def test_covariance():
    limit = (Fraction(2, 5), Fraction(2, 3), Fraction(2))
    aa, ab, bb = (2 * entry for entry in limit)
    assert aa * bb - ab**2 == Fraction(64, 45)
    for lag in (0, 1, -2):
        for cutoff in (16, 64, 256):
            trace = trace_entry(cutoff, lag)
            assert all(abs(value - expected) < Fraction(10, cutoff)
                       for value, expected in zip(trace, limit))
            assert trace[0] * trace[2] > trace[1]**2
        print(f"lag {lag:2d}, N=256, exact trace values converted to "
              f"{tuple(float(value) for value in trace)}")


if __name__ == "__main__":
    test_clock_moments()
    test_covariance()
