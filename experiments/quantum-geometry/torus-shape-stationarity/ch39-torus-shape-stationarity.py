"""Rational Weyl phases and the homogeneous Einstein–æther constraint."""

from fractions import Fraction
from math import prod


def weyl(vector, momentum):
    """Return the new momentum and phase in units of pi."""
    a, b = vector
    return momentum + a, b * (momentum + a / 2)


def check_discrete_shear():
    tau = Fraction(-3, 5)
    endpoint = Fraction(7, 4)
    for iterations in (1, 4, 16, 64, 256):
        a = endpoint / (tau * iterations)
        b = Fraction(0)
        for _ in range(iterations):
            b += tau * a
        assert b == endpoint
        assert abs(a) == abs(endpoint / tau) / iterations


def check_momentum_representation():
    left = (Fraction(2, 3), Fraction(-7, 5))
    right = (Fraction(1, 4), Fraction(3, 2))
    combined = tuple(a + b for a, b in zip(left, right))
    for start in (Fraction(0), Fraction(-2, 7), Fraction(1)):
        middle, right_phase = weyl(right, start)
        momentum, left_phase = weyl(left, middle)
        expected, combined_phase = weyl(combined, start)
        assert momentum == expected
        phase_difference = (left[1] * right[0] - left[0] * right[1]) / 2
        assert right_phase + left_phase - combined_phase == phase_difference
    # The vacuum coefficient is 1 exactly when a maps momentum zero to zero.
    for a, b in (left, right, (Fraction(0), Fraction(2, 7))):
        assert (weyl((a, b), 0)[0] == 0) == (a == 0)


def check_homogeneous_family():
    c2 = Fraction(1, 2)
    exponents = (Fraction(1), Fraction(1, 2), Fraction(-1, 2))
    epsilon = Fraction(1, 5)
    assert sum(exponents) == 1
    assert sum(p**2 for p in exponents) == 1 + c2
    initial_velocity = tuple(epsilon * p for p in exponents)
    for time in (Fraction(-1), Fraction(0), Fraction(1, 3), Fraction(2)):
        volume = 1 + epsilon * time
        metric = tuple(volume**int(2 * p) for p in exponents)
        mixed_curvature = tuple(epsilon * p / volume for p in exponents)
        expansion = sum(mixed_curvature)
        shear_squared = sum((k - expansion / 3)**2 for k in mixed_curvature)
        assert prod(metric) == volume**2
        assert shear_squared == (Fraction(2, 3) + c2) * expansion**2
        assert tuple(volume * k for k in mixed_curvature) == initial_velocity

    bad_velocity = (Fraction(1), Fraction(-1), Fraction(0))
    taub = sum(k**2 for k in bad_velocity) - (1 + c2) * sum(bad_velocity)**2
    assert taub == 2


if __name__ == "__main__":
    check_discrete_shear()
    check_momentum_representation()
    check_homogeneous_family()
    print("Discrete shear, exact Weyl phases and aligned torus-shape constraint verified.")
