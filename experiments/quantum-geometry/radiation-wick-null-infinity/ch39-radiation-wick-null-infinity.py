"""Replay the far-field wave recursion and a compact radial null profile."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, pi, sqrt
from pathlib import Path
import sys


def differentiate(polynomial, axis, order=1):
    return {
        tuple(power - (order if index == axis else 0) for index, power in enumerate(powers)):
        coefficient * factorial(powers[axis]) / factorial(powers[axis] - order)
        for powers, coefficient in polynomial.items() if powers[axis] >= order
    }


def add(first, second, scale=1):
    result = first.copy()
    for powers, coefficient in second.items():
        result[powers] = result.get(powers, 0) + scale * coefficient
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def wave(polynomial, order=1):
    for _ in range(order):
        polynomial = add(differentiate(polynomial, 0, 2), differentiate(polynomial, 1, 2), -1)
    return polynomial


def multiply_time(polynomial):
    return {(t + 1, x): coefficient for (t, x), coefficient in polynomial.items()}


def verify_metric_realization():
    h = {(10, 2): Fraction(1), (7, 5): Fraction(2), (2, 10): Fraction(-3)}
    for order in (2, 3, 4):
        pulse_times_time = add(
            wave(multiply_time(h), order - 1), wave(differentiate(h, 0), order - 2), -2 * order
        )
        assert wave(pulse_times_time) == multiply_time(wave(h, order))
        factors = 1
        for exponent in range(2, order + 2):
            factors *= -2 * (exponent - 1)
        assert factors == (-2)**order * factorial(order)


def time_profile(s, derivative):
    if abs(s) >= 1:
        return 0.0
    # Derivatives of (1-s²)^8 on the compact time support.
    return sum(
        (-1)**j * comb(8, j) * factorial(2*j) / factorial(2*j - derivative) * s**(2*j - derivative)
        for j in range((derivative + 1)//2, 9)
    )


def simpson(function, left, right, panels=96):
    step = (right - left) / panels
    value = function(left) + function(right)
    value += 4 * sum(function(left + j * step) for j in range(1, panels, 2))
    value += 2 * sum(function(left + j * step) for j in range(2, panels, 2))
    return value * step / 3


def radial_source(radius):
    # Radial factor (1-r²)^8 and its three-dimensional Euclidean Laplacian.
    remaining = 1 - radius**2
    return remaining**8, -48 * remaining**7 + 224 * radius**2 * remaining**6


def null_coefficient(v, derivative):
    def sphere(radius):
        angular = simpson(lambda cosine: time_profile(v + radius * cosine - 2, derivative), -1, 1)
        return radius**2 * radial_source(radius)[0] * angular
    return 2 * pi * simpson(sphere, 0, 1)


def far_field(radius, v, apply_wave):
    def sphere(source_radius):
        radial, laplacian = radial_source(source_radius)

        def kernel(cosine):
            distance = sqrt(radius**2 - 2 * radius * source_radius * cosine + source_radius**2)
            delay = (2 * radius * source_radius * cosine - source_radius**2) / (radius + distance)
            s = v + delay - 2
            value, slope = radial * time_profile(s, 0), radial * time_profile(s, 1)
            if apply_wave:
                value = radial * time_profile(s, 2) - laplacian * time_profile(s, 0)
                slope = radial * time_profile(s, 3) - laplacian * time_profile(s, 1)
            return slope / distance**2 + value / distance**3

        return source_radius**2 * simpson(kernel, -1, 1)
    return 2 * pi * simpson(sphere, 0, 1)


def verify_far_field():
    v = 2.15
    for apply_wave in (False, True):
        power = 3 if apply_wave else 2
        expected = -2 * null_coefficient(v, 2) if apply_wave else null_coefficient(v, 1)
        assert abs(expected) > 0.05
        errors = [
            abs(radius**power * far_field(radius, v, apply_wave) - expected) / abs(expected)
            for radius in (8, 16, 32, 64)
        ]
        assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
        assert errors[-1] < 0.012
        print(f"leading power {power}: relative error at radius 64 = {errors[-1]:.6g}")


def main():
    root = Path(__file__).resolve().parent.parent
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "radiation-spatial-conformal-wick" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == "651868452487283c291a4e6d645f2c96d21b44e833bdd9505543d580dee57daf"
    verify_metric_realization()
    verify_far_field()


if __name__ == "__main__":
    main()
