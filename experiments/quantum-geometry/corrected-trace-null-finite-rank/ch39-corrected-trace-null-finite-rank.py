"""Replay the logarithmic endpoint profile and a strict fifth-degree jet."""

from fractions import Fraction
from math import factorial


def multiply_series(left, right):
    return [
        sum(left[j] * right[i - j] for j in range(i + 1))
        for i in range(len(left))
    ]


def mass_jets(degree, profile):
    # Use r^2 as the series variable and invert q = 1 + 2 cosh r.
    size = degree + 2
    denominator = [Fraction(3)] + [
        Fraction(2, factorial(2 * j)) for j in range(1, size)
    ]
    inverse = [Fraction(1, 3)]
    for i in range(1, size):
        inverse.append(-sum(denominator[j] * inverse[i - j] for j in range(1, i + 1)) / 3)

    power = multiply_series(inverse, inverse)
    profile_series = [Fraction(0)] * size
    for coefficient in profile:
        power = multiply_series(power, inverse)
        profile_series = [
            total + coefficient * item for total, item in zip(profile_series, power)
        ]
    return [
        4 * profile_series[j] * factorial(2 * j)
        - profile_series[j + 1] * factorial(2 * j + 2)
        for j in range(degree + 1)
    ]


def check_fourier_recurrence(profile):
    # At q = 2(cosh r + c), replace q^-(n+1) by
    # (-1)^n F^(n)(c) / (2^(n+1) n!). The resulting coefficients
    # of F and F' are polynomials in squared frequency of degrees 2 and 1.
    for squared_frequency in (0, 1, 3):
        derivatives = [(1, 0), (0, 1)]
        for n in range(3):
            derivatives.append(tuple(
                Fraction(4, 3) * (
                    Fraction(2 * n + 3, 2) * next_jet
                    + ((n + 1)**2 + squared_frequency) * previous_jet
                )
                for previous_jet, next_jet in zip(derivatives[n], derivatives[n + 1])
            ))
        coefficients = tuple(
            2800 * sum(
                coefficient * derivatives[n][column]
                * Fraction((-1)**n, 2**(n + 1) * factorial(n))
                for n, coefficient in enumerate(profile, start=2)
            )
            for column in range(2)
        )
        assert coefficients == (
            2 * (squared_frequency + 1) * (21 * squared_frequency + 23),
            48 * squared_frequency + 9,
        )


def main():
    # After removal of uv, A = q/3, F = (4q+3)/180, G = (16q+15)/7560.
    f_constant, f_linear = Fraction(3, 180), Fraction(4, 180)
    g_constant, g_linear = Fraction(15, 7560), Fraction(16, 7560)
    profile = (
        Fraction(27, 10) - 81 * (48 * g_linear + 4 * f_linear)
        + 96 * 243 * f_linear**2,
        -81 * (48 * g_constant + 4 * f_constant)
        + 192 * 243 * f_linear * f_constant,
        96 * 243 * f_constant**2,
    )
    assert profile == (Fraction(-423, 350), Fraction(729, 175), Fraction(162, 25))
    check_fourier_recurrence(profile)

    # This ratio has positive diagonal and mixed-derivative coefficients
    # in the stretched coordinates used by the preceding two tests.
    curvature_ratio = Fraction(1, 1000)
    assert Fraction(149, 630) - 28 * curvature_ratio > 0
    assert Fraction(13913, 6300) - Fraction(1988, 5) * curvature_ratio > 0

    polynomial = (-4000, 1200, -500, 85, -10, 1)
    jets = mass_jets(len(polynomial) - 1, profile)
    mass_form = sum(
        left * right * (-1)**b * jets[(a + b) // 2]
        for a, left in enumerate(polynomial)
        for b, right in enumerate(polynomial)
        if (a + b) % 2 == 0
    )
    values = [sum(coef * (-j)**degree for degree, coef in enumerate(polynomial))
              for j in range(5)]
    curvature_form = sum(
        Fraction((j + 2) * (6 - j), 5) * values[j] * values[4 - j]
        for j in range(5)
    )
    value = mass_form - 2 * curvature_ratio * curvature_form
    assert mass_form > 0 and value == Fraction(-5577063344, 118125)
    print(f"Stationary profile coefficients: {', '.join(map(str, profile))}")
    print(f"Fifth-degree jet value divided by I: {value}")


if __name__ == "__main__":
    main()
