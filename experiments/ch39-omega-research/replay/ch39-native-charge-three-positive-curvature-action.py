"""Replay the rational checks for the charge-three positive-action report."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load_source(name, digest):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == digest, name)
    return run_path(str(path))


def check_metric():
    algebra = load_source(
        "ch39-three-family-cartan-native-metric-discriminant.py",
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    )
    metric = tuple(
        tuple(int(i == j) - Fraction(1, 5) for j in range(4))
        for i in range(4)
    )
    require(algebra["determinant"](metric) == Fraction(1, 5), "det G0")
    numerator = algebra["rational_star"](metric)
    require(all(value.denominator == 1 for row in numerator for value in row),
            "integral Hodge numerator")
    require(algebra["multiply"](numerator, numerator) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    ), "Hodge numerator squared")
    require(isqrt(5)**2 < 5 < (isqrt(5) + 1)**2, "5 is nonsquare")


def check_radial_algebra():
    powers = tuple(8 - 4 + 2 * q + r for q, r in (
        (0, 0), (2, 0), (2, 2), (4, 0), (4, 2),
    ))
    require(powers == (4, 8, 10, 12, 14), "Einstein-frame scaling")
    projection = {p: (p - 4) * (p - 12) for p in powers}
    require(tuple(projection.values()) == (0, -16, -12, 0, 20), "projection")
    energy, ym, gradient = Fraction(3), Fraction(5), Fraction(7, 3)
    winding_projection = Fraction(-2)
    threshold = (48 * energy + 16 * ym + 12 * gradient - winding_projection) / 20
    # A finite test jet for U at log(M/M*)=0, with P U = U''.
    winding = (Fraction(0), Fraction(0), winding_projection)
    for offset in (-1, 0, 1):
        terms = {8: ym, 10: gradient, 14: threshold + offset}
        value_gap = energy - sum(terms.values()) - winding[0]
        slope = sum(p * amplitude for p, amplitude in terms.items()) + winding[1]
        terms[4] = (12 * value_gap + slope) / 8
        terms[12] = (-4 * value_gap - slope) / 8
        require(sum(terms.values()) + winding[0] == energy, "target energy")
        require(sum(p * amplitude for p, amplitude in terms.items()) + winding[1] == 0,
                "stationarity")
        hessian = sum(p**2 * amplitude for p, amplitude in terms.items()) + winding[2]
        require(hessian == 20 * offset, "below, at, and above the coefficient threshold")

    pure_threshold = threshold + winding_projection / 20
    third = 280 * pure_threshold - 128 * ym - 120 * gradient
    require(third == 672 * energy + 96 * ym + 48 * gradient > 0,
            "pure power equality has positive cubic")
    return powers, projection


def check_finite_scale():
    prefix = load_source(
        "ch39-periodic-scalars-all-angle-radial.py",
        "737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917",
    )
    prefix["main"]()

    massive_components = sum(n * weak * color for n, weak, color in (
        (10, 2, 3), (9, 1, 3), (9, 1, 3), (15, 2, 1), (9, 1, 1),
    ))
    s = Fraction(10**9, 2 * 10**16)**2
    require(massive_components == 153 and s == Fraction(1, 4 * 10**14),
            "positive-mass column of the fixed field table")
    total_absolute_weight = 160 * (1 + Fraction(1, 2)) + 80 * (1 + Fraction(1, 4))
    lower = 7 * massive_components * s / 3_888_000
    upper = 24 * total_absolute_weight * massive_components * s / (16 * 2 * 3**6)
    require(lower > Fraction("6.8e-19") and upper < Fraction("1.34e-13"),
            "outward rounding of the all-angle radial cost")

    z_max = (Fraction(420, 5) * 10) * s
    prefix_margin = Fraction(58_787_083_193, 10**11)
    cubic_margin = 96 * prefix_margin - total_absolute_weight * (48 * z_max + 8 * z_max**2)
    require(cubic_margin > 56, "strict cubic sign at the curvature equality")
    return lower, upper


def main():
    check_metric()
    powers, projection = check_radial_algebra()
    lower, upper = check_finite_scale()
    print(f"Hodge numerator squared = 5 I; Einstein powers = {powers}")
    print(f"Projection factors = {tuple(projection.values())}; threshold sides verified")
    print(f"Normalized radial cost enclosed by {lower} and {upper}")
    print("Full-circle cubic winding sum at the fixed mass is greater than 56")


if __name__ == "__main__":
    main()
