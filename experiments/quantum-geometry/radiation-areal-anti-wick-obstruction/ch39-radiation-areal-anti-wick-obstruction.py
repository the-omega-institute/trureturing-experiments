"""Exact algebraic and growth checks for the logarithmic areal obstruction."""

import hashlib
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


def verify_sources():
    experiments = Path(__file__).resolve().parent.parent
    sources = {
        "radiation-material-areal-gauge/README.md":
            "638e560f4e3a5b277b7d948f143219550ec039e4392d9a697f05e0bfe954f8d7",
        "radiation-four-standing-positive-form/README.md":
            "4922076974430f303bab54edc51d1befa02a617d8939c535aaad49dbd7dd07e3",
    }
    for name, expected in sources.items():
        assert hashlib.sha256((experiments / name).read_bytes()).hexdigest() == expected, name
    return len(sources)


def verify_canonical_algebra():
    count = 0
    for radius in (Q(1, 3), Q(2), Q(17, 5)):
        for shape in (Q(-4), Q(1, 5), Q(3)):
            W = -radius
            P = radius * shape
            dq, dP = Q(7, 4), Q(-3, 2)
            du = dP / radius - shape * dq
            dW = W * dq
            assert W * du == P * dq - dP
            assert -2 * dW / 3 + W * du == radius * (2 * dq / 3 - du)
            M2, energy, volume = Q(5, 3), Q(11, 7), Q(2, 3)
            trace = W / 2 + 3 * M2 * volume * energy / (2 * W)
            assert (W**2 - 2 * W * trace) / (3 * M2 * volume) + energy == 0
            assert -2 * trace == radius + 3 * M2 * volume * energy / radius
            count += 1
    return count


def verify_constitutive_bound():
    count = 0
    for v in (Q(-99, 100), Q(-1, 2), Q(0), Q(1, 3), Q(99, 100)):
        # Cube E/m0 to eliminate the positive real cube root.
        ratio_cube = (1 + v**2 / 3)**3 / (1 - v**2)
        assert ratio_cube >= 1
        count += 1
    a, M2, mat, D_four_thirds, radius = Q(3, 2), Q(5, 3), Q(4, 7), Q(16), Q(2, 5)
    for height in (Q(1, 8), Q(2), Q(3, 2)):
        exp_shape = height**2
        volume = a**3 * height**3
        rest_energy = mat * D_four_thirds / (a * height)
        assert 3 * M2 * volume * rest_energy / radius == (
            3 * M2 * mat * D_four_thirds * a**2 * exp_shape / radius
        )
        count += 1
    return count


def verify_cone_and_arc():
    # On |x| <= 1/2, cos(x) >= 1 - x^2/2 >= 7/8.
    spatial_lower = 1 - Q(1, 2)**2 / 2
    # Allow a constant and a higher-frequency perturbation, each bounded by r/8.
    assert spatial_lower - Q(1, 8) - Q(1, 8) >= Q(1, 2)
    # Multiplication of (-1+i) by exp(i theta), |theta| <= 1/4,
    # changes each favorable leading component to at least cos(theta)-|sin(theta)|.
    arc_lower = 1 - Q(1, 4)**2 / 2 - Q(1, 4)
    count = 0
    for radius in (16, 32, 64, 128):
        # Affine shifts bounded by one and unit-ball perturbations bounded
        # by one in the profile coefficients leave a uniform positive margin.
        assert radius * arc_lower * spatial_lower - 2 >= Q(radius, 2)
        # With R_* = 1 and component margins r/2, the log symbol integral
        # over a unit-length spatial interval is at least (r/2)e^(r/2)+r/2.
        # Use the fourth Taylor monomial of the exponential, all terms positive.
        exponent_lower = Q(radius, 2)**5 / factorial(4) + Q(radius, 2)
        assert exponent_lower > 4 * radius**2
        # The arc occupies at least 1/16 of the complex circle (pi < 4).
        # At large radii the negative contribution overwhelms the Gaussian bound.
        if radius >= 32:
            assert Q(radius + 1)**2 / 2 - exponent_lower / 32 < 0
        count += 1
    return count


def main():
    print(f"Pinned sources: {verify_sources()}")
    print(f"Canonical and scalar-constraint fixtures: {verify_canonical_algebra()}")
    print(f"Constitutive and volume factor fixtures: {verify_constitutive_bound()}")
    print(f"Cone and complex-circle growth scales: {verify_cone_and_arc()}")
    print("All exact rational checks passed.")


if __name__ == "__main__":
    main()
