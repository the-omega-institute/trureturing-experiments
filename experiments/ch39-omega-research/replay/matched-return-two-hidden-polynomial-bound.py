"""Replay the exact B/F polynomial feasibility test and the certified radius bounds."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def admissible(matrix, horizontal_radius, target):
    """Check whether the projected cube section lies inside the horizontal disk."""
    pivot_count = 0
    for pivot, (a, bx, by) in enumerate(matrix):
        if not a:
            continue
        others = [row for i, row in enumerate(matrix) if i != pivot]
        for signs in product((-1, 1), repeat=len(others)):
            axial, x, y = (
                sum(sign * row[column] for sign, row in zip(signs, others))
                for column in range(3)
            )
            remaining = 1 - target * axial
            if remaining * remaining > target * target * a * a:
                continue
            pivot_count += 1
            horizontal_squared = (target * a * x + remaining * bx) ** 2 + (target * a * y + remaining * by) ** 2
            if horizontal_squared > (horizontal_radius * a) ** 2:
                return False
    assert pivot_count > 0
    return True


def sine_squared(half_angle_tangent):
    tangent_squared = half_angle_tangent * half_angle_tangent
    return 4 * tangent_squared / (1 + tangent_squared) ** 2


def main():
    signed_design = Path(__file__).with_name("matched-return-two-hidden-signed-design.py")
    support = run_path(str(signed_design))
    support["matrix_certificate"]()
    matrix = support["C"]
    longitude_sine_squared = Fraction(405317, 30313442)
    t_low = Fraction(5801079872637440, 10**17)
    t_high = Fraction(5801079872637441, 10**17)
    assert sine_squared(t_low) < longitude_sine_squared < sine_squared(t_high)
    lower = Fraction(1144, 3125)
    checked_radius = 1 + lower * t_low
    assert admissible(matrix, t_low, checked_radius)
    assert not admissible(matrix, t_low, 1 + Fraction(2, 5) * t_low)

    # At least three of the six horizontal coefficient vectors have norm
    # >= t/(2q), so at most three rows contribute negative affine slack.
    assert 4 * t_high < 1
    alpha_high = Fraction(36602540378443865, 10**17)
    assert (1 + 2 * alpha_high) ** 2 > 3
    upper = Fraction(38629361818486820, 10**17)
    # Upper bound function increases with t and alpha for 0 <= r < 1.
    excess = upper - alpha_high - t_high * (1 - upper) * (upper + alpha_high / 2)
    assert excess > 0
    print(f"Verified the B/F cube-section test at r={lower}. Upper coefficient r<{float(upper):.16f}.")


if __name__ == "__main__":
    main()
