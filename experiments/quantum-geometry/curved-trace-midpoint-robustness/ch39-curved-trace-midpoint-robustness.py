#!/usr/bin/env python3
"""Check the rest-row shift and the compensating grid moment."""

from fractions import Fraction


def main():
    strength = Fraction(12, 7)
    shift = Fraction(1, 200)
    first_moment = Fraction(1, 5)
    grid_moment = Fraction(7, 13)
    multiplier = 1 + shift * first_moment / grid_moment
    assert -shift * first_moment + multiplier * grid_moment == grid_moment

    radius = strength / 4
    rest_plus = -shift - radius
    rest_minus = -shift + radius
    rest_difference = rest_plus**2 - rest_minus**2
    assert rest_difference == strength * shift > 0

    # Model the two-order variance expansion at a fixed negative witness.
    subleading = Fraction(-7, 3)
    finite_time = 80
    transition_shift = -subleading / (strength * finite_time**2)
    retained_shift = transition_shift / 2
    finite_value = strength * retained_shift + subleading / finite_time**2
    later_value = strength * retained_shift + subleading / (2 * finite_time)**2
    assert finite_value < 0 < later_value
    print(f"rest difference {rest_difference}, compensated grid ratio {multiplier}")
    print(f"two-term fixture at fixed and doubled time: {finite_value}, {later_value}")


if __name__ == "__main__":
    main()
