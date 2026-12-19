#!/usr/bin/env python3
"""Check the unfiltered carrier scaling using squared rational quantities."""

from fractions import Fraction


def main():
    for sigma in (1, 2, 3):
        previous_ratio = None
        for frequency in (8, 16, 32, 64):
            amplitude = Fraction(1, frequency**sigma)
            potential_sq = amplitude**2 / 2
            unfiltered_ray_sq = potential_sq / frequency
            sharp_power = Fraction(2 * sigma, 2 * sigma + 1)

            # Compare the squared quantities raised to integer powers.
            ratio = unfiltered_ray_sq ** (2 * sigma) / potential_sq ** (2 * sigma + 1)
            assert ratio == 2
            stronger_ratio = unfiltered_ray_sq / potential_sq
            if previous_ratio is not None:
                assert stronger_ratio == previous_ratio / 2
            previous_ratio = stronger_ratio

            nonlinear_pair_bound_sq = amplitude**4 * frequency
            quadratic_potential_bound_sq = Fraction(1, frequency ** (4 * sigma + 4))
            assert nonlinear_pair_bound_sq / unfiltered_ray_sq == Fraction(
                2, frequency ** (2 * sigma - 2)
            )
            assert quadratic_potential_bound_sq < unfiltered_ray_sq

        print(f"H^{sigma}: sharp exponent {sharp_power}; fixed normalized carrier ratio 2.")


if __name__ == "__main__":
    main()
