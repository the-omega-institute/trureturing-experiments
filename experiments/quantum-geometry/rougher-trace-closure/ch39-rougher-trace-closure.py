"""Exact finite controls for the rough trace cutoff and shell estimates."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt


def squared_length(vector):
    return sum(coordinate**2 for coordinate in vector)


def lattice_points(radius):
    for x in range(-radius, radius + 1):
        y_limit = isqrt(radius**2 - x**2)
        for y in range(-y_limit, y_limit + 1):
            z_limit = isqrt(radius**2 - x**2 - y**2)
            for z in range(-z_limit, z_limit + 1):
                yield x, y, z


@cache
def bracket_bounds(squared):
    # A rational enclosure of sqrt(1 + squared), including exact squares.
    denominator = 2**20
    radicand = (1 + squared) * denominator**2
    lower_numerator = isqrt(radicand)
    upper_numerator = lower_numerator + int(lower_numerator**2 < radicand)
    return F(lower_numerator, denominator), F(upper_numerator, denominator)


def cutoff(bracket, radius):
    return max(F(0), min(F(1), 2 - bracket / radius))


def check_cutoff_factor():
    transfers = ((1, 0, 0), (1, -2, 2), (-4, 3, 2), (8, -2, 1))
    points = tuple(lattice_points(5))
    active_near, active_far = 0, 0
    largest_squared = F(0)
    for radius in (1, 2, 3, 5):
        for transfer in transfers:
            length_squared = squared_length(transfer)
            for k in points:
                j = tuple(coordinate - change for coordinate, change in zip(k, transfer))
                k_squared, j_squared = squared_length(k), squared_length(j)
                if k_squared == j_squared:
                    continue
                r_low, r_high = bracket_bounds(k_squared)
                s_low, s_high = bracket_bounds(j_squared)
                difference = max(
                    cutoff(r_low, radius) - cutoff(s_high, radius),
                    cutoff(s_low, radius) - cutoff(r_high, radius),
                )
                if difference == 0:
                    continue
                squared_factor = r_high * s_high * difference**2 / length_squared
                assert squared_factor <= 9
                largest_squared = max(largest_squared, squared_factor)
                if 1 + max(k_squared, j_squared) <= (3 * radius)**2:
                    active_near += 1
                else:
                    assert 1 + min(k_squared, j_squared) < (2 * radius)**2
                    active_far += 1
    assert active_near > 0 and active_far > 0
    print(f"symmetric cutoff factor squared is at most {float(largest_squared):.7g} "
          f"on {active_near} near and {active_far} far active comparisons")


def check_transfer_shells():
    occupation = Counter(map(squared_length, lattice_points(32)))
    for transfer in (0, 1, 2, 4, 8):
        bracket_squared = 1 + transfer**2
        _, transfer_bracket_upper = bracket_bounds(transfer**2)
        boundary = (2 * transfer)**2
        outer_radius = 4 * max(1, transfer)
        far_count = sum(count for squared, count in occupation.items() if squared < boundary)
        far_sum = F(far_count, bracket_squared**2)

        # Sum T^4 / <k>^8 and 1 / <k>^4 over the finite comparable region.
        screened_sum = sum(
            F(count * bracket_squared**2, (1 + squared)**4)
            for squared, count in occupation.items()
            if boundary <= squared <= outer_radius**2
        )
        remainder_sum = sum(
            F(count, (1 + squared)**2)
            for squared, count in occupation.items()
            if boundary <= squared <= outer_radius**2
        )
        assert 0 < screened_sum <= remainder_sum
        assert (far_sum == 0) == (transfer == 0)

        # A shell (a, 2a] has at most (5a)^3 lattice points for a >= 1.
        # Outside the enumerated ball, the two dyadic bounds have ratios 2^-5 and 2^-1.
        screened_tail = F(125 * bracket_squared**2, outer_radius**5) / (1 - F(1, 32))
        remainder_tail = F(125, outer_radius) / (1 - F(1, 2))
        scaled_near = transfer_bracket_upper * (screened_sum + remainder_sum)
        scaled_far = transfer_bracket_upper * far_sum
        scaled_tail = transfer_bracket_upper * (screened_tail + remainder_tail)
        scaled_bound = scaled_near + scaled_far + scaled_tail
        assert scaled_bound < 120
        print(f"|t|={transfer}, finite scaled near={float(scaled_near):.7g}, "
              f"far={float(scaled_far):.7g}, "
              f"scaled upper bound with tail={float(scaled_bound):.7g}")


def check_separated_frequencies():
    # In a diagonal signed-frequency block the Sylvester denominator is nu - omega.
    for large, small in ((16, 2), (64, 3), (256, 4)):
        for left in (large, F(3, 2) * large, -large, -F(3, 2) * large):
            for right in (2 * small, 3 * small, -2 * small, -3 * small):
                ratio = F(right, left)
                assert abs(ratio) <= F(3, 8)
                series = sum(ratio**n for n in range(8)) + ratio**8 / (1 - ratio)
                inverse = -series / left
                assert inverse == F(1, right - left)
                assert abs(inverse) <= F(8, 5 * large)
    print("separated signed frequencies give the exact Neumann inverse and uniform radius bound")


def check_width_exponents():
    # A dyadic shell has r^3 oscillators in this radial power model.
    for exponent in range(1, 9):
        radius = 2**exponent
        count = radius**3
        for regularity in (4, 5):
            width = F(1, radius**regularity)
            weighted_absolute = count * radius * width
            assert weighted_absolute == F(radius)**(4 - regularity)

        # At s=9/2, square radii keep the noninteger power rational.
        square_radius = radius**2
        width = F(1, square_radius**4 * radius)
        assert square_radius**4 * width == F(1, radius)

    # At s=4 a logarithmic factor is represented on dyadic shells by n^-alpha.
    # Compare its first two integer powers on blocks of shell indices.
    for start in (1, 2, 4, 8, 16, 32):
        first_power = sum(F(1, n) for n in range(start, 2 * start))
        second_power = sum(F(1, n**2) for n in range(start, 2 * start))
        assert F(1, 2) < first_power <= 1
        assert 0 < second_power <= F(1, start)
    print("one-derivative Gaussian shell weights are r^(4-s), with the logarithmic endpoint controls")


def check_rough_variance():
    for radius in (16, 64, 256):
        count = radius**3
        delta = F(1, radius)
        # Equal d_j = delta/count attains both finite Jensen powers.
        d = delta / count
        column_squared = radius**4 / d**2
        weighted_column_sum = count * column_squared
        leading_squared = count * column_squared**2
        assert weighted_column_sum == radius**13 / delta**2
        assert leading_squared == weighted_column_sum**2 / count
        assert leading_squared == radius**23 / delta**4
        assert radius**5 / leading_squared == delta**4 / radius**18

        per_block_variance = radius**6 * isqrt(radius)
        zeroth_moment = count * per_block_variance
        second_moment = radius**2 * zeroth_moment
        assert delta**2 * zeroth_moment / radius**10 == delta**2 / isqrt(radius)
        assert delta**2 * second_moment / (radius**11 * isqrt(radius)) == delta**2
    print("rough trace lower power R^23 and both complementary endpoint powers verified")


if __name__ == "__main__":
    check_cutoff_factor()
    check_transfer_shells()
    check_separated_frequencies()
    check_width_exponents()
    check_rough_variance()
