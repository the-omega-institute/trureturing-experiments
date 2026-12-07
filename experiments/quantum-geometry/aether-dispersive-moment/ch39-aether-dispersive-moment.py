from fractions import Fraction as Q
from math import isqrt


PRECISION = 10**12
RADIUS_OFFSET = Q(13, 16)
MAX_RADIUS = Q(256)
CELLS_PER_OCTAVE = 256


def root_bounds(value):
    scaled = value.numerator * PRECISION**2 // value.denominator
    lower = isqrt(scaled)
    return Q(lower, PRECISION), Q(lower + 1, PRECISION)


def matter_bounds(radius):
    offset = radius**2 - RADIUS_OFFSET
    gap_low, gap_high = root_bounds(offset**2 + 36)
    center = Q(5, 2) + offset / 2
    energy_heavy = root_bounds(center + gap_low / 4)[0], root_bounds(center + gap_high / 4)[1]
    energy_light = root_bounds(center - gap_high / 4)[0], root_bounds(center - gap_low / 4)[1]
    gap_ratio = sorted((offset / gap_low, offset / gap_high))
    gradient_heavy = Q(1, 2) + gap_ratio[0] / 4, Q(1, 2) + gap_ratio[1] / 4
    gradient_light = Q(1, 2) - gap_ratio[1] / 4, Q(1, 2) - gap_ratio[0] / 4
    return (energy_heavy, energy_light), (gradient_heavy, gradient_light)


def ordered_pair_factor(energies, diagonal_weights, mixed_weight):
    heavy, light = energies
    return (
        diagonal_weights[0] / (heavy**2 * (2 * heavy)**7)
        + diagonal_weights[1] / (light**2 * (2 * light)**7)
        + 2 * mixed_weight / (heavy * light * (heavy + light)**7)
    )


def cell_bounds(left, right, left_modes, right_modes):
    left_energies, left_gradients = left_modes
    right_energies, right_gradients = right_modes
    t_left, t_right = left**2 - RADIUS_OFFSET, right**2 - RADIUS_OFFSET
    gap_square_low = 36 + (0 if t_left <= 0 <= t_right else min(t_left**2, t_right**2))
    gap_square_high = 36 + max(t_left**2, t_right**2)
    # The energies and heavy gradient increase. The light gradient decreases.
    positive_lower = ordered_pair_factor(
        tuple(mode[1] for mode in right_energies),
        (left_gradients[0][0]**2, right_gradients[1][0]**2),
        Q(9, 4) / gap_square_high,
    )
    positive_upper = ordered_pair_factor(
        tuple(mode[0] for mode in left_energies),
        (right_gradients[0][1]**2, left_gradients[1][1]**2),
        Q(9, 4) / gap_square_low,
    )
    width = right - left
    return width * left**6 * positive_lower, width * right**6 * positive_upper


def round_down(value):
    return Q(value.numerator * PRECISION // value.denominator, PRECISION)


def moment_enclosure():
    total_lower = total_upper = Q(0)
    left_modes = matter_bounds(Q(0))
    octave_left, octave_right = Q(0), Q(1)
    while octave_right <= MAX_RADIUS:
        width = (octave_right - octave_left) / CELLS_PER_OCTAVE
        for cell in range(CELLS_PER_OCTAVE):
            left = octave_left + cell * width
            right = left + width
            right_modes = matter_bounds(right)
            lower, upper = cell_bounds(left, right, left_modes, right_modes)
            total_lower += round_down(lower)
            total_upper += round_down(upper) + 1 / Q(PRECISION)
            left_modes = right_modes
        octave_left, octave_right = octave_right, 2 * octave_right
    # Each of the four ordered pairs is at most (9/4) r^-3 for r >= 256.
    tail = Q(9, 2) / MAX_RADIUS**2
    return total_lower / 60, (total_upper + tail) / 60


def format_scaled(value):
    numerator = value * PRECISION
    assert numerator.denominator == 1
    integer, fractional = divmod(numerator.numerator, PRECISION)
    return f"{integer}.{fractional:012d}"


def main():
    lower, upper = moment_enclosure()
    assert 0 < lower < upper
    print("Certified enclosure for a3 π²/κ² at K=0.")
    # Round the printed endpoints outward as well.
    lower_decimal = format_scaled(round_down(lower))
    upper_decimal = format_scaled(round_down(upper) + 1 / Q(PRECISION))
    print(f"{lower_decimal} < a3 π²/κ² < {upper_decimal}")


if __name__ == "__main__":
    main()
