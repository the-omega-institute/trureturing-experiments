"""Decode an unordered prototile prefix from two Robin endpoint crossing times.

At level j, the possible time is the first frame count at which some
orientation has J(LCM) > j. The certain time uses all orientations.
Each reported time may differ from its own crossing time by one frame.
"""

from fractions import Fraction
from itertools import product


def scaled_mantissa(level_size, reported_time):
    """Invert the rational approximation to the clock on the grid [1, 2]."""
    scale = 64 * level_size
    lower, upper = scale, 2 * scale
    target = 256 * level_size * scale**2
    offset = (6 * reported_time - 4) * scale
    # Solve (128/63) * level_size / v - (v-1)/6 = time - 1/2.
    # The binary search also clips a root outside [1, 2] to the nearest end.
    while lower < upper:
        middle = (lower + upper) // 2
        if 21 * middle * (middle + offset) < target:
            lower = middle + 1
        else:
            upper = middle
    return lower


def decode(level, possible_time, certain_time):
    """Return the first level unordered slots under the stated timing bound."""
    if any(type(n) is not int or n < 1 for n in (level, possible_time, certain_time)):
        raise ValueError("The level and each frame count must be positive integers")
    size = 64**level
    scale = 64 * size
    larger = scaled_mantissa(size, possible_time)
    smaller = scaled_mantissa(size, certain_time)

    # Undo the address digits (8*i+l, 8*l+i). The unknown row-digit tail
    # is in [0, 1/9]. Subtract its midpoint before rounding to an integer.
    denominator = 63 * 64
    rounding_offset = denominator * 4 // 9
    row_prefix = (8 * smaller - larger - 7 * scale + rounding_offset) // denominator
    column_prefix = (8 * larger - smaller - 7 * scale + rounding_offset) // denominator

    slots = []
    for _ in range(level):
        row_prefix, row = divmod(row_prefix, 64)
        column_prefix, column = divmod(column_prefix, 64)
        if not 0 <= row <= column < 8:
            raise ValueError("Times do not decode to octant pairs")
        slots.append((row, column))
    if row_prefix or column_prefix:
        raise ValueError("Times do not decode to a prefix of the requested length")
    return tuple(reversed(slots))


def limiting_phases(extra_levels, common_slot, exceptional_digits, tail_digits):
    """Clock phases for a shared prefix of (7,7) slots ending in common_slot."""
    row, column = common_slot
    shared_digits = (8 * row + column, 8 * column + row)
    phases = []
    for shared, single, repeated in zip(shared_digits, exceptional_digits, tail_digits):
        deficit = 64 * (63 - shared) + 64 - single - Fraction(repeated, 63)
        phase = Fraction(1, 63) - Fraction(1, 6) + Fraction(32 * 64**extra_levels, 63) * deficit
        phases.append(phase)
    return phases


def verify_clock_spacing():
    """Check the finite period of the sharp integer separation examples."""
    for extra in range(21):
        spacing = Fraction(640 * 64**extra, 189)
        assert spacing % 1 > Fraction(1, 100)
        for row in (0, 1, 3, 4):
            common = (row, row + 1)
            first = limiting_phases(extra, common, (9, 9), (6, 48))
            second = limiting_phases(extra, common, (2, 16), (27, 27))
            assert all(value.denominator > 1 for value in first + second)
            differences = [abs(a // 1 - b // 1) for a, b in zip(first, second)]
            if max(differences) == spacing // 1:
                break
        else:
            raise AssertionError(f"No sharp witness at extra level {extra}")
    print("Sharp integer clock spacing verified in all 21 residue classes")


def main():
    examples = (
        (1, 74, 107, ((1, 6),)),
        (2, 4687, 6800, ((1, 6), (2, 5))),
        (3, 266309, 266334, ((7, 7), (7, 7), (0, 7))),
        (3, 266313, 266331, ((7, 7), (7, 7), (1, 6))),
    )
    for level, possible, certain, expected in examples:
        for first_error, second_error in product((-1, 0, 1), repeat=2):
            assert decode(level, possible + first_error, certain + second_error) == expected
        print(f"Level {level}, possible {possible}, certain {certain}: {expected}")

    verify_clock_spacing()

    # Both level-three records admit this report with a two-frame tolerance.
    shared_report = (266311, 266332)
    for _, possible, certain, _ in examples[-2:]:
        assert abs(shared_report[0] - possible) <= 2
        assert abs(shared_report[1] - certain) <= 2


if __name__ == "__main__":
    main()
