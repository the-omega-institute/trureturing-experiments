"""Decode an unordered prototile prefix from two Robin endpoint crossing times.

At level j, the possible time is the first frame count at which some
orientation has J(LCM) > j. The certain time uses all orientations.
Each reported time may differ from its own crossing time by one frame.
"""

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

    # Both level-three records admit this report with a two-frame tolerance.
    shared_report = (266311, 266332)
    for _, possible, certain, _ in examples[-2:]:
        assert abs(shared_report[0] - possible) <= 2
        assert abs(shared_report[1] - certain) <= 2


if __name__ == "__main__":
    main()
