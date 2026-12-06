"""Replay infrared pulse coefficients and radial filter integrals."""

from fractions import Fraction
from math import log, sin


def jump_norm_squared(levels):
    extended = (Fraction(0), *levels, Fraction(0))
    return sum((right - left)**2 for left, right in zip(extended, extended[1:]))


def filters_over_frequency(frequency):
    if frequency == 0:
        return 0.0, 0.0, 0.0
    quarter_sine_fourth = sin(frequency / 4)**4
    return (
        4 * sin(frequency / 2)**2 / frequency,
        16 * quarter_sine_fourth / frequency,
        64 * quarter_sine_fourth / frequency**3,
    )


def radial_integrals(cutoffs):
    totals = [0.0, 0.0, 0.0]
    starting_index = 0
    subdivisions = 64
    step = 1 / subdivisions
    for cutoff in cutoffs:
        final_index = cutoff * subdivisions
        for index in range(starting_index, final_index + 1):
            weight = 1 if index in (starting_index, final_index) else 4 if index % 2 else 2
            values = filters_over_frequency(index * step)
            for column, value in enumerate(values):
                totals[column] += value * weight * step / 3
        yield tuple(totals)
        starting_index = final_index


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    square = jump_norm_squared((Fraction(1),))
    echo = jump_norm_squared((Fraction(1), Fraction(-1)))
    assert (square, echo) == (2, 6)

    cutoffs = (256, 1024, 4096)
    rows = tuple(radial_integrals(cutoffs))
    for cutoff, row in zip(cutoffs, rows):
        print(f"cutoff={cutoff}: square {row[0]:.6f}, echo {row[1]:.6f}, triangle {row[2]:.6f}")
    for column, jump_weight in enumerate((square, echo)):
        increment = rows[-1][column] - rows[-2][column]
        expected = jump_weight * log(cutoffs[-1] / cutoffs[-2])
        assert abs(increment - expected) < 0.01
    assert abs(rows[-1][2] - 4 * log(2)) < 0.00001
    print("Exact jump norms are 2 and 6. The continuous pulse converges to 4 log 2.")


if __name__ == "__main__":
    main()
