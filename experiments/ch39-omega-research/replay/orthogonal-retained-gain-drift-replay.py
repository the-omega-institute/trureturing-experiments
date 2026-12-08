"""Replay exact moments of the retained-mark calibration with leakage."""

from fractions import Fraction
from itertools import product


SIGNS = (-1, 1)


def reference_resolvent(shots, a, power, scale, final):
    """Sum all surviving reference histories with the given terminal score."""
    matrix = [
        [int(i == j) - row[j] * (1 - a * sign)**power * scale
         for j, sign in enumerate(SIGNS)]
        for i, row in enumerate(shots)
    ]
    (u, v), (w, z) = matrix
    determinant = u * z - v * w
    assert determinant > 0
    return [(z * final[0] - v * final[1]) / determinant,
            (u * final[1] - w * final[0]) / determinant]


def prefix_moments(shots, count):
    """Keep every signed bit whose shot passes the membership test."""
    first = second = [Fraction(0)] * len(SIGNS)
    for _ in range(count):
        first, second = (
            [sum(p * (sign + suffix) for p, sign, suffix in zip(row, SIGNS, first))
             for row in shots],
            [sum(p * (1 + 2 * sign * mean + square)
                 for p, sign, mean, square in zip(row, SIGNS, first, second))
             for row in shots],
        )
    return [value / count for value in first], [value / count**2 for value in second]


cases = 0
for denominator, drift, failure in product((2, 3, 4, 8), (0, 1, -1), (0, 1, 2)):
    q = Fraction(1, denominator)
    a = q / 2
    r = 1 - a * a / 2
    eta = abs(drift) * q / 8
    loss = failure * q * q / 16
    shots = [
        [(1 + y * (q + drift * x * eta)) / 2 * (1 - (loss if x == y else loss / 2))
         for y in SIGNS]
        for x in SIGNS
    ]
    count = denominator**2
    means, squares = prefix_moments(shots, count)
    prefix_error = eta + loss + q * (count - 1) * loss / 2
    assert all(abs(mean - q) <= prefix_error for mean in means)
    first = reference_resolvent(shots, a, 1, 1, means)
    second = reference_resolvent(shots, a, 2, 1 / r, squares)
    assert all(abs(a * value - 1) <= 4 * eta / q + 6 * loss / q**2 for value in first)
    assert all(a**2 / (1 - r) * value <= 32 * ((1 + Fraction(5, 8))**2 + 1)
               for value in second)
    cases += 1

for denominator in (2, 3, 4, 8):
    q = Fraction(1, denominator)
    a = q / 2
    loss = q * q / 16
    row = [(1 + q * y) / 2 * (1 - loss) for y in SIGNS]
    shots = [row, row]
    means, _ = prefix_moments(shots, denominator**2)
    first = reference_resolvent(shots, a, 1, 1, means)
    assert all(1 - a * value >= Fraction(8, 9) * loss / q**2 for value in first)

print(f"PASS: {cases} drift and leakage cases, plus four exact sharpness examples.")
