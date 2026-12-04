from collections import Counter
from fractions import Fraction
from itertools import product


def multiply(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def overlap(q, p):
    return sum(left * right for left, right in zip(q, p))


factors = [tuple(Fraction(value, 2) for value in (1, *address))
           for address in product((-1, 1), repeat=3)]
unit = (1, 0, 0, 0)
preparations = [
    unit, (0, 1, 0, 0), (0, Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
    (Fraction(1, 2),) * 4,
]
unit_overlaps = Counter()
for a, b in product(factors, repeat=2):
    inverse_b = conjugate(b)
    for q in preparations:
        first = multiply(multiply(a, q), inverse_b)
        second = multiply(multiply(a, first), inverse_b)
        assert second == multiply(multiply(conjugate(a), q), b)
        assert multiply(multiply(a, second), inverse_b) == q
        assert overlap(q, first) == overlap(first, second) == overlap(q, second)
        if q == unit:
            unit_overlaps[overlap(q, first)] += 1
assert unit_overlaps == {1: 8, Fraction(1, 2): 24, 0: 24, Fraction(-1, 2): 8}

for deficit in [Fraction(1, 17), Fraction(1, 3), Fraction(2, 3), Fraction(15, 16)]:
    speed_cap = 2 * deficit / (1 + deficit**2)
    threshold = (4 + deficit**2) / (2 * deficit)
    assert 0 < speed_cap < 1 and threshold > 2 / speed_cap
    assert (threshold - deficit)**2 == threshold**2 - 4

print("256 exact native letter/preparation combinations and four speed thresholds passed.")
