"""Enclose the closest two calibrated readings by exact rational interval arithmetic."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product


def log_range(p):
    with localcontext() as ctx:
        ctx.prec = 70
        nearest = Decimal(p).ln()
        return Fraction(nearest.next_minus()), Fraction(nearest.next_plus())


def separation(cutoff):
    primes = [p for p in (3, 5, 7, 11, 13, 17) if p < cutoff]
    bounds = []
    for p in primes:
        weight = 2 * (Fraction(1, p) - Fraction(1, cutoff))
        bounds.append(tuple(weight*z for z in log_range(p)))
    best = []
    for diff in product((-1,0,1), repeat=len(primes)):
        first = next((d for d in diff if d), 0)
        if first != 1:
            continue
        low = sum(d * pair[0 if d > 0 else 1] for d, pair in zip(diff,bounds))
        high = sum(d * pair[1 if d > 0 else 0] for d, pair in zip(diff,bounds))
        assert low > 0 or high < 0
        if high < 0:
            low, high = -high, -low
        best.append((low/2, high/2, diff))
    best.sort()
    low, high, mask = best[0]
    assert high < best[1][0]
    return low, high, mask


def main():
    for x, expected, lower, upper in (
        (14, (1,-1,-1,1,1), "0.00261585012691", "0.00261585012692"),
        (18, (0,1,-1,0,-1,-1), "0.00147215696903", "0.00147215696904"),
    ):
        low, high, mask = separation(x)
        assert mask == expected and Fraction(lower) < low <= high < Fraction(upper)
        print(x, lower, upper, mask)


if __name__ == "__main__":
    main()
