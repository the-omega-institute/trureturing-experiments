"""Reproduce the first equal-duration pair in the book's rational octant experiment."""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt


def primitive_pivots(limit):
    """Yield (i, j, k, d) with 0 <= i <= j, k > 0, and least denominator d."""
    for d in range(1, limit + 1):
        for i in range(d):
            remainder = d*d - i*i
            for j in range(i, isqrt(remainder - 1) + 1):
                k_squared = remainder - j*j
                k = isqrt(k_squared)
                if k*k == k_squared and gcd(gcd(i, j), gcd(k, d)) == 1:
                    yield i, j, k, d


def rational_clock(i, j, k, d):
    """Return H = -cos(total angle) when the positive root is rational."""
    # H² + 2xyH - z² = 0 for x=i/d, y=j/d, z=k/d.
    radicand = (i*j)**2 + (k*d)**2
    root = isqrt(radicand)
    if root*root == radicand:
        return Fraction(root - i*j, d*d)
    return None


def fringe(i, j, k, d):
    # The spherical triangle has vertices e1, the pivot and e2.
    tangent = Fraction(k, d + i + j)
    # Matched dynamical phases give sin²(|solid angle|/2) at the dark port.
    return tangent, tangent**2 / (1 + tangent**2)


def check(label, actual, expected):
    if actual != expected:
        raise SystemExit(f"{label}: got {actual}, expected {expected}")


def main():
    groups = defaultdict(list)
    count = 0
    for pivot in primitive_pivots(147):
        count += 1
        clock = rational_clock(*pivot)
        if clock is not None:
            groups[clock].append(pivot)

    rational_count = sum(len(rows) for rows in groups.values())
    coincidences = {clock: rows for clock, rows in groups.items() if len(rows) > 1}
    common = Fraction(1, 9)
    first = (2, 2, 1, 3)
    second = (22, 142, 31, 147)
    check("primitive pivots", count, 2279)
    check("pivots with rational H", rational_count, 85)
    check("all repeated clock values and their pivots", coincidences, {common: [first, second]})

    print(f"Least denominators through 147: {count} pivots, {rational_count} with rational H")
    print(f"Distinct rational H values: {len(groups)}; sole repeated H: {common}")
    for pivot, expected in zip(coincidences[common], [
        (Fraction(1, 7), Fraction(1, 50)),
        (Fraction(31, 311), Fraction(961, 97682)),
    ]):
        tangent, probability = fringe(*pivot)
        check(f"phase and probability for {pivot}", (tangent, probability), expected)
        i, j, k, d = pivot
        print(f"({i},{j},{k})/{d}: tan(|area|/2) = {tangent}, dark port = {probability}")


if __name__ == "__main__":
    main()
