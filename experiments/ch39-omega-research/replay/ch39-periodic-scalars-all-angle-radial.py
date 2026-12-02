"""Certify every complete winding-shell prefix, using rational arithmetic."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb

DIAMETER = 12
DEGREE = DIAMETER
SUBDIVISIONS = 5
SCALE = 10**11


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def winding_shells():
    """Bin by 5q_* and by the absolute short-line character."""
    shells = defaultdict(Counter)
    diameters = Counter()
    for first_zero in range(5):
        for before in product(range(1, DIAMETER + 1), repeat=first_zero):
            for after in product(range(DIAMETER + 1), repeat=4 - first_zero):
                winding = (*before, 0, *after)
                diameter = max(winding)
                if diameter == 0:
                    continue
                diameters[diameter] += 1
                # Equivalent to 5*sum(w_i**2) - sum(w_i)**2.
                length = sum(
                    (winding[i] - winding[j])**2
                    for i in range(5) for j in range(i)
                )
                shells[length][abs(winding[2] - winding[3])] += 1
    for diameter in range(1, DIAMETER + 1):
        expected = 20 * diameter**3 + 10 * diameter
        require(diameters[diameter] == expected, f"diameter {diameter} count")
    return shells, sum(diameters.values())


def chebyshev_bernstein():
    """Represent T_k(2t-1) in the degree-DEGREE Bernstein basis on [0,1]."""
    polynomials = [[1], [-1, 2]]
    for degree in range(2, DEGREE + 1):
        previous = polynomials[-1]
        coefficients = [0] * (degree + 1)
        for i, coefficient in enumerate(previous):
            coefficients[i] -= 2 * coefficient
            coefficients[i + 1] += 4 * coefficient
        for i, coefficient in enumerate(polynomials[-2]):
            coefficients[i] -= coefficient
        polynomials.append(coefficients)
    return [
        [
            sum(Fraction(coefficient * comb(i, j), comb(DEGREE, j))
                for j, coefficient in enumerate(power[:i + 1]))
            for i in range(DEGREE + 1)
        ]
        for power in polynomials
    ]


def subdivide(coefficients):
    """de Casteljau subdivision at the midpoint of the current interval."""
    left = [coefficients[0]]
    right = [coefficients[-1]]
    row = coefficients
    while len(row) > 1:
        row = [(a + b) / 2 for a, b in zip(row, row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return left, right[::-1]


def lower_bound(coefficients, depth):
    if depth == 0:
        return min(coefficients)
    left, right = subdivide(coefficients)
    return min(lower_bound(left, depth - 1), lower_bound(right, depth - 1))


def enclosure(value):
    """Enclose a rational between consecutive integers in units of 10^-11."""
    lower = value.numerator * SCALE // value.denominator
    return f"[{lower}, {lower + 1}] * 10^-11"


def main():
    shells, points = winding_shells()
    complete = sorted(length for length in shells if 2 * length < 5 * (DIAMETER + 1)**2)
    require(len(complete) == 126, "complete shell count")
    require(complete[0] == 4, "first shell length")
    require(complete[-1] == 420, "last complete shell length")

    basis = chebyshev_bernstein()
    prefix = [Fraction(0)] * (DEGREE + 1)
    certified = []
    for length in complete:
        for harmonic, count in shells[length].items():
            weight = Fraction(125 * count, length**3)
            prefix = [a + weight * b for a, b in zip(prefix, basis[harmonic])]
        certified.append((lower_bound(prefix, SUBDIVISIONS), length))
    minimum, minimum_shell = min(certified)
    final, _ = certified[-1]

    box_tail = sum(
        Fraction(125 * sum(counts.values()), length**3)
        for length, counts in shells.items()
        if length > complete[-1]
    )
    outside_tail = 8 * (Fraction(10, DIAMETER**2) + Fraction(5, 2 * DIAMETER**4))
    tail = box_tail + outside_tail
    margin = final - tail
    require(minimum_shell == 14, "smallest certified prefix")
    require(minimum > Fraction(54478795486, SCALE), "finite shell prefix lower bound")
    require(final > Fraction(119040518469, SCALE), "final complete shell lower bound")
    require(tail < Fraction(60253435276, SCALE), "absolute tail upper bound")
    require(margin > Fraction(58787083193, SCALE), "all later shell prefixes lower bound")

    print(f"Nonzero representatives of diameter <= {DIAMETER}: {points}")
    print(f"Complete shells: {len(complete)} (5q_* from {complete[0]} to {complete[-1]})")
    print(f"Degree {DEGREE} Bernstein basis on {2**SUBDIVISIONS} dyadic intervals")
    print(f"Minimum finite lower bound (5q_* = {minimum_shell}): {enclosure(minimum)}")
    print(f"Last complete prefix lower bound: {enclosure(final)}")
    print(f"Absolute tail upper bound: {enclosure(tail)}")
    print(f"Lower bound after subtracting the whole tail: {enclosure(margin)}")
    print("Every complete nonempty 5q_* prefix is strictly positive on the full circle.")


if __name__ == "__main__":
    main()
