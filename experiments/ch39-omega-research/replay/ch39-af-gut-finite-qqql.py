"""Exact exterior-algebra replay of the two-slice AF-GUT contact fixture."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt


def orientation(labels):
    return (-1) ** sum(
        first > second
        for index, first in enumerate(labels)
        for second in labels[index + 1 :]
    )


def qqql_coefficients():
    coefficients = defaultdict(int)
    for colors in permutations(range(3)):
        for i, k, alpha, gamma in product(range(2), repeat=4):
            quarks = tuple(zip(colors, (i, 1 - i, k), (alpha, 1 - alpha, gamma)))
            fields = quarks + ((3, 1 - k, 1 - gamma),)
            epsilon = orientation(colors) * (-1) ** (i + k + alpha + gamma)
            coefficients[tuple(sorted(fields))] += epsilon * orientation(fields)
    return coefficients


def integral(terms, insertion=()):
    # Order the sixteen generators as bar(0), psi(1), bar(1), psi(0).
    # Each term represents i * coefficient * monomial. Even terms commute,
    # and each nonconstant monomial squares to zero.
    mask = sum(1 << index for index in insertion)
    polynomial = {(mask, 0): orientation(insertion)}
    for coefficient, labels in terms:
        if coefficient == 0:
            continue
        mask = sum(1 << index for index in labels)
        canonical_coefficient = coefficient * orientation(labels)
        next_polynomial = defaultdict(int, polynomial)
        for (old_mask, power), value in polynomial.items():
            if old_mask & mask:
                continue
            crossings = sum(
                (old_mask >> (index + 1)).bit_count() for index in labels
            )
            key = (old_mask | mask, (power + 1) % 4)
            next_polynomial[key] += (-1) ** crossings * canonical_coefficient * value
        polynomial = next_polynomial
    top = (1 << 16) - 1
    powers = [polynomial.get((top, power), 0) for power in range(4)]
    return powers[0] - powers[2], powers[1] - powers[3]


def main():
    radius_squared = 867
    sites = [
        site
        for site in product(range(isqrt(radius_squared) + 1), repeat=3)
        if sum(x * x for x in site) == radius_squared
    ]
    edges = sum(
        sum((x - y) ** 2 for x, y in zip(a, b)) <= 804
        for a, b in combinations(sites, 2)
    )
    assert (len(sites), edges) == (19, 135)

    hypercharge = sum(
        dimension * Fraction(charge, 6) ** 2
        for dimension, charge in [(6, 1), (3, -4), (3, 2), (2, -3), (1, 6)]
    )
    weak = 4 * Fraction(1, 2)
    color = 4 * Fraction(1, 2)
    assert (hypercharge, weak, color) == (Fraction(10, 3), 2, 2)
    assert weak / (hypercharge + weak) == Fraction(3, 8)

    coefficients = qqql_coefficients()
    selected = ((0, 0, 0), (1, 1, 1), (2, 0, 0), (3, 1, 1))
    contact = coefficients[selected]
    invariant_probe = sum(value * value for value in coefficients.values())
    assert (contact, invariant_probe) == (4, 288)

    temporal = [
        (1, (offset + index, offset + index + 4))
        for offset in (0, 8)
        for index in range(4)
    ]
    probe = (8, 9, 10, 11)
    outputs = []
    for diagonal in ([], [(3, (0, 12)), (-2, (1, 15)), (-2, (3, 13))]):
        for coupling in (0, 1):
            terms = temporal + diagonal + [
                (coupling * contact, (12, 13, 14, 15)),
                (coupling * contact, (3, 2, 1, 0)),
            ]
            partition = integral(terms)
            correlation = integral(terms, probe)
            assert partition == (1, 0)
            assert correlation == (0, 4 * coupling)
            outputs.append((partition, correlation))

    print("shell sites and edges:", (len(sites), edges))
    print("Weyl traces (Y, weak, color):", hypercharge, weak, color)
    print("Z and selected correlator (real, imaginary):", outputs)
    print("full singlet correlator at c6=1:", (0, invariant_probe))


if __name__ == "__main__":
    main()
