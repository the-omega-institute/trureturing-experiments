#!/usr/bin/env python3
"""Verify exact centered overlap and signed pair restrictions on rational test data."""
from fractions import Fraction
from itertools import combinations, product
from math import prod


PAIRS = tuple(combinations(range(4), 2))


def overlap(members, lower, upper, ratio):
    return max(0, min(upper, min(members))-max(lower, max(members)/ratio))


def tuple_sum(weights, lower, upper, ratio, near_gap=None):
    total = Fraction(0)
    for members in product(weights, repeat=4):
        if near_gap is not None and not any(abs(members[i]-members[j]) <= near_gap for i, j in PAIRS):
            continue
        total += prod(weights[integer] for integer in members)*overlap(members, lower, upper, ratio)
    return total


def near_by_inclusion_exclusion(active, near_gap):
    total = Fraction(0)
    for count in range(1, len(PAIRS)+1):
        for edges in combinations(PAIRS, count):
            value = sum(prod(active[integer] for integer in members)
                        for members in product(active, repeat=4)
                        if all(abs(members[i]-members[j]) <= near_gap for i, j in edges))
            total += (-1)**(count+1)*value
    return total


def step_integral(weights, lower, upper, ratio, near_gap=None):
    breaks = {lower, upper}
    for integer in weights:
        breaks.update(point for point in (integer, integer/ratio) if lower < point < upper)
    ordered = sorted(breaks)
    total = Fraction(0)
    for start, finish in zip(ordered, ordered[1:]):
        x = (start+finish)/2
        active = {integer: weight for integer, weight in weights.items() if x < integer <= ratio*x}
        value = sum(active.values())**4 if near_gap is None else near_by_inclusion_exclusion(active, near_gap)
        total += (finish-start)*value
    return total


def main():
    weights = dict(zip(map(Fraction, (2, 3, 4, 5, 7)), (Fraction(1, 2), -2, -1, 3, -1)))
    for ratio in (Fraction(1), Fraction(11, 10), Fraction(3, 2), Fraction(2)):
        for lower, upper in ((Fraction(1), Fraction(6)), (Fraction(2), Fraction(4))):
            for gap in (None, 0, 1, 2):
                first = tuple_sum(weights, lower, upper, ratio, gap)
                shifted = ratio*tuple_sum(weights, lower/ratio, upper/ratio, ratio, gap)
                assert first == step_integral(weights, lower, upper, ratio, gap)
                assert shifted == ratio*step_integral(weights, lower/ratio, upper/ratio, ratio, gap)
    print('Exact overlap agrees with the two window integrals and signed pair inclusion-exclusion.')


if __name__ == '__main__':
    main()
