#!/usr/bin/env python3
"""Exact checks for phase-grid boundaries and multiplicity-weighted clusters."""

from fractions import Fraction
from itertools import combinations_with_replacement, product


def nearest_integers(value):
    lower = value.numerator // value.denominator
    remainder = value - lower
    midpoint = Fraction(1, 2)
    if remainder < midpoint:
        return (lower,)
    if remainder > midpoint:
        return (lower + 1,)
    return lower, lower + 1


def check_grid_boundaries():
    checked = 0
    for branches in [*range(1, 20), 32, 64, 128, 256, 512, 1024]:
        for left, right, sign in product(range(1, 17), range(1, 17), (-1, 1)):
            before = sign * (Fraction(1, 2) - Fraction(branches * left, 132))
            after = sign * (Fraction(1, 2) + Fraction(branches * right, 132))
            assert abs(before - after) < Fraction(branches, 4)
            for first, second in product(nearest_integers(before), nearest_integers(after)):
                assert (second - first) % (2 * branches)
                if branches >= 2:
                    assert (second - first) % branches
                checked += 1
    return checked


def check_weighted_clusters():
    checked = 0
    for count in range(1, 8):
        for ordinates in combinations_with_replacement(range(13), count):
            for near, far in ((1, 2), (2, 4), (3, 6), (3, 9)):
                if any(near <= b - a <= far
                       for i, a in enumerate(ordinates) for b in ordinates[i + 1:]):
                    continue
                clusters = [[ordinates[0]]]
                for a, b in zip(ordinates, ordinates[1:]):
                    if b - a < near:
                        clusters[-1].append(b)
                    else:
                        assert b - a > far
                        clusters.append([b])
                assert all(cluster[-1] - cluster[0] < near for cluster in clusters)
                ordered_close_pairs = sum(len(cluster) ** 2 for cluster in clusters)
                assert ordered_close_pairs == sum(abs(a - b) < near for a, b in product(ordinates, repeat=2))
                assert count ** 2 <= len(clusters) * ordered_close_pairs
                checked += 1
    return checked


if __name__ == "__main__":
    assert check_grid_boundaries() == 12932
    assert check_weighted_clusters() == 16653
    print("Verified 12932 phase-grid cases and 16653 multiplicity-weighted cluster cases.")
