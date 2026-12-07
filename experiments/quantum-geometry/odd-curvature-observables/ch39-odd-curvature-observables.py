#!/usr/bin/env python3
"""Replay the weighted pair commutator and shell estimates."""

from fractions import Fraction as F
from itertools import product
from math import factorial


# In the unnormalized polynomial realization, x^j y^l has norm squared j! l!.
WEIGHTS = (F(1), F(3))
PAIR = ((F(2, 5), F(-1, 3)), (F(-1, 3), F(3, 7)))
NUMBER = ((F(5, 2), F(-2, 7)), (F(-2, 7), F(-1, 3)))


def add_term(out, mode, value):
    out[mode] = out.get(mode, F(0)) + value


def energy(state):
    return {
        mode: value * (1 + sum(n * a for n, a in zip(mode, WEIGHTS)))
        for mode, value in state.items()
    }


def pair_creation(state, matrix):
    out = {}
    for mode, value in state.items():
        for i, j in product(range(2), repeat=2):
            target = tuple(n + (p == i) + (p == j) for p, n in enumerate(mode))
            add_term(out, target, matrix[i][j] * value)
    return out


def number_preserving(state):
    out = {}
    for mode, value in state.items():
        for i, j in product(range(2), repeat=2):
            if mode[j]:
                target = tuple(n + (p == i) - (p == j) for p, n in enumerate(mode))
                add_term(out, target, NUMBER[i][j] * mode[j] * value)
    return out


def norm_squared(state):
    return sum(value**2 * factorial(i) * factorial(j) for (i, j), value in state.items())


def check_fock_weights():
    weighted_pair = tuple(
        tuple((WEIGHTS[i] + WEIGHTS[j]) * PAIR[i][j] for j in range(2))
        for i in range(2)
    )
    for n0, n1 in product(range(6), repeat=2):
        fixture = {(n0, n1): F(2, 5), (n0 + 1, n1): F(7, 11), (n0, n1 + 1): F(-3, 8)}
        first = energy(pair_creation(fixture, PAIR))
        second = pair_creation(energy(fixture), PAIR)
        assert first.keys() == second.keys()
        commutator = {mode: first[mode] - second[mode] for mode in first}
        assert commutator == pair_creation(fixture, weighted_pair)
        assert norm_squared(number_preserving(fixture)) <= 9 * norm_squared(energy(fixture))
    print("Verified 36 exact finite-Fock fixtures for the weighted pair and number terms.")


def check_shells():
    # Four integrations and both types of source decay are squared after
    # the single energy weight. At infinity their diagonal exponents are:
    exponents = {"radiation": 4, "radiation_error": 6, "mixed": 5, "material": 14}
    for exponent in exponents.values():
        for level in range(8):
            lower = 2**level
            weight = sum(F(8 * n, n**exponent) for n in range(lower, 2 * lower))
            assert weight <= 12 * F(lower)**(2 - exponent)
        assert exponent > 2
    # Each one-particle frequency is 1-Lipschitz in the spatial momentum:
    # (sqrt(1+|k|²)-sqrt(1+|l|²))² ≤ |k-l|².  Square the equivalent
    # radical comparison when its left side is nonnegative.
    modes = list(product(range(-2, 3), repeat=2))
    for k, l in product(modes, repeat=2):
        a_squared = 1 + sum(component**2 for component in k)
        b_squared = 1 + sum(component**2 for component in l)
        difference_squared = sum((x - y)**2 for x, y in zip(k, l))
        left = max(0, a_squared + b_squared - difference_squared)
        assert left**2 <= 4 * a_squared * b_squared
    print("Verified exact weighted dyadic bounds and the commutator frequency inequality.")


if __name__ == "__main__":
    check_fock_weights()
    check_shells()
