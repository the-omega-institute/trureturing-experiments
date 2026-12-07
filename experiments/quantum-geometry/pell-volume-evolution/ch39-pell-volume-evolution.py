"""Exact occupation and resonant-block checks for the Pell volume clock."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def occupation_weight(state):
    return 2 * sum(state[:2]) + sum(state[2:])


def zero_momentum(state):
    tensor_difference = state[0] - state[1]
    return (
        tensor_difference + state[2] - state[3] == 0
        and tensor_difference + state[4] - state[5] == 0
    )


def apply_ladders(state, operations):
    """Return the new occupation and the squared ladder coefficient."""
    occupation = list(state)
    coefficient_squared = 1
    for index, change in operations:
        coefficient_squared *= occupation[index] + (change == 1)
        occupation[index] += change
        if coefficient_squared == 0:
            return None
    return tuple(occupation), coefficient_squared


def test():
    states = {
        state
        for state in product(range(6), repeat=6)
        if 1 <= sum(state) <= 5 and zero_momentum(state)
    }
    assert len(states) == 17
    assert Counter(map(occupation_weight, states)) == {2: 2, 4: 6, 6: 6, 8: 3}

    # Include the compression of each opposite-momentum squeeze pair.
    squeeze_edges = 0
    for state in states:
        for first in (0, 2, 4):
            for change in (-1, 1):
                result = apply_ladders(state, ((first, change), (first + 1, change)))
                if result is not None and result[0] in states:
                    target, _ = result
                    expected_weight_change = 4 * change if first == 0 else 2 * change
                    assert occupation_weight(target) - occupation_weight(state) == expected_weight_change
                    assert sum(target) % 2 == sum(state) % 2
                    squeeze_edges += 1
    assert squeeze_edges > 0

    initial = (1, 1, 0, 0, 0, 0)
    plus_only = (0, 1, 1, 0, 1, 0)
    minus_only = (1, 0, 0, 1, 0, 1)
    both = (0, 0, 1, 1, 1, 1)
    isolated = {(0, 0, 2, 2, 0, 0), (0, 0, 0, 0, 2, 2)}
    weight_four = {state for state in states if occupation_weight(state) == 4}
    assert weight_four == {initial, plus_only, minus_only, both} | isolated

    # Enumerate all normal-ordered cubic ladders for the two Fourier triples.
    # Field Fourier slot k gives annihilation at k or creation at -k.
    adjacency = {state: {} for state in weight_four}
    for state in weight_four:
        for triple in ((0, 3, 5), (1, 2, 4)):
            for signs in product((-1, 1), repeat=3):
                operations = tuple(
                    (index if charge == -1 else index ^ 1, charge)
                    for index, charge in zip(triple, signs)
                )
                result = apply_ladders(state, operations)
                if result is not None and result[0] in weight_four:
                    target, coefficient_squared = result
                    assert sum(target) % 2 != sum(state) % 2
                    assert target not in adjacency[state]
                    adjacency[state][target] = coefficient_squared

    assert adjacency == {
        initial: {plus_only: 1, minus_only: 1},
        plus_only: {initial: 1, both: 1},
        minus_only: {initial: 1, both: 1},
        both: {plus_only: 1, minus_only: 1},
        **{state: {} for state in isolated},
    }

    # Taylor coefficients of exp(-it(σ_x⊗I+I⊗σ_x)) on the initial vector.
    # The signs and factorials come from the exponential Taylor series.
    counts = Counter({initial: 1})
    ordered_states = (initial, plus_only, minus_only, both)
    for degree in range(10):
        predicted = [
            sum(
                comb(degree, left_flips)
                for left_flips in range(degree + 1)
                if left_flips % 2 == left_bit and (degree - left_flips) % 2 == right_bit
            )
            for left_bit, right_bit in ((0, 0), (1, 0), (0, 1), (1, 1))
        ]
        assert [counts[state] for state in ordered_states] == predicted
        next_counts = Counter()
        for state, count in counts.items():
            for target in adjacency[state]:
                next_counts[target] += count
        counts = next_counts

    # Independently calculate the square of the unit edge coefficient.
    # Choosing M_P^2 V_0 = 1 gives b = 1/(18(2/3+c_2)).
    clock_b = 1 / (18 * (F(2, 3) + F(13, 12)))
    limit_squared = F(3, 2) ** 2 / (512 * clock_b)
    assert limit_squared == F(567, 4096)
    x, y = 1, 1
    for _ in range(10):
        x, y = 2 * x + 3 * y, x + 2 * y
        assert x*x - 3*y*y == -2
    assert y == 413403
    exact_edge_squared = (F(3, 2) + F(1, y*y)) ** 2 / (512 * clock_b)
    assert limit_squared < exact_edge_squared < limit_squared * (1 + F(1, 10**10))
    print("17 occupations, squeeze parity, six-state W=4 block and clock coefficient verified.")


if __name__ == "__main__":
    test()
