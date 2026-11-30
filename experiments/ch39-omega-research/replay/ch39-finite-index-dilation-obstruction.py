"""Reproduce the Chern identities and sharp finite index bound using integers."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import isqrt


INDEX_BOUND = 518


def verify_chern_identities():
    # Coefficients in the formal roots c1, c2, w, y, with c3 = -c1-c2.
    colors = ((1, 0), (0, 1), (-1, -1))
    anticolors = tuple((-c1, -c2) for c1, c2 in colors)
    weights = (
        tuple((c1, c2, w, 1) for (c1, c2), w in product(colors, (-1, 1))),
        ((0, 0, -1, -3), (0, 0, 1, -3)),
        tuple((c1, c2, 0, -4) for c1, c2 in anticolors),
        tuple((c1, c2, 0, 2) for c1, c2 in anticolors),
        ((0, 0, 0, 6),),
    )
    for coefficients, rank in (((0, 0, -1, 1, 1), 1), ((1, -3, -4, 2, 6), 0)):
        assert sum(c * len(row) for c, row in zip(coefficients, weights)) == rank
        for i, j in combinations_with_replacement(range(4), 2):
            assert weighted_square_entry(coefficients, weights, i, j) == 0
    print("Chern identities: quadratic forms vanish, virtual ranks 1 and 0")


def weighted_square_entry(coefficients, weights, i, j):
    return sum(
        coefficient * sum(weight[i] * weight[j] for weight in row)
        for coefficient, row in zip(coefficients, weights)
    )


def core(value):
    for multiplier in (4, 9):
        while value % multiplier == 0:
            value //= multiplier
    return value


def verify_subset_bound():
    block = tuple(n for n in range(1, INDEX_BOUND + 1) if core(n) == 1)
    assert block == (1, 4, 9, 16, 36, 64, 81, 144, 256, 324)
    assert all(n // core(n) in block for n in range(1, INDEX_BOUND + 1))

    maximum_counts = []
    best_ratio = Fraction(0)
    maximizers = []
    core_three_ratio = Fraction(0)
    for size in range(1, len(block) + 1):
        counts = []
        for values in combinations(block, size):
            subset = set(values)
            count = sum(4 * n in subset and 9 * n in subset for n in values)
            counts.append(count)
            ratio = Fraction(count, size)
            if ratio > best_ratio:
                best_ratio, maximizers = ratio, []
            if ratio == best_ratio:
                maximizers.append(values)
            if 3 * values[-1] <= INDEX_BOUND:
                core_three_ratio = max(core_three_ratio, ratio)
        maximum_counts.append(max(counts))

    assert maximum_counts == [0, 0, 1, 1, 2, 3, 3, 4, 5, 5]
    assert best_ratio == Fraction(5, 9)
    assert maximizers == [(1, 4, 9, 16, 36, 64, 81, 144, 324)]
    assert core_three_ratio == Fraction(1, 2)
    print(f"{2 ** len(block) - 1} nonempty subsets. Maxima by size {maximum_counts}")
    print(f"Sharp ratio {best_ratio}, normalized witness {maximizers[0]}")
    print(f"Ratio in the block m=3: {core_three_ratio}")
    return maximizers[0]


def verify_finite_grid_witness(values):
    modulus = 37
    phase_values = {}
    for value in values:
        phase = isqrt(value)
        assert phase * phase == value
        phase_values[phase, 0] = value
        phase_values[-phase % modulus, 0] = value

    nonzero = successful = 0
    for a, b in product(range(modulus), repeat=2):
        value = phase_values.get((a, b), 0)
        if value == 0:
            continue
        nonzero += 1
        double = (2 * a % modulus, 2 * b % modulus)
        triple = (3 * a % modulus, 3 * b % modulus)
        if (
            phase_values.get(double, 0) == 4 * value
            and phase_values.get(triple, 0) == 9 * value
        ):
            successful += 1
    assert (successful, nonzero) == (10, 18)
    print(f"Uniform grid modulo {modulus}: {successful}/{nonzero} nonzero phases pass")


if __name__ == "__main__":
    verify_chern_identities()
    verify_finite_grid_witness(verify_subset_bound())
