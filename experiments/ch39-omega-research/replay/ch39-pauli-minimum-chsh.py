"""Exact replay of the least optimized spin CHSH value at fixed Pauli marginals."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


CHARACTERS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
AXIS_PAIRS = tuple(combinations(range(3), 2))


def expectations(weights):
    return tuple(sum(sign * weight for sign, weight in zip(column, weights))
                 for column in zip(*CHARACTERS))


def least_correlations(left, right, total):
    values = []
    for x, y in zip(left, right):
        magnitude = max(0, abs(x) + abs(y) - total)
        values.append(-magnitude if x * y < 0 else magnitude)
    return tuple(values)


def spin_chsh_squared(correlation):
    return 4 * max(correlation[i]**2 + correlation[j]**2 for i, j in AXIS_PAIRS)


def simplex_counts(total):
    return tuple((a, b, c, total - a - b - c)
                 for a in range(total + 1)
                 for b in range(total - a + 1)
                 for c in range(total - a - b + 1))


def check_character_intervals():
    checked = 0
    for total in range(1, 13):
        coordinates = tuple(map(expectations, simplex_counts(total)))
        for left, right in product(coordinates, repeat=2):
            candidate = least_correlations(left, right, total)
            assert all(abs(x + y) - total <= z <= total - abs(x - y)
                       for x, y, z in zip(left, right, candidate))
            assert all(total + sum(sign * z for sign, z in zip(vertex, candidate)) >= 0
                       for vertex in CHARACTERS)
        checked += len(coordinates)**2
    assert checked == 523275
    print(f"{checked} ordered pairs satisfy all cuts and the Bell simplex")


def check_examples(reconstruct, marginals):
    examples = (
        ((8, 2, 0, 0), (0, 1, 9, 0), Fraction(4)),
        ((9, 1, 0, 0), (8, 2, 0, 0), Fraction(116, 25)),
        ((24, 2, 2, 2), (27, 1, 1, 1), Fraction(72, 25)),
    )
    for left, right, expected in examples:
        p = tuple(Fraction(x, sum(left)) for x in left)
        r = tuple(Fraction(y, sum(right)) for y in right)
        z = least_correlations(expectations(p), expectations(r), 1)
        q = tuple((1 + sum(sign * value for sign, value in zip(vertex, z))) / 4
                  for vertex in CHARACTERS)
        witness = reconstruct(p, r, q)
        assert all(weight >= 0 for row in witness for weight in row)
        assert marginals(witness) == (p, r, q)
        score = spin_chsh_squared(z)
        assert score == expected and max(q) - Fraction(1, 2) == Fraction(1, 5)
        print("output", " ".join(map(str, q)),
              f"attains CHSH squared {score} with negativity 1/5")


def check_small_table_grids(count_laws):
    checked = 0
    for total in (2, 4, 6):
        for cells in combinations_with_replacement(range(16), total):
            row_column_xor = count_laws(cells)
            left = expectations(row_column_xor[:4])
            right = expectations(row_column_xor[4:8])
            actual = expectations(row_column_xor[8:])
            candidate = least_correlations(left, right, total)
            assert all(abs(c) <= abs(z) for c, z in zip(candidate, actual))
            assert spin_chsh_squared(candidate) <= spin_chsh_squared(actual)
            checked += 1
    assert checked == 58276
    print(f"{checked} independently enumerated joint tables meet the lower bound")


if __name__ == "__main__":
    coupling = run_path(str(Path(__file__).with_name("ch39-pauli-coupling-reconstruct.py")))
    check_character_intervals()
    check_examples(coupling["reconstruct"], coupling["marginals"])
    check_small_table_grids(coupling["count_laws"])
