#!/usr/bin/env python3
"""Replay the integer certificates for six registered rotation traces."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod


NATIVE = tuple(
    tuple(int(i == axis) for i in range(4)) for axis in range(4)
) + tuple((1, *signs) for signs in product((-1, 1), repeat=3))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def determinant3(rows):
    a, b, c = rows
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def normal(rows):
    return tuple(
        (-1)**column * determinant3(
            tuple(row[:column] + row[column + 1:] for row in rows)
        )
        for column in range(4)
    )


def multiply(left, right):
    a, b, c, d = left
    w, x, y, z = right
    return (
        a*w - b*x - c*y - d*z,
        a*x + b*w + c*z - d*y,
        a*y - b*z + c*w + d*x,
        a*z + b*y - c*x + d*w,
    )


def check_six(references):
    determinants = [dot(normal(rows[:3]), rows[3]) for rows in combinations(references, 4)]
    assert len(determinants) == 15 and all(determinants)

    products = []
    for tail in combinations(range(1, 6), 2):
        first = (0, *tail)
        second = tuple(i for i in range(6) if i not in first)
        products.append(dot(
            normal(tuple(references[i] for i in first)),
            normal(tuple(references[i] for i in second)),
        ))
    assert len(products) == 10 and all(products)
    return determinants, products


def replay():
    gi = (-7, 24, 0, 0)
    gj = (-7, 0, 24, 0)
    gk = (-7, 0, 0, 24)
    references = (
        (1, 0, 0, 0), (0, 1, 0, 0), (1, -1, -1, 1), (1, -1, 1, 1),
        multiply(gi, gj), multiply(gi, gk),
    )
    assert references[-2:] == ((49, -168, -168, 576), (49, -168, -576, -168))
    determinants, products = check_six(references)
    print("Nonzero four-row determinants:", determinants)
    print("Nonzero complementary triple normal products:", products)

    dependent = 0
    orthogonal = 0
    for rays in combinations(NATIVE, 5):
        if any(dot(normal(rows[:3]), rows[3]) == 0 for rows in combinations(rays, 4)):
            dependent += 1
            continue
        for first in combinations(range(5), 3):
            second = tuple(rays[i] for i in range(5) if i not in first)
            first_normal = normal(tuple(rays[i] for i in first))
            if not any(normal((*second, first_normal))):
                orthogonal += 1
                break
        else:
            raise AssertionError(f"No obstruction for native subset {rays}")

    assert dependent + orthogonal == 792
    print("Five-native subsets with a dependent four-set:", dependent)
    print("Remaining five-native subsets with an orthogonal split:", orthogonal)
    return references


def primitive_word(word):
    coordinates = {
        axis: tuple(int(i == axis) for i in range(3))
        for axis in range(3)
    }
    value = (1, 0, 0, 0)
    for sign, axis in word:
        signed_letter = (-7, *(sign * 24 * entry for entry in coordinates[axis]))
        value = multiply(value, signed_letter)
    divisor = gcd(*value)
    sign = 1 if value[0] > 0 else -1
    return tuple(sign * entry // divisor for entry in value)


def replay_corruption():
    words = (
        ((-1, 0), (-1, 1)),
        ((-1, 0), (-1, 2)),
        ((-1, 0), (+1, 1), (-1, 2)),
        ((-1, 2), (-1, 0), (+1, 2)),
    )
    connectors = tuple(map(primitive_word, words))
    assert connectors == (
        (49, 168, 168, 576), (49, 168, -576, 168),
        (14167, -2856, -5208, -2856), (4375, -12648, 8064, 0),
    )
    references = (
        (1, 0, 0, 0), (0, 1, 0, 0),
        (1, -1, -1, 1), (1, -1, 1, 1),
        *connectors,
    )
    checked = 0
    for subset in combinations(references, 6):
        check_six(subset)
        checked += 1
    assert checked == 28
    print("Six-reference subsets surviving one arbitrary corrupted report:", checked)
    return references


def normalized_margins(references):
    def length(vector):
        squared_norm = dot(vector, vector)
        norm = isqrt(squared_norm)
        assert norm ** 2 == squared_norm
        return norm

    determinant_margin = min(
        Fraction(abs(dot(normal(rows[:3]), rows[3])), prod(map(length, rows)))
        for rows in combinations(references, 4)
    )
    products = []
    for six in combinations(references, 6):
        _, normal_products = check_six(six)
        normalizer = prod(map(length, six))
        products.extend(Fraction(abs(value), normalizer) for value in normal_products)
    return determinant_margin, min(products)


def replay_margins(ordinary, robust):
    cases = (
        (ordinary, Fraction(727, 10_000_000)),
        (robust[:7], Fraction(164, 100_000_000)),
        (robust, Fraction(468, 1_000_000_000)),
    )
    for references, claimed_bound in cases:
        determinant_margin, normal_margin = normalized_margins(references)
        bound = 4 * min(determinant_margin ** 2 / 16, normal_margin ** 2 / 36)
        assert bound > claimed_bound
        print(len(references), "traces, margins and separation bound:", determinant_margin, normal_margin, bound)


if __name__ == "__main__":
    replay_margins(replay(), replay_corruption())
