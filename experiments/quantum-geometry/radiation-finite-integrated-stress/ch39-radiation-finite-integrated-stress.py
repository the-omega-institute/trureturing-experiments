"""Check the spatially integrated exact-radiation snapshot weights."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path


SOURCES = (
    "5e80d7f5fce9db61c730c3bccd93f8ed106bd4617d6382dc915e3b00317b094d",
    "14bfa21ff41c8c75846302c7f9157130d84249f37ff48b4a1a2d341a9ea5cd05",
)
C, D, GAMMA, LAG = Q(178), Q(7, 3), Q(1), Q(3, 4)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def wick_weight(t, s, order):
    lag = t - s
    coefficient = C * (-1)**order * factorial(order)
    power = order + 1
    regular = 2 * GAMMA * (-1)**order * factorial(order) / t**power
    if order == 0:
        regular += 2 * (LAG - GAMMA / s)
        first_regular = 2 * GAMMA / s**2
        second_regular = -4 * GAMMA / s**3
    else:
        first_regular = second_regular = Q(0)
    kernel = coefficient / lag**power + regular
    first = coefficient * power / lag**(power + 1) + first_regular
    second = coefficient * power * (power + 1) / lag**(power + 2) + second_regular
    return second - 2 * first / s + 2 * kernel / s**2


def determinant(matrix):
    rows = [row.copy() for row in matrix]
    result = Q(1)
    for column, row in enumerate(rows):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if pivot is None:
            return Q(0)
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            result = -result
        row = rows[column]
        result *= row[column]
        for i in range(column + 1, len(rows)):
            factor = rows[i][column] / row[column]
            rows[i] = [lower - factor * upper for lower, upper in zip(rows[i], row)]
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("joint", type=Path)
    parser.add_argument("linear", type=Path)
    args = parser.parse_args()
    for path, digest in zip((args.joint, args.linear), SOURCES):
        require(sha256(path.read_bytes()).hexdigest() == digest, f"pinned source {path}")

    for t in (Q(7), Q(11)):
        for order in range(4):
            lag = 1 / Q(100000)
            actual = wick_weight(t, t - lag, order) * lag**(order + 3)
            leading = C * (-1)**order * factorial(order + 2)
            require(abs(actual / leading - 1) < Q(1, 10000), "highest pole coefficient")

    points = [Q(2) + Q(i, 7) for i in range(5)]
    matrix = [
        [D / s**2 + 20 * GAMMA / s**5, 4 * LAG / s**2 - 12 * GAMMA / s**3,
         *(wick_weight(Q(7), s, order) for order in range(3))]
        for s in points
    ]
    result = determinant(matrix)
    require(result != 0, "independent observations")
    print(f"Five observations have full rank. Exact determinant sign: {1 if result > 0 else -1}.")


if __name__ == "__main__":
    main()
