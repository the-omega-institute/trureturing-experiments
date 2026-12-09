"""Find all cyclotomic orders of the 24-cell shell automorphisms exactly."""

from fractions import Fraction
from itertools import permutations, product
from math import lcm
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("s-arc-native-balanced-mask-replay.py")))
basis = native["BASIS"]
multiply = native["quaternion_product"]


def matrix_product(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def characteristic(matrix):
    coefficients = [Fraction(1)]
    traces = [0]
    power = basis
    for degree in range(1, 5):
        power = matrix_product(power, matrix)
        traces.append(sum(power[i][i] for i in range(4)))
        coefficients.append(-sum(coefficients[degree-k] * traces[k] for k in range(1, degree+1)) / degree)
    return coefficients


def quotient_if_exact(numerator, denominator):
    remainder = numerator.copy()
    quotient = []
    for offset in range(len(numerator) - len(denominator) + 1):
        coefficient = remainder[offset]
        quotient.append(coefficient)
        for index, value in enumerate(denominator):
            remainder[offset+index] -= coefficient * value
    return quotient if quotient and not any(remainder) else None


def replay():
    rosters = [tuple(sign * value for value in e) for e, sign in product(basis, (-1, 1))]
    rosters.extend(tuple(Fraction(sign, 2) for sign in signs) for signs in product((-1, 1), repeat=4))
    factors = {
        1: (1, -1), 2: (1, 1), 3: (1, 1, 1), 4: (1, 0, 1),
        6: (1, -1, 1), 8: (1, 0, 0, 0, 1), 12: (1, 0, -1, 0, 1),
    }
    observed = set()
    count = 0
    for rotor, axes, signs in product(rosters, permutations((1, 2, 3)), product((-1, 1), repeat=3)):
        columns = [rotor]
        for axis, sign in zip(axes, signs):
            columns.append(multiply(rotor, tuple(sign * coordinate for coordinate in basis[axis])))
        polynomial = characteristic(tuple(zip(*columns)))
        for order, factor in factors.items():
            quotient = quotient_if_exact(polynomial, factor)
            while quotient is not None:
                observed.add(order)
                polynomial = quotient
                quotient = quotient_if_exact(polynomial, factor)
        assert polynomial == [1]
        count += 1
    assert count == 1152 and observed == set(factors)
    menu_period = lcm(16, 24)
    menu = [step for step in range(menu_period) if step % 2 == 0 or step % 3 == 0]
    gaps = [end - start for start, end in zip(menu, menu[1:] + [menu_period])]
    assert len(menu) == 32 and max(gaps) == 2
    print(f"Verified {count} shell automorphisms and {len(menu)} exact control-bit phases.")


if __name__ == "__main__":
    replay()
