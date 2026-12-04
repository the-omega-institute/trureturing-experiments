#!/usr/bin/env python3
"""Check exact Hurwitz factorization and the rational connector word rules."""

from fractions import Fraction
from itertools import product
from math import lcm


ONE = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
HALF = Fraction(1, 2)
SIGNED_AXES = tuple(product(range(3), (1, -1)))
HURWITZ = frozenset(product((-HALF, HALF), repeat=4)) | frozenset(
    tuple(Fraction(sign if index == axis else 0) for index in range(4))
    for axis, sign in product(range(4), (1, -1))
)


def multiply(left, right):
    w, x, y, z = left
    a, b, c, d = right
    return (
        w * a - x * b - y * c - z * d,
        w * b + x * a + y * d - z * c,
        w * c - x * d + y * a + z * b,
        w * d + x * c - y * b + z * a,
    )


def conjugate(quaternion):
    return quaternion[0], *(-coordinate for coordinate in quaternion[1:])


def scale(quaternion, scalar):
    return tuple(coordinate * scalar for coordinate in quaternion)


def norm_squared(quaternion):
    return sum(coordinate * coordinate for coordinate in quaternion)


PRIME_FACTORS = tuple(
    (Fraction(2), *(Fraction(sign if index == axis else 0) for index in range(3)))
    for axis, sign in SIGNED_AXES
)
CONNECTORS = tuple(
    scale(multiply(prime, prime), Fraction(1, 5)) for prime in PRIME_FACTORS
)


def in_hurwitz_order(quaternion):
    denominators = {coordinate.denominator for coordinate in quaternion}
    return denominators == {1} or denominators == {2}


def denominator_exponent(quaternion):
    denominator = lcm(*(coordinate.denominator for coordinate in quaternion))
    exponent = 0
    while denominator % 5 == 0:
        denominator //= 5
        exponent += 1
    assert denominator in (1, 2)
    return exponent


def factor_norm_five(numerator, length):
    recovered = []
    for _ in range(length):
        choices = []
        for index, letter in enumerate(PRIME_FACTORS):
            quotient = scale(multiply(conjugate(letter), numerator), Fraction(1, 5))
            if in_hurwitz_order(quotient):
                choices.append((index, quotient))
        assert len(choices) == 1
        index, numerator = choices[0]
        recovered.append(index)
    assert numerator in HURWITZ
    return tuple(recovered), numerator


def strip_rational_connectors(quaternion):
    recovered = []
    exponent = denominator_exponent(quaternion)
    while exponent:
        choices = []
        for index, letter in enumerate(CONNECTORS):
            quotient = multiply(conjugate(letter), quaternion)
            if denominator_exponent(quotient) == exponent - 1:
                choices.append((index, quotient))
        assert len(choices) <= 1
        if not choices:
            return None
        index, quaternion = choices[0]
        recovered.append(index)
        exponent -= 1
    assert quaternion in HURWITZ
    return tuple(recovered), quaternion


def value(word, alphabet):
    quaternion = ONE
    for index in word:
        quaternion = multiply(quaternion, alphabet[index])
    return quaternion


def reduced_power(word, exponent):
    result = []
    for index in word * exponent:
        if result and result[-1] == index ^ 1:
            result.pop()
        else:
            result.append(index)
    return result


def paired_runs(word):
    return len(word) % 2 == 0 and all(
        word[offset] == word[offset + 1] for offset in range(0, len(word), 2)
    )


def verify_first_letter_constraints():
    checked = 0
    for numerator, denominator in product(range(25), repeat=2):
        if (2 * denominator**2 + numerator**2) % 5 == 0:
            continue
        imaginary = (0, denominator, numerator, -denominator)
        perpendicular_divisibility = []
        for connector, (axis, _) in zip(CONNECTORS, SIGNED_AXES, strict=True):
            rotated = multiply(scale(conjugate(connector), 5), imaginary)
            perpendicular_divisibility.append(
                all(
                    coordinate % 25 == 0
                    for index, coordinate in enumerate(rotated[1:])
                    if index != axis
                )
            )
        expected = denominator == 0 or numerator in (
            7 * denominator % 25,
            18 * denominator % 25,
        )
        assert any(perpendicular_divisibility) == expected
        checked += 1
    return checked


def verify():
    prime_cases = connector_cases = power_cases = 0
    trailing_units = (ONE, (HALF, HALF, -HALF, HALF))
    for length in range(1, 6):
        for word in product(range(len(SIGNED_AXES)), repeat=length):
            if any(left == right ^ 1 for left, right in zip(word, word[1:])):
                continue
            powers = [paired_runs(reduced_power(word, exponent)) for exponent in range(1, 7)]
            assert any(powers[:2]) == any(powers)
            power_cases += 1
            if length <= 4:
                for unit in trailing_units:
                    numerator = multiply(value(word, PRIME_FACTORS), unit)
                    assert norm_squared(numerator) == 5**length
                    assert factor_norm_five(numerator, length) == (word, unit)
                    prime_cases += 1
            if length == 4:
                for unit in trailing_units:
                    quaternion = multiply(value(word, CONNECTORS), unit)
                    assert denominator_exponent(quaternion) == length
                    assert strip_rational_connectors(quaternion) == (word, unit)
                    left = value(word[:2], CONNECTORS)
                    right = conjugate(multiply(value(word[2:], CONNECTORS), unit))
                    assert multiply(left, conjugate(right)) == quaternion
                    connector_cases += 1

    split_but_obstructed = (Fraction(1, 5), Fraction(2, 5), Fraction(4, 5), Fraction(-2, 5))
    assert norm_squared(split_but_obstructed) == 1
    power = ONE
    for exponent in range(1, 11):
        power = multiply(power, split_but_obstructed)
        assert denominator_exponent(power) == exponent
        assert strip_rational_connectors(power) is None
    print(f"Norm-five factorizations: {prime_cases}")
    print(f"Exact rational connector and bilateral word checks: {connector_cases}")
    print(f"Free-word power checks: {power_cases}")
    print(f"First-letter slope residues checked: {verify_first_letter_constraints()}")
    print("All ten tested powers at the split slope 2 failed the first-letter test")


if __name__ == "__main__":
    verify()
