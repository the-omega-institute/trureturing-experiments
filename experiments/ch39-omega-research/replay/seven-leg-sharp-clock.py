"""Verify the mixed-sign obstruction for seven sharp Hopf directions."""

from fractions import Fraction
from itertools import product


PRIME = 13


def affine_products(left, first_factor, right, second_factor):
    """Add two polynomial products whose second factors are affine."""
    result = [0] * (len(left) + 1)
    first_constant, first_slope = first_factor
    second_constant, second_slope = second_factor
    for index, (first, second) in enumerate(zip(left, right, strict=True)):
        result[index] = (result[index] + first_constant * first + second_constant * second) % PRIME
        result[index + 1] = (first_slope * first + second_slope * second) % PRIME
    return result


def gcd(left, right):
    while right:
        remainder = left.copy()
        inverse_leading = pow(right[-1], -1, PRIME)
        while len(remainder) >= len(right):
            offset = len(remainder) - len(right)
            factor = remainder[-1] * inverse_leading % PRIME
            for index, coefficient in enumerate(right, start=offset):
                remainder[index] = (remainder[index] - factor * coefficient) % PRIME
            while remainder and remainder[-1] == 0:
                remainder.pop()
        left, right = right, remainder
    return left


def check_mixed_words():
    reduced_s = 3
    assert (8 * reduced_s**3 - 4 * reduced_s**2 - 4 * reduced_s + 1) % PRIME == 0
    assert (24 * reduced_s**2 - 8 * reduced_s - 4) % PRIME != 0

    count = 0
    for signs in product((-1, 1), repeat=7):
        if len(set(signs)) == 1:
            continue
        if signs != min(signs[index:] + signs[:index] for index in range(7)):
            continue
        upper_left, upper_right, lower_left, lower_right = [1], [0], [0], [1]
        for sign in signs:
            # The imaginary generators are I = [[0, 11], [1, 0]],
            # K = [[0, 2], [1, 0]] and J = IK. Reduce the slopes modulo 13.
            first, second = (1, 10 * sign), (2, 10 * sign)
            third, fourth = (1, 7 * sign), (1, sign)
            upper_left, upper_right, lower_left, lower_right = (
                affine_products(upper_left, first, upper_right, third),
                affine_products(upper_left, second, upper_right, fourth),
                affine_products(lower_left, first, lower_right, third),
                affine_products(lower_left, second, lower_right, fourth),
            )
        diagonal_difference = [(left - right) % PRIME for left, right in
                               zip(upper_left, lower_right, strict=True)]
        coordinates = (diagonal_difference, upper_right, lower_left)
        assert all(coordinate[0] == 0 and coordinate[-1] != 0 for coordinate in coordinates)
        first, second, third = (coordinate[1:] for coordinate in coordinates)
        assert len(gcd(gcd(first, second), third)) == 1
        count += 1
    assert count == 18
    return count


if __name__ == "__main__":
    count = check_mixed_words()
    assert Fraction(21, 256) + Fraction(99, 256**2) < Fraction(5, 43)
    assert Fraction(1, 257) / (1 - Fraction(1, 4 * 257**2)) < Fraction(1, 256)
    print(f"Verified all {count} mixed sign classes modulo 13 and both high-height rational estimates.")
