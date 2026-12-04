#!/usr/bin/env python3
"""Certify the summed comparison moment ranks at bandwidths two and three."""

from hashlib import sha256
from importlib import import_module
from itertools import combinations_with_replacement
from math import comb

PRIME = 1009


def quaternion(numerators, denominator):
    inverse = pow(denominator, -1, PRIME)
    result = tuple(value * inverse % PRIME for value in numerators)
    if sum(value * value for value in result) % PRIME != 1:
        raise ArithmeticError("The quaternion is not normalized")
    return result


def right_product(point, rotation):
    w, x, y, z = point
    a, b, c, d = rotation
    return (
        (w * a - x * b - y * c - z * d) % PRIME,
        (w * b + x * a + y * d - z * c) % PRIME,
        (w * c - x * d + y * a + z * b) % PRIME,
        (w * d + x * c - y * b + z * a) % PRIME,
    )


def exponents(degree):
    for a in range(degree + 1):
        for b in range(degree - a + 1):
            for c in range(degree - a - b + 1):
                yield a, b, c, degree - a - b - c


def monomial_values(point, powers, degree):
    w, x, y, z = (
        tuple(pow(coordinate, k, PRIME) for k in range(degree + 1))
        for coordinate in point
    )
    return tuple(w[a] * x[b] * y[c] * z[d] % PRIME for a, b, c, d in powers)


def evaluation_point(bandwidth, index):
    return tuple(
        int.from_bytes(sha256(f"{bandwidth}:{index}:{axis}".encode("ascii")).digest(), "big")
        % PRIME
        for axis in range(4)
    )


def summed_rank(bandwidth, relative_rotations):
    degree = 2 * bandwidth
    dimension = comb(2 * degree + 3, 3)
    powers = tuple(exponents(degree))
    d, e = relative_rotations
    first_values = []
    second_values = []
    for index in range(dimension):
        point = evaluation_point(bandwidth, index)
        initial = monomial_values(point, powers, degree)
        first = monomial_values(right_product(point, d), powers, degree)
        second = monomial_values(right_product(point, e), powers, degree)
        first_values.append(tuple((a - b) % PRIME for a, b in zip(initial, first)))
        second_values.append(tuple((a - b) % PRIME for a, b in zip(initial, second)))

    first_columns = tuple(zip(*first_values))
    second_columns = tuple(zip(*second_values))
    pivots = {}
    for i, j in combinations_with_replacement(range(len(powers)), 2):
        row = [
            (a * b + c * d) % PRIME
            for a, b, c, d in zip(
                first_columns[i], first_columns[j], second_columns[i], second_columns[j]
            )
        ]
        for column, value in enumerate(row):
            if value == 0:
                continue
            if column not in pivots:
                inverse = pow(value, -1, PRIME)
                pivots[column] = tuple(entry * inverse % PRIME for entry in row[column:])
                break
            pivot = pivots[column]
            row[column:] = [
                (entry - value * reference) % PRIME
                for entry, reference in zip(row[column:], pivot)
            ]
        if len(pivots) == dimension:
            break
    return len(pivots), dimension


def main():
    rational_lifts = (
        quaternion((562, -108, 246, 51), 625),
        quaternion((14050, 2571, 4428, 4530), 15625),
    )
    axis_certificate = import_module("native-rounded-axis-certificate")
    if axis_certificate.PRIME != PRIME:
        raise ArithmeticError("The replay scripts use different primes")
    rounded_lifts, _, _ = axis_certificate.rounded_relative_lifts()
    for name, lifts in (("Unrounded", rational_lifts), ("Rounded", rounded_lifts)):
        for bandwidth in (2, 3):
            rank, dimension = summed_rank(bandwidth, lifts)
            print(f"{name} bandwidth {bandwidth}: {rank}/{dimension}", flush=True)
            if rank != dimension:
                raise ArithmeticError(f"{name} moments are not certified at bandwidth {bandwidth}")


if __name__ == "__main__":
    main()
