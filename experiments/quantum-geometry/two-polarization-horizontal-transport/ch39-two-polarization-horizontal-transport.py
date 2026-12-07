#!/usr/bin/env python3
"""Exact replay of the two horizontal shear channels and ambient factor."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def cross(first, second):
    return tuple(first[i] * second[j] - first[j] * second[i]
                 for i, j in ((1, 2), (2, 0), (0, 1)))


def test_mode_rows():
    density = Fraction(3, 2)
    geometry = (Fraction(4, 3), Fraction(7, 3))
    enthalpy = Fraction(5, 4)
    mass_volume = Fraction(13, 7)
    for x, y in product(range(-4, 5), repeat=2):
        k = (x, y, 0)
        weight = dot(k, k)
        if weight == 0:
            continue

        output_vectors = (cross(k, (-y, x, 0)), cross(k, (0, 0, 1)))
        assert output_vectors == ((0, 0, weight), (y, -x, 0))
        assert dot(*output_vectors) == 0

        for metric in geometry:
            p = Fraction(-3, 7)
            q_start = Fraction(5, 8)
            shift = 2 * geometry[0] * p / (mass_volume * metric * weight)
            q_dot = p / (density * enthalpy * metric) + shift
            assert density * enthalpy * metric * (q_dot - shift) == p
            material = 1 / (density * enthalpy * metric)
            gravity = 2 * geometry[0] / (mass_volume * metric)
            q = q_start + (material + gravity / weight) * p
            transported = -weight * q + (material * weight + gravity) * p
            assert transported == -weight * q_start

        for vector in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            factor = tuple(-weight * value for value in cross(k, cross(k, vector)))
            direct = tuple(weight * (weight * value - component * dot(k, vector))
                           for component, value in zip(k, vector))
            assert factor == direct
    print("Both constrained shift rows, transport signs and vector symbol passed at 80 directions.")


def shift_point(point, axis, offset, size):
    result = list(point)
    result[axis] = (result[axis] + offset) % size
    return tuple(result)


def curl(field, size):
    result = defaultdict(int)
    component_terms = (
        ((2, 1, -1),),
        ((2, 0, 1),),
        ((0, 1, 1), (1, 0, -1)),
    )
    for (component, point), value in field.items():
        for output, axis, sign in component_terms[component]:
            result[(output, shift_point(point, axis, -1, size))] += sign * value
            result[(output, shift_point(point, axis, 1, size))] -= sign * value
    return {key: value for key, value in result.items() if value}


def factor_column(component, point, size):
    field = curl(curl({(component, point): 1}, size), size)
    result = defaultdict(int)
    for (output, position), value in field.items():
        result[(output, position)] += 4 * value
        for axis, offset in product(range(2), (-1, 1)):
            result[(output, shift_point(position, axis, offset, size))] -= value
    return {key: value for key, value in result.items() if value}


def test_support():
    size = 16
    for i, j in product(range(3), repeat=2):
        first = factor_column(i, (2, 2), size)
        second = factor_column(j, (10, 10), size)
        assert first and second
        assert set(first).isdisjoint(second)
        assert sum(value * second.get(key, 0) for key, value in first.items()) == 0
    print("All ambient component columns at separated sites have zero cross product.")


if __name__ == "__main__":
    test_mode_rows()
    test_support()
