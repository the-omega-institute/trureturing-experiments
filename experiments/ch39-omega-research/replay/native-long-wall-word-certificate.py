#!/usr/bin/env python3
"""Verify the rational long-wall preparations and their native return collision."""

from fractions import Fraction
from itertools import product


ONE = (1, 0, 0, 0)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def power(unit, exponent):
    value = ONE
    for _ in range(exponent):
        value = multiply(value, unit)
    return value


def conjugate(unit):
    return unit[0], *(-value for value in unit[1:])


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def reverse_product_across_wall(unit):
    w, x, y, z = unit
    return w, -z, y, -x


def reflect_middle(unit):
    w, x, y, z = unit
    return w, x, -y, z


def endpoint(seed, left, right):
    return multiply(multiply(left, seed), conjugate(right))


half = Fraction(1, 2)
signs = (-1, 1)
literal = [(half, *(sign * half for sign in axes)) for axes in product(signs, repeat=3)]
hurwitz = literal + [tuple(-value for value in unit) for unit in literal]
hurwitz += [
    tuple(sign if index == axis else 0 for index in range(4))
    for axis, sign in product(range(4), signs)
]
assert len(set(hurwitz)) == 24

g_i = (Fraction(3, 5), Fraction(4, 5), 0, 0)
cyclic = (half, half, half, half)
g_j = multiply(multiply(cyclic, g_i), conjugate(cyclic))
assert g_j == (Fraction(3, 5), 0, Fraction(4, 5), 0)
h = multiply(power(power(g_i, 2), 61), power(power(g_j, 2), 61))
seed = multiply(h, reverse_product_across_wall(h))
reflected = reflect_middle(seed)

for unit in (seed, reflected):
    w, x, y, z = unit
    assert dot(unit, unit) == 1
    assert 2 * (1 - w) < Fraction(1, 4)
    assert x == -z and x and y
    assert all(dot(unit, factor) for factor in hurwitz)
assert seed[2] > 0

original_overlaps = []
reflected_overlaps = []
destinations = set()
for left, right in product(literal, repeat=2):
    destination = endpoint(seed, left, right)
    swapped_left = conjugate(reflect_middle(right))
    swapped_right = conjugate(reflect_middle(left))
    assert swapped_left in literal and swapped_right in literal
    reflected_destination = endpoint(reflected, swapped_left, swapped_right)
    assert reflect_middle(destination) == reflected_destination
    original_overlaps.append(dot(seed, destination))
    reflected_overlaps.append(dot(reflected, reflected_destination))
    destinations.add(destination)
assert len(destinations) == 64
assert original_overlaps == reflected_overlaps
assert any(0 < overlap < 1 for overlap in original_overlaps)

native_orbit = {endpoint(seed, left, right) for left, right in product(hurwitz, repeat=2)}
assert reflected not in native_orbit
assert tuple(-coordinate for coordinate in reflected) not in native_orbit

print("Exact long wall x+z=0 and identical overlaps at all 64 literal addresses")
print("All 576 Hurwitz factor pairs distinguish the registered classes")
print("Lift coordinates", tuple(round(float(value), 12) for value in seed))
