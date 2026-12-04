"""Count finite long-wall slopes by minimal bilateral depth with exact integers."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def multiply(a, b):
    w, x, y, z = a
    t, u, v, s = b
    return (
        w * t - x * u - y * v - z * s,
        w * u + x * t + y * s - z * v,
        w * v - x * s + y * t + z * u,
        w * s + x * v - y * u + z * t,
    )


def wall_reflection(q):
    w, x, y, z = q
    return w, -z, y, -x


def gate(axis, sign):
    components = [3, 0, 0, 0]
    components[axis] = 4 * sign
    return tuple(components)


signed_axes = tuple(product(range(1, 4), (-1, 1)))
wall_units = (
    (2, 0, 0, 0), (-2, 0, 0, 0), (0, 0, 2, 0), (0, 0, -2, 0),
) + tuple((w, x, y, -x) for w, x, y in product((-1, 1), repeat=3))

prefixes = [((1, 0, 0, 0), None)]
first_depth = {}
counts = []
for depth in range(1, 6):
    prefixes = [
        (multiply(prefix, gate(axis, sign)), (axis, sign))
        for prefix, previous in prefixes
        for axis, sign in signed_axes
        if previous != (axis, -sign)
    ]
    layer = {
        multiply(multiply(prefix, unit), wall_reflection(prefix))
        for prefix, _ in prefixes
        for unit in wall_units
    }
    assert len(layer) == 72 * 5 ** (depth - 1)
    assert all(x == -z for _, x, _, z in layer)
    assert all(any(coordinate % 5 for coordinate in q) for q in layer)
    infinity = [q for q in layer if q[1] == 0]
    assert len(infinity) == 8
    finite = Counter(Fraction(y, x) for _, x, y, _ in layer if x)
    assert len(finite) == 18 * 5 ** (depth - 1) - 2
    assert set(finite.values()) == {4}
    for slope in finite:
        first_depth.setdefault(slope, depth)
    assert {slope for slope, cost in first_depth.items() if depth % cost == 0} == set(finite)
    counts.append(sum(cost == depth for cost in first_depth.values()))
    print(f"Depth {depth}: {len(layer)} spinors, {len(finite)} finite slopes, {counts[-1]} new")

assert counts == [16, 72, 432, 2160, 11232]

positive_i = (1, 0, 0, 0)
for depth in range(1, 33):
    positive_i = multiply(positive_i, gate(1, 1))
    a, b, _, _ = positive_i
    assert gcd(a, b) == 1
    assert a % 5 and b % 5
    assert multiply(positive_i, wall_reflection(positive_i)) == (
        a * a, a * b, b * b, -a * b,
    )
    if depth <= len(counts):
        assert first_depth[Fraction(b, a)] == depth

print("Explicit axis family verified through depth 32")
