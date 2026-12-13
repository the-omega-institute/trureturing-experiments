"""Exact certificates for rational labels on the open planar Choi edge."""

import argparse
import json
import sys
from fractions import Fraction as F
from itertools import count, islice, product
from math import gcd


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def diagonal(entries):
    return tuple(tuple(a if i == j else 0 for j in range(len(entries)))
                 for i, a in enumerate(entries))


def ptm(output_axis, input_axis, length_squared):
    return ((1, 0, 0, 0),) + tuple(
        (0,) + tuple(F(a * b, length_squared) for b in input_axis)
        for a in output_axis
    )


def check_channels(x, axes, midpoint, length_squared, weights):
    """Unit-axis measure and prepare certifies CPTP for the reconstructed PTMs."""
    assert len(set(axes)) == len(axes)
    assert all(dot(a, a) == length_squared and a[2] == 0 for a in axes)
    assert dot(midpoint, midpoint) == length_squared > 0
    assert all(p > 0 for p in weights) and sum(weights) == 1
    first = [ptm(midpoint, a, length_squared) for a in axes]
    second = [ptm(a, midpoint, length_squared) for a in axes]
    matched = [
        tuple(tuple(dot(row, col) for col in zip(*a)) for row in b)
        for a, b in zip(first, second)
    ]

    def average(matrices):
        return tuple(tuple(dot(weights, entries) for entries in zip(*rows))
                     for rows in zip(*matrices))

    reset = diagonal((1, 0, 0, 0))
    assert average(first) == average(second) == reset
    transfer = average(matched)
    assert transfer == diagonal((1, x, 1-x, 0))
    tx, ty, tz = (transfer[i][i] for i in (1, 2, 3))
    bell = tuple(F(1 + a*tx + b*ty + c*tz, 4)
                 for a, b, c in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
    assert bell == (F(1, 2), x/2, (1-x)/2, 0)
    return bell


def coefficients(x):
    r, q = x.numerator, x.denominator
    s = q - r
    return s*s*(q*q-r*r), r*r*(q*q-s*s)


def witness(x, u, v, k, midpoint=None):
    if not 0 < x < 1 or gcd(u, v) != 1:
        raise ValueError("require 0 < x < 1 and a primitive pair (U,V)")
    w = (u, v)
    d = dot(w, w)
    a, b = coefficients(x)
    if k*k != d*(a*u*u + b*v*v):
        raise ValueError("K does not satisfy the quartic")
    r = x.numerator
    s = x.denominator - r
    n = (u/x, v/(1-x))
    nn = dot(n, n)
    radical = F(abs(k), r*s)
    assert radical**2 == d*(nn-d) > 0
    tangent = (-n[1], n[0])
    vertices = (w,) + tuple(
        tuple((-d*a + sign*radical*b)/nn for a, b in zip(n, tangent))
        for sign in (-1, 1)
    )
    assert all(dot(n, endpoint) == -d for endpoint in vertices[1:])
    minors = [det(vertices[i-2], vertices[i-1]) for i in range(3)]
    weights = tuple(F(minor, sum(minors)) for minor in minors)
    assert weights[0] == d/(d + dot(n, w))
    axes = tuple((F(a), F(b), 0) for a, b in vertices)
    if midpoint is None:
        midpoint = axes[0]
    bell = check_channels(x, axes, midpoint, d, weights)
    return dict(x=x, UVK=tuple(map(str, (u, v, abs(k)))), squared_scale=str(d), scaled_axes=axes,
                scaled_midpoint=midpoint, weights=weights, target_bell_weights=bell)


def obstruction(x, difference, tests, two_adic_seed):
    """Exclude every possible common squarefree part of the two factors."""
    a, b = coefficients(x)
    assert a-b == difference
    for d, prime, modulus in tests:
        squares = {d*i*i % modulus for i in range(modulus)}
        assert not any(
            (u*u+v*v) % modulus in squares and (a*u*u+b*v*v) % modulus in squares
            for u, v in product(range(modulus), repeat=2)
            if u % prime or v % prime
        ), (x, d, modulus)
    u, v = two_adic_seed
    assert ((u*u+v*v)*(a*u*u+b*v*v)) % 8 == 1
    weights = (x/2, x/2, (1-x)/2, (1-x)/2)
    bell = check_channels(x, ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)),
                          (0, 0, 1), 1, weights)
    return dict(x=x, swapped_x=1-x, A=a, B=b, squareclass_tests=tests,
                two_adic_seed=two_adic_seed, rational_label_minimum=4,
                four_label_weights=weights, target_bell_weights=bell)


def add(left, right):
    """Chord-and-tangent addition on Y² = X³ + 14400."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x != u:
        slope = (v-y)/(u-x)
    elif y+v == 0:
        return None
    else:
        slope = 3*x*x/(2*y)
    new_x = slope*slope-x-u
    return new_x, slope*(x-new_x)-y


def valuation(value, prime):
    assert value != 0
    exponent = 0
    numerator, denominator = value.as_integer_ratio()
    while numerator % prime == 0:
        numerator //= prime
        exponent += 1
    while denominator % prime == 0:
        denominator //= prime
        exponent -= 1
    return exponent


def residue19(value):
    return value.numerator * pow(value.denominator, -1, 19) % 19


def family(seed, step):
    point = seed
    seen = set()
    squares = {i*i % 19 for i in range(19)}
    for index in count(1, 3):
        X, Y = point
        assert Y*Y == X**3 + 14400
        assert (residue19(X), residue19(Y)) == (14, 14)
        x = 6*(Y-3*X+150)/(X*X+900)
        z = 3-3*x-X*x*x/6
        assert z*z == 9-18*x+50*x**3-25*x**4
        axis_residues = (residue19(1-x*x), residue19(1-(1-x)**2))
        assert axis_residues == (13, 15) and squares.isdisjoint(axis_residues)
        if F(1, 2) < x < 1 and x not in seen:
            seen.add(x)
            k = 5*x.denominator**2*abs(z)
            assert k.denominator == 1
            midpoint = (0, 0, 5)
            certificate = witness(x, 3, 4, k.numerator, midpoint)
            assert len(set(certificate["weights"])) == 3
            axes = certificate["scaled_axes"]
            assert all(a[0] and a[1] for a in axes)
            for sx, sy in ((-1, 1), (1, -1)):
                flipped = tuple((sx*a, sy*b, c) for a, b, c in axes)
                check_channels(x, flipped, midpoint, 25, certificate["weights"])
            yield dict(multiple_of_P=index, curve_point=point, z=z, **certificate)
        point = add(point, step)


def replay(family_count):
    seed = (F(-24), F(-24))
    step = add(seed, add(seed, seed))
    assert step == (F(-69764, 3249), F(-12422816, 185193))
    assert tuple(valuation(c, 19) for c in step) == (-2, -3)
    assert tuple(valuation(c, 2) for c in step) == (2, 5)
    assert valuation(add(step, step)[0], 2) == -4
    members = list(islice(family(seed, step), family_count))
    assert [m["multiple_of_P"] for m in members[:3]] == [1, 10, 34][:family_count]
    assert (members[0]["x"], members[0]["z"], members[0]["UVK"]) == (
        F(33, 41), F(5340, 1681), ("3", "4", "26700"))
    assert members[0]["weights"] == (F(11, 52), F(123, 356), F(1025, 2314))
    assert coefficients(F(1, 2)) == (3, 3)
    return {
        "witness_controls": [
            witness(F(3, 5), 1, 0, 8),
            witness(F(2, 5), 0, 1, 8),
            witness(F(24, 65), 33, 4, 2721615),
        ],
        "locally_soluble_obstructions": [
            obstruction(F(4, 13), 5*13**3,
                        ((1, 5, 25), (5, 3, 3), (13, 5, 25), (65, 3, 3)), (1, 0)),
            obstruction(F(6, 13), 13**3, ((1, 5, 25), (13, 7, 7)), (1, 2)),
        ],
        "family": {
            "P": seed, "step_3P": step, "axis_nonsquares_mod_19": (13, 15),
            "verified_realizations_per_member": 3,
            "witnesses": members,
        },
    }


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization so the exact checks execute.")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--family-count", type=int, default=3)
    mode.add_argument("--witness", nargs=4, metavar=("X", "U", "V", "K"))
    args = parser.parse_args()
    if args.family_count < 1:
        parser.error("--family-count must be positive")
    if args.witness:
        x, u, v, k = args.witness
        try:
            result = witness(F(x), int(u), int(v), int(k))
        except (ValueError, ZeroDivisionError) as exc:
            parser.error(str(exc))
    else:
        result = replay(args.family_count)
    print(json.dumps(result, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
