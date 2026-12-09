#!/usr/bin/env python3
"""Exact signed orbit and gap checks for two improved native Hopf probes."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod

from sympy import Matrix, simplify, sqrt


I = (0, 1, 0, 0)
J = (0, 0, 1, 0)
K = (0, 0, 0, 1)
PRIMES = (2, 3, 5, 7, 11, 13)
SIGNS = tuple(product((-1, 1), repeat=3))


def mul(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def conjugate(q):
    return (q[0], *(-x for x in q[1:]))


def rotor(signs):
    return tuple(Fraction(x, 2) for x in (1, *signs))


def adjoint(q, vector):
    return mul(mul(q, vector), conjugate(q))[1:]


def gate(left, right, q):
    return mul(mul(left, q), conjugate(right))


def orbit_vectors(j, k):
    a, c, e = map(abs, j)
    b, d, f = map(abs, k)
    return ((e, a, c, d), (f, b, d, c), (c, e, a, f), (d, f, b, e))


def distance(left, right):
    return max(abs(x-y) for x, y in zip(left, right, strict=True))


def verify_probe(numerators, denominator, expected_gap, expected_pair):
    q = tuple(Fraction(x, denominator) for x in numerators)
    assert sum(x*x for x in q) == 1
    readings = {}
    for a, b in product(SIGNS, repeat=2):
        address = prod(p for p, sign in zip(PRIMES, a+b, strict=True) if sign > 0)
        left, right = rotor(a), rotor(b)
        first = gate(left, right, q)
        second = gate(left, right, first)
        readings[address] = (*adjoint(first, I), adjoint(second, I)[0])
    assert len({row[:3] for row in readings.values()}) == 32
    assert len(set(readings.values())) == 64
    prototypes = orbit_vectors(adjoint(q, J), adjoint(q, K))
    predicted = Counter(tuple(sign*coordinate for sign, coordinate in zip(signs, vector, strict=True))
                        for vector in prototypes for signs in product((-1, 1), repeat=4))
    assert Counter(readings.values()) == predicted
    among = min(distance(x, y) for x, y in combinations(prototypes, 2))
    internal = 2*min(coordinate for prototype in prototypes for coordinate in prototype)
    exact = min((distance(readings[a], readings[b]), (a,b)) for a,b in combinations(sorted(readings), 2))
    assert exact == (expected_gap, expected_pair)
    assert exact[0] == min(among, internal)
    print(numerators, denominator, "gap", str(exact[0]), "closest addresses", exact[1])


def verify_two_scalar_probe():
    q = tuple(Fraction(x, 37) for x in (8, 11, -28, -20))
    axis = tuple(Fraction(x, 19) for x in (-6, -1, 18))
    assert sum(x*x for x in axis) == 1
    readings = {}
    for a, b in product(SIGNS, repeat=2):
        address = prod(p for p, sign in zip(PRIMES, a+b, strict=True) if sign > 0)
        left, right = rotor(a), rotor(b)
        first = gate(left, right, q)
        second = gate(left, right, first)
        readings[address] = tuple(sum(component*direction for component, direction in zip(adjoint(output, I), axis))
                                  for output in (first, second))
    assert len({first for first, _ in readings.values()}) == 32
    assert len(set(readings.values())) == 64
    exact = min((distance(readings[a], readings[b]), (a,b)) for a,b in combinations(sorted(readings), 2))
    assert exact == (Fraction(3068, 26011), (6, 2730))
    print("same-axis two scalar readings", str(exact[0]), "closest addresses", exact[1])


def verify_family_optimum():
    a = 1/(2*sqrt(5))
    b = 3*a
    rotation = Matrix([[-1/sqrt(2), -a, -b], [-1/sqrt(2), a, b], [0, sqrt(2)*b, -sqrt(2)*a]])
    assert simplify(rotation.T*rotation) == Matrix.eye(3)
    assert simplify(rotation.det()) == 1
    prototypes = [tuple(simplify(sqrt(5)*x) for x in p)
                  for p in orbit_vectors(rotation[:, 1], rotation[:, 2])]
    expected = (sqrt(2), (3*sqrt(2)-1)/2, 1, 1, (3*sqrt(2)-1)/2, sqrt(2))
    assert tuple(simplify(distance(x,y)) for x,y in combinations(prototypes, 2)) == expected
    assert 2*min(x for p in prototypes for x in p) == 1
    print("exact six orbit distances at the one-parameter optimum verified")


def interval_sum(left, right):
    return left[0]+right[0], left[1]+right[1]


def interval_difference(left, right):
    return left[0]-right[1], left[1]-right[0]


def interval_product(left, right):
    products = [x*y for x in left for y in right]
    return min(products), max(products)


def interval_absolute(interval):
    low, high = interval
    return (0 if low <= 0 <= high else min(abs(low), abs(high))), max(abs(low), abs(high))


def interval_square(interval):
    low, high = interval_absolute(interval)
    return low*low, high*high


def interval_for_rotation_entries(box, denominator):
    x, y, z = box
    xx, yy, zz = map(interval_square, box)
    unit = denominator**2
    total = unit + xx[0] + yy[0] + zz[0]
    wx, wy, wz = [(denominator*low, denominator*high) for low, high in box]
    xy, xz, yz = interval_product(x,y), interval_product(x,z), interval_product(y,z)
    j_diag = interval_difference(interval_sum((unit,unit),yy), interval_sum(xx,zz))
    k_diag = interval_difference(interval_sum((unit,unit),zz), interval_sum(xx,yy))
    # Row order in the two columns j and k, before dividing by the common norm.
    twice = lambda interval: (2*interval[0], 2*interval[1])
    return total, (twice(interval_difference(xy,wz)), twice(interval_sum(xz,wy)),
                   j_diag, twice(interval_difference(yz,wx)),
                   twice(interval_sum(yz,wx)), k_diag)


def gap_at_most_optimum(box, denominator):
    total, entries = interval_for_rotation_entries(box, denominator)
    bounds = tuple(map(interval_absolute, entries))
    vectors = ((4,0,2,3), (5,1,3,2), (2,4,0,5), (3,5,1,4))

    def possibly_above(numerator):
        return numerator > 0 and 5*numerator*numerator > total*total

    if not possibly_above(2*min(high for _,high in bounds)):
        return True
    forced = set()
    for v, w in combinations(vectors, 2):
        candidates = set()
        for left, right in zip(v,w,strict=True):
            if left != right:
                if possibly_above(bounds[left][1]-bounds[right][0]):
                    candidates.add(left)
                if possibly_above(bounds[right][1]-bounds[left][0]):
                    candidates.add(right)
        if not candidates:
            return True
        if len(candidates) == 1:
            forced.update(candidates)

    # A difference exceeding the target forces its high entry above 3/(2 sqrt(5)).
    # With two such entries in one column, aligned product signs in those rows
    # force the remaining product by orthogonality and contradict its unit norm.
    def sign(index):
        low, high = entries[index]
        return 1 if low > 0 else -1 if high < 0 else 0

    product_signs = tuple(sign(2*row)*sign(2*row+1) for row in range(3))
    for column in (0,1):
        for first, second in combinations(range(3), 2):
            if {2*first+column, 2*second+column} <= forced:
                remaining = 3-first-second
                if product_signs[first] == product_signs[second] == -product_signs[remaining] != 0:
                    return True
    return False


def verify_global_upper_bound():
    # Left multiplication by a coordinate quaternion preserves entry magnitudes
    # of Q and makes the largest coordinate of the input its scalar coordinate.
    # Homogeneous rotation formulas therefore cover all inputs using (1,x,y,z).
    stack = [(((-1,1),)*3, 1, 0)]
    counts = Counter()
    while stack:
        box, denominator, depth = stack.pop()
        counts[depth] += 1
        if gap_at_most_optimum(box, denominator):
            continue
        assert depth < 40, (box, denominator)
        halves = [((2*low,low+high), (low+high,2*high)) for low,high in box]
        stack.extend((child, 2*denominator, depth+1) for child in product(*halves))
    print("global gap at most 1/sqrt(5)", "boxes", sum(counts.values()), "depth", max(counts))


if __name__ == "__main__":
    verify_probe((8, 11, -28, -20), 37, Fraction(561, 1369), (2, 7))
    verify_probe((7505, 10413, -25155, -18135), 33562, Fraction(125835840, 281601961), (1, 910))
    verify_family_optimum()
    verify_global_upper_bound()
    verify_two_scalar_probe()
