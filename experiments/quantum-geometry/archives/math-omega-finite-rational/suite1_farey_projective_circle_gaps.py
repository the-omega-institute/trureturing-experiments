"""Enumerate primitive projective points and certify their cyclic gaps."""
from fractions import Fraction as Q
from functools import cmp_to_key
from math import gcd

import sympy as sp
from flint import arb

from certification import Records, ball


def totients(limit):
    return [0] + [sum(gcd(p, q) == 1 for p in range(1, q + 1))
                  for q in range(1, limit + 1)]


def circle(p, q):
    return (Q(q*q - p*p, p*p + q*q), Q(2*p*q, p*p + q*q))


def quadrant(point):
    x, y = point
    if y >= 0:
        return 0 if x > 0 else (1 if y > 0 else 2)
    return 2 if x < 0 else 3


def compare(a, b):
    first, second = map(quadrant, (a, b))
    if first != second:
        return (first > second) - (first < second)
    cross = a[0]*b[1] - a[1]*b[0]
    return (cross < 0) - (cross > 0)


def canonical(p, q):
    return (-p, -q) if q < 0 or (q == 0 and p < 0) else (p, q)


def orbit(a, b):
    def images(p, q):
        return (canonical(p, q), canonical(-p, q), canonical(q, p), canonical(-q, p))
    return {tuple(sorted(pair)) for pair in zip(images(*a), images(*b))}


def geometry(records, phi):
    for height in range(1, 25):
        points = [(p, q) for q in range(1, height + 1)
                  for p in range(-height, height + 1) if gcd(p, q) == 1]
        points.append((1, 0))
        points.sort(key=cmp_to_key(lambda a, b: compare(circle(*a), circle(*b))))
        count = len(points)
        assert count == 4 * sum(phi[:height + 1])
        assert len({circle(*point) for point in points}) == count
        neighbors = []
        for a, b in zip(points, points[1:] + points[:1]):
            p, q = a
            r, s = b
            determinant = r*q - p*s
            assert abs(determinant) == 1
            squared = sum((x-y)**2 for x, y in zip(circle(*a), circle(*b)))
            assert squared == Q(4, (p*p + q*q)*(r*r + s*s))
            neighbors.append((a, b, determinant, squared))

        low = min(row[3] for row in neighbors)
        high = max(row[3] for row in neighbors)
        low_pairs = [tuple(sorted((a, b))) for a, b, _, gap in neighbors if gap == low]
        high_pairs = [tuple(sorted((a, b))) for a, b, _, gap in neighbors if gap == high]
        expected_low_pairs = orbit((height-2, height-1), (height-1, height))
        if height == 1:
            expected_low_pairs = orbit((0, 1), (1, 1))
        elif height == 2:
            expected_low_pairs = orbit((1, 2), (1, 1))
        expected_high_pairs = orbit((0, 1), (1, height))
        assert high == Q(4, height*height + 1)
        assert set(high_pairs) == expected_high_pairs
        assert len(high_pairs) == 4
        expected_low = {1: Q(2), 2: Q(2, 5)}.get(height)
        if expected_low is None:
            expected_low = Q(
                4, (2*height**2-2*height+1)*(2*height**2-6*height+5))
        assert low == expected_low
        assert len(low_pairs) == 4 and set(low_pairs) == expected_low_pairs
        records.exact(f"circle/{height:02d}", {
            "count": count, "phi": phi[height], "sum_phi": sum(phi[:height + 1]),
            "min_squared": str(low), "min_multiplicity": len(low_pairs),
            "min_pairs": sorted(low_pairs), "max_squared": str(high),
            "max_multiplicity": len(high_pairs), "max_pairs": sorted(high_pairs),
            "cyclic_edges": [[a, b, det, str(gap)] for a, b, det, gap in neighbors],
        })


def symbolic(records):
    p, q, r, s = sp.symbols("p_1 q_1 p_2 q_2", real=True)
    a, b = p*p + q*q, r*r + s*s
    c = sp.Matrix([q*q-p*p, 2*p*q])
    d = sp.Matrix([s*s-r*r, 2*r*s])
    difference = c*b - d*a
    assert sp.expand(c.dot(c) - a*a) == sp.expand(d.dot(d) - b*b) == 0
    assert sp.expand(difference.dot(difference) - 4*(r*q-p*s)**2*a*b) == 0
    assert sp.expand(a*b - c.dot(d) - 2*(r*q-p*s)**2) == 0
    records.exact("symbolic/chord_and_s", {"unit": True, "chord": True, "s": True})


def densities(records, phi):
    mertens = 3 / arb.pi()**2
    limit_lower, limit_upper = records.interval("density/limit", mertens)
    for height in (1, 2, 4, 6, 12, 24, 50, 100):
        value = Q(4*sum(phi[:height + 1]), (2*height + 1)**2)
        key = f"density/{height:03d}"
        records.exact(key, str(value))
        records.interval(key, ball(value), value)
        lower, upper = records.interval(f"{key}/minus_limit", ball(value) - mertens)
        signs = {sp.sign(sp.Rational(str(value)) - sp.Rational(str(endpoint)))
                 for endpoint in (limit_lower, limit_upper)}
        assert len(signs) == 1
        sign = signs.pop()
        assert (sign == 1 and lower > 0) or (sign == -1 and upper < 0)
        records.exact(f"{key}/sign_above_limit", int(sign))


def continuants(coefficients):
    p_prev, p = 1, coefficients[0]
    q_prev, q = 0, 1
    result = [Q(p, q)]
    for a in coefficients[1:]:
        p_prev, p = p, a*p + p_prev
        q_prev, q = q, a*q + q_prev
        result.append(Q(p, q))
    return result


def fibonacci(records):
    f = [0, 1]
    for _ in range(12):
        f.append(f[-1] + f[-2])
    for k in range(2, 13):
        numerator, denominator = f[k:k+2]
        assert gcd(numerator, denominator) == 1
        a, b, coefficients = numerator, denominator, []
        while b:
            quotient, remainder = divmod(a, b)
            coefficients.append(quotient)
            a, b = b, remainder
        convergents = continuants(coefficients)
        length = len(convergents)
        bound = 2*(denominator.bit_length() - 1) + 1
        assert coefficients == [0] + [1]*(k-2) + [2]
        assert length == k <= bound
        assert convergents[-1] == Q(numerator, denominator)
        records.exact(f"fibonacci/{k:02d}", {
            "coefficients": coefficients, "convergents": list(map(str, convergents)),
            "witness": str(Q(numerator, denominator)), "length": length, "bound": bound,
            "length_over_bound": str(Q(length, bound)),
        })


if __name__ == "__main__":
    records = Records("suite1")
    phi = totients(100)
    assert [4*sum(phi[:m+1]) for m in (1, 2, 3, 6, 12, 24)] == [4, 8, 16, 48, 184, 720]
    symbolic(records)
    geometry(records, phi)
    densities(records, phi)
    fibonacci(records)
    records.write()
