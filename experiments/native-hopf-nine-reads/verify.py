"""Verify the nine fixed norm-three Hopf readouts with integer interval bounds.

Run with Python 3. An unclosed chart raises an error.
Use --four-preparations to check the four-ray design and the three-ray lower bound.
"""

from argparse import ArgumentParser
from itertools import combinations, product

DESIGN = (
    ((0, 1, -1, 1), (0, 1, 1, -1), (1, -1, -1, 0)),
    ((0, 1, -1, -1), (0, 1, 1, -1), (1, 0, -1, 1)),
    ((1, -1, 1, 0), (1, 0, -1, -1), (1, 1, -1, 0)),
)
ADDRESSES = ((65, 14, 39), (33, 14, 77), (91, 35, 10))
FOUR_PREPARATIONS = (
    ((0, 1, 1, -1), (1, -1, 1, 0), (1, 0, -1, -1)),
    ((0, 1, 1, -1), (1, -1, 1, 0), (1, 1, 0, 1)),
    ((0, 1, 1, -1), (1, 0, -1, -1), (1, 1, 0, 1)),
)
FOUR_ADDRESSES = ((14, 91, 35), (14, 91, 21), (14, 35, 21))
SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
BASIS = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
PAIRS = tuple((i, j) for i in range(4) for j in range(i, 4))
CAP = (7, 0, 0, 0, -9, 0, 0, -9, 0, -9)


def multiply(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def sandwich(q, v):
    return multiply(multiply(q, (0, *v)), (q[0], *(-x for x in q[1:])))[1:]


def polynomial(evaluate):
    diagonal = tuple(evaluate(e) for e in BASIS)
    return tuple(diagonal[i] if i == j else (
        evaluate(tuple(a+b for a, b in zip(BASIS[i], BASIS[j]))) - diagonal[i] - diagonal[j]
    ) for i, j in PAIRS)


def projections(design, grade, left, shift, right):
    results = []
    for axis, preparations in enumerate(design):
        n = (axis-shift) % 3
        m = (n-grade) % 3
        for p in preparations:
            y = sandwich(p, BASIS[1+n][1:])
            z = sandwich(p, BASIS[1+m][1:])
            def evaluate(q):
                v = sandwich(q, z)
                return right[n]*sum(y[i]*left[i]*v[(i-grade)%3] for i in range(3))
            results.append(polynomial(evaluate))
    return tuple(results)


def monomial_intervals(box):
    intervals = []
    for i, j in PAIRS:
        a, b = box[i]
        c, d = box[j]
        if i == j:
            lo = 0 if a <= 0 <= b else min(a*a, b*b)
            hi = max(a*a, b*b)
        else:
            values = (a*c, a*d, b*c, b*d)
            lo, hi = min(values), max(values)
        intervals.append((lo, hi))
    return intervals


def upper(coefficients, intervals):
    return sum(coefficient * (hi if coefficient > 0 else lo)
               for coefficient, (lo, hi) in zip(coefficients, intervals))


def cover(forms, cap, fixed):
    queue = [(tuple((1, 1) if i == fixed else (-1, 1) for i in range(4)), 0)]
    visited = 0
    while queue:
        box, depth = queue.pop()
        visited += 1
        intervals = monomial_intervals(box)
        if upper(cap, intervals) < 0 or any(upper(form, intervals) <= 0 for form in forms):
            continue
        if depth >= 20:
            raise AssertionError((fixed, box, depth))
        parts = []
        for lo, hi in box:
            parts.append(((2*lo, lo+hi), (lo+hi, 2*hi)) if lo != hi else ((2*lo, 2*hi),))
        queue.extend((child, depth+1) for child in product(*parts))
    return visited


def verify_design(design, addresses):
    primes = (2, 3, 5, 7, 11, 13)
    for preparations, axis_addresses in zip(design, addresses):
        for ray, address in zip(preparations, axis_addresses):
            signs = tuple(1 if address % p == 0 else -1 for p in primes)
            left, right = signs[:3], signs[3:]
            assert left[0]*left[1]*left[2] == right[0]*right[1]*right[2]
            result = multiply(multiply((1, *left), (0, 1, 1, 1)),
                              (1, *(-v for v in right)))
            assert result in (tuple(4*v for v in ray), tuple(-4*v for v in ray))
        for n in range(3):
            columns = [sandwich(p, BASIS[n+1][1:]) for p in preparations]
            patterns = [tuple(y[n]*y[k] for k in range(3) if k != n) for y in columns]
            assert len(set(patterns)) == 3
            assert any(a == tuple(-x for x in b) for a, b in combinations(patterns, 2))

    cases, boxes = 0, 0
    for grade, left, shift, right in product((1, 2), SIGNS, range(3), SIGNS):
        base = projections(design, grade, left, shift, right)
        assert min(form[0] for form in base) <= -7
        late = tuple(tuple(a+b for a, b in zip(form, CAP)) for form in base)
        for forms, cap in ((base, CAP), (late, tuple(-v for v in CAP))):
            for fixed in range(4):
                boxes += cover(forms, cap, fixed)
            cases += 1
    print(f"Verified {cases} continuous cases in {boxes} dyadic boxes")


def projective(q):
    orientation = next(value for value in q if value)
    return tuple(orientation * value for value in q)


def verify_three_preparation_obstruction():
    rays = sorted({projective(p) for p in product((-1, 0, 1), repeat=4) if p.count(0) == 1})
    orbit = {p: min(projective(multiply(p, unit)) for unit in BASIS) for p in rays}
    triples = {frozenset(s) for s in combinations(rays, 3) if len({orbit[p] for p in s}) == 3}
    assert len(triples) == 256

    # All witnesses fit the same plateau budget arccos(2 / sqrt(7)).
    columns = {p: tuple(sandwich(p, axis[1:]) for axis in BASIS[1:]) for p in rays}
    for vector in product((-1, 0, 1), repeat=3):
        if not any(vector):
            continue
        q = (2, *vector)
        norm = sum(v*v for v in q)
        assert 9*norm <= 16*q[0]**2 and 10*q[0]**2 <= 9*norm and norm <= 7
        transported = {p: tuple(sandwich(q, c) for c in cs) for p, cs in columns.items()}
        for grade, left, right in product((1, 2), SIGNS, SIGNS):
            joint_positive = set()
            for p, cs in columns.items():
                numerators = []
                for n in range(3):
                    shifted = transported[p][(n-grade) % 3]
                    inner = sum(cs[n][i] * left[i] * shifted[(i-grade) % 3] for i in range(3))
                    numerators.append(right[n] * inner)
                if min(numerators) > 0:
                    joint_positive.add(p)
            triples.difference_update(frozenset(s) for s in combinations(joint_positive, 3))
    assert not triples
    print("Excluded all 256 shared triples of preparations")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--four-preparations", action="store_true")
    args = parser.parse_args()
    if args.four_preparations:
        assert len({p for row in FOUR_PREPARATIONS for p in row}) == 4
        verify_design(FOUR_PREPARATIONS, FOUR_ADDRESSES)
        verify_three_preparation_obstruction()
    else:
        verify_design(DESIGN, ADDRESSES)
