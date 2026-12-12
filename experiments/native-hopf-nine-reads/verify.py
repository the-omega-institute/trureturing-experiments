"""Verify the nine fixed norm-three Hopf readouts with integer interval bounds.

Run with Python 3. An unclosed chart raises an error.
The expected output is: Verified 192 continuous cases in 108720 dyadic boxes.
"""

from itertools import combinations, product

DESIGN = (
    ((0, 1, -1, 1), (0, 1, 1, -1), (1, -1, -1, 0)),
    ((0, 1, -1, -1), (0, 1, 1, -1), (1, 0, -1, 1)),
    ((1, -1, 1, 0), (1, 0, -1, -1), (1, 1, -1, 0)),
)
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


def projections(grade, left, shift, right):
    results = []
    for axis, preparations in enumerate(DESIGN):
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


for preparations in DESIGN:
    for n in range(3):
        patterns = [tuple(y[n]*y[k] for k in range(3) if k != n)
                    for p in preparations for y in [sandwich(p, BASIS[n+1][1:])]]
        assert len(set(patterns)) == 3
        assert any(a == tuple(-x for x in b) for a, b in combinations(patterns, 2))

primes = (2, 3, 5, 7, 11, 13)
addresses = ((65, 14, 39), (33, 14, 77), (91, 35, 10))
for requests, axis_addresses in zip(DESIGN, addresses):
    for ray, address in zip(requests, axis_addresses):
        signs = tuple(1 if address % p == 0 else -1 for p in primes)
        left, right = signs[:3], signs[3:]
        assert left[0]*left[1]*left[2] == right[0]*right[1]*right[2]
        result = multiply(multiply((1, *left), (0, 1, 1, 1)),
                          (1, *(-v for v in right)))
        assert result in (tuple(4*v for v in ray), tuple(-4*v for v in ray))

cases, boxes = 0, 0
for grade, left, shift, right in product((1, 2), SIGNS, range(3), SIGNS):
    base = projections(grade, left, shift, right)
    assert min(form[0] for form in base) <= -7
    late = tuple(tuple(a+b for a, b in zip(form, CAP)) for form in base)
    for forms, cap in ((base, CAP), (late, tuple(-v for v in CAP))):
        for fixed in range(4):
            boxes += cover(forms, cap, fixed)
        cases += 1
print(f"Verified {cases} continuous cases in {boxes} dyadic boxes")
