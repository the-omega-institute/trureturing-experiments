"""Independent finite expectations for the exact concave supplier experiment."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import itertools
import json
import random

B = Path(__file__).parent
spec = importlib.util.spec_from_file_location('tent', B/'concave-tent.py')
tent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tent)
checks = 0


def expect(condition):
    global checks
    assert condition
    checks += 1


def independent_vertices(rows):
    constraints = [(F(1), F(0), F(0)), (F(0), F(1), F(0)),
                   (F(-1), F(-1), F(1))]
    constraints += [(F(a-c), F(b-c), F(c)) for a, b, c in rows]
    candidates = []
    for (a, b, c), (d, e, f) in itertools.combinations(constraints, 2):
        determinant = a*e-b*d
        if determinant == 0:
            continue
        x, y = (b*f-c*e)/determinant, (c*d-a*f)/determinant
        if all(u*x+v*y+w >= 0 for u, v, w in constraints):
            candidates.append((x, y))
    return bool(candidates and max(x for x, y in candidates) > 0
                and max(y for x, y in candidates) > 0)


cases = [([], True), ([(-1, -1, -1)], False), ([(-1, 0, 0)], False),
         ([(1, -1, 0), (-1, 1, 0), (0, 0, -1)], True),
         ([(1, 0, -1), (0, 1, -1), (-1, -1, 2)], True),
         ([(0, -1, 0), (0, 0, -1)], False)]
for rows, expected in cases:
    result = tent.feasible(rows)
    expect(result['admitted'] == expected)
    expect(independent_vertices(rows) == expected)
    if result['admitted']:
        a, b, g = map(F, result['weights'])
        expect(a > 0 and b > 0 and g >= 0 and a+b+g == 1)
        expect(all(aa*a+bb*b+cc*g >= 0 for aa, bb, cc in rows))

rng = random.Random(292)
for count in range(600):
    rows = [tuple(rng.randrange(-4, 5) for _ in range(3))
            for j in range(rng.randrange(1, 12))]
    answer = tent.feasible(rows)
    expect(answer['admitted'] == independent_vertices(rows))
    if answer['admitted']:
        a, b, g = map(F, answer['weights'])
        expect(a > 0 and b > 0 and g >= 0 and a+b+g == 1)
        expect(all(aa*a+bb*b+cc*g >= 0 for aa, bb, cc in rows))


def product(a, b):
    return [[sum((x*y for x, y in zip(row, col)), F())
             for col in zip(*b)] for row in a]


def action(a, x):
    return [sum((u*v for u, v in zip(row, x)), F()) for row in a]


J = [[F(x) for x in row] for row in
     [[1, 2, 0, 0], [2, 4, 0, 0], [0, 0, 4, 2], [0, 0, 2, 1]]]
v, one, w = list(map(F, [1, 2, 3, 4])), [F(1)]*4, list(map(F, [1, 2, 2, 1]))
t = list(map(F, [0, F(2, 3), F(2, 3), 0]))
for qscale, mscale in [(F(2, 5), F(32, 5)), (F(39, 100), F(2313441, 400000))]:
    Q = [[qscale*x for x in row] for row in J]
    R = product(Q, Q)
    M = [[2*abs(x) for x in row] for row in product(R, R)]
    expect(M == [[mscale*x for x in row] for row in J])
    b, c = action(M, one), action(M, v)
    h = [min((ci-bi)/F(3, 2), (4*bi-ci)/F(3, 2))
         for bi, ci in zip(b, c)]
    expect(action(M, t) == h)
    expect(all(64*wi-2*mi >= 0 for wi, mi in zip(w, action(M, w))))
    if qscale == F(39, 100):
        expect(all(64*wi-2*mi > 0 for wi, mi in zip(w, action(M, w))))
    expect(max(b) > 32)
    expect(M == [list(reversed(row)) for row in reversed(M)])
    # Reversal preserves feasibility; the average of an affine weight and
    # its reversal is a positive constant. The previous comparison excludes it.
    rows = []
    for vi, bi, ci, hi in zip(v, b, c, h):
        ti = min((vi-1)/F(3, 2), (4-vi)/F(3, 2))
        aa = 64*(vi-1)-2*(ci-bi)
        bb = 64*(4-vi)-2*(4*bi-ci)
        cc = 64*ti-2*hi
        lcm = aa.denominator*bb.denominator*cc.denominator
        rows.append(tuple(int(z*lcm) for z in (aa, bb, cc)))
    expect(tent.feasible(rows)['admitted'])

# A dense positive Hermitian realization retains the strict separation.
Q = [[F(39, 100)*x+F(1, 1000) for x in row] for row in J]
R = product(Q, Q)
M = [[2*x for x in row] for row in product(R, R)]
b, c = action(M, one), action(M, v)
h = [min((ci-bi)/F(3, 2), (4*bi-ci)/F(3, 2)) for bi, ci in zip(b, c)]
slacks = [64*wi-2*(bi+F(3, 2)*hi) for wi, bi, hi in zip(w, b, h)]
expect(min(x for row in M for x in row) > 0)
expect(min(slacks) > 0 and max(b) > 32)
expect(M == [list(reversed(row)) for row in reversed(M)])
expect(slacks == list(map(F, ['16862955447/3125000000', '8641264283/781250000',
                              '8641264283/781250000', '16862955447/3125000000'])))

# The row-wise sharpness statement requires supported knots. Enumerate every
# two-atom moment distribution independently to verify the actual supremum.
support = [F(1), F(2), F(3), F(4)]
for knot in [F(2), F(3), F(5, 2)]:
    values = [min((x-1)/(knot-1), (4-x)/(4-knot)) for x in support]
    for numerator in range(3, 13):
        mean = F(numerator, 3)
        if not 1 <= mean <= 4:
            continue
        candidates = [y for x, y in zip(support, values) if x == mean]
        for i, j in itertools.combinations(range(4), 2):
            if support[i] <= mean <= support[j]:
                alpha = (support[j]-mean)/(support[j]-support[i])
                candidates.append(alpha*values[i]+(1-alpha)*values[j])
        upper = min((mean-1)/(knot-1), (4-mean)/(4-knot))
        expect(max(candidates) <= upper)
        if knot in support:
            expect(max(candidates) == upper)
    if knot == F(5, 2):
        expect(max(values) == F(2, 3))  # mean=5/2: exact hull is 2/3, Jensen is1.

report = dict(status='pass', assertions=checks, random_halfplane_systems=600,
              exact_boundary_systems=len(cases), independently_enumerated_vertices=True,
              hermitian_realizable_separations=3,
              dense_positive_separation_residuals=list(map(str, slacks)),
              unsupported_knot_sharpness_claim_rejected=True,
              Lean_verified=False,
              implementation_sha256=hashlib.sha256((B/'concave-tent.py').read_bytes()).hexdigest())
(B/'concave-diagnostics.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
