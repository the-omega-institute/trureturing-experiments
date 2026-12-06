"""Classify the exact conditional native rows for all 66 hidden phase pairs.

Run alongside the archived one-hidden-phase and odd-zero replays.
In this replay Q is four times the conditional mean.
"""

import ast
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent


def mul(p, q):
    a, x, y, z = p
    b, u, v, w = q
    return (a*b-x*u-y*v-z*w,
            a*u+b*x+y*w-z*v,
            a*v+b*y+z*u-x*w,
            a*w+b*z+x*v-y*u)


def numerator(word):
    a, b, c, d = [(1, *word[k:k+3]) for k in (0, 3, 6, 9)]
    left, right = mul(c, a), mul(d, b)
    return tuple(-(left[0]*right[k]+right[0]*left[k]) for k in (1, 2, 3))


def native(word):
    n = numerator(word)
    assert all(v % 8 == 0 for v in n)
    return tuple(v//8 for v in n)


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def return_trace_numerator(left, right, spinor):
    # Trace of v -> (left*spinor)*v*conj(right*spinor), denominator 16.
    p, q = mul(left, spinor), conjugate(mul(right, spinor))
    return sum(mul(mul(p, tuple(int(k == j) for k in range(4))), q)[j]
               for j in range(4))


def orient(q):
    sign = -1 if q[2] < 0 else 1
    return tuple(sign * x for x in q)


def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])


def hull(points):
    points = sorted(set(points))
    if len(points) <= 1:
        return points
    lower, upper = [], []
    for seq, out in ((points, lower), (reversed(points), upper)):
        for p in seq:
            while len(out) >= 2 and cross(out[-2], out[-1], p) <= 0:
                out.pop()
            out.append(p)
    return lower[:-1]+upper[:-1]


def family(h, k):
    # 0-based word blocks a,b,c,d; coordinates 0=x,1=y,2=z.
    u, i = divmod(h, 3)
    v, j = divmod(k, 3)
    if u == v:
        return {(0, 1): 'A', (0, 2): 'B', (1, 2): 'F'}[(i, j)]
    if u % 2 != v % 2:
        return 'C'
    if i < 2 and j < 2 or i == j == 2:
        return 'D'
    return 'E' if 0 in (i, j) else 'G'


SIGNS = tuple(product((-1, 1), repeat=2))
EXPECTED = {
    'A': (4, {(0, 0), (-4, 0), (4, 0), (0, -4), (0, 4)}, 4, F(1, 2)),
    'B': (4, {(0, 0), (0, -4), (0, 4)} | {(2*x, 2*y) for x,y in SIGNS}, 4, F(1, 4)),
    'C': (5, set(product((-2, -1, 1, 2), repeat=2)), 4, F(1, 4)),
    'D': (6, {(0, 0)}, 1, F(0)),
    'E': (4, {(0, -2), (0, 0), (0, 2)}
          | {(4*x, 2*y) for x,y in SIGNS}
          | {(2*x, y) for x in (-1, 1) for y in (-3, -1, 1, 3)}, 6, F(9, 16)),
    'F': (4, {(0, 0), (-4, 0), (4, 0)} | {(2*x, 2*y) for x,y in SIGNS}, 4, F(1, 4)),
}
EXPECTED['G'] = (4, {(y,x) for x,y in EXPECTED['E'][1]}, 6, F(9, 16))


def main():
    # Load only the supplied function definitions, not their imports or main jobs.
    ns = {}
    for filename, name in [('matched-return-odd-zero.py', 'hamilton'),
                           ('matched-return-one-hidden-phase.py', 'normalized_row')]:
        tree = ast.parse((HERE / filename).read_text())
        node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
        exec(compile(ast.Module(body=[node], type_ignores=[]), filename, 'exec'), ns)
    words = tuple(product((-1, 1), repeat=12))
    rows = {word: native(word) for word in words}
    assert all(row == ns['normalized_row'](word) for word, row in rows.items())
    for word, row in rows.items():
        a, b, c, d = [(1, *word[k:k+3]) for k in (0, 3, 6, 9)]
        left, right = mul(c, a), mul(d, b)
        for i in range(3):
            plus = (1, *tuple(int(k == i) for k in range(3)))
            minus = conjugate(plus)
            # Unnormalized spinors suffice to extract this polynomial coefficient.
            # Raw trace difference is 4*w*b_i*x_i; trace numerator has scale 16.
            assert (return_trace_numerator(left, right, plus)
                    - return_trace_numerator(left, right, minus)) == 64*row[i]

    # Exact physical slope: tan(lambda/2)<3/50 and hence 2sqrt(2)*R/d<1/4.
    assert 1-F(405317, 30313442) > F(2491, 2509)**2
    assert 8*F(3, 50)**2 < F(1, 4)**2
    totals = Counter()
    completion_checks = 0
    for h, k in combinations(range(12), 2):
        counts = Counter()
        for word in words:
            if word[h] != -1 or word[k] != -1:
                continue
            completions = []
            for sh, sk in SIGNS:
                v = list(word)
                v[h], v[k] = sh, sk
                completions.append(rows[tuple(v)])
            q = tuple(sum(r[i] for r in completions) for i in range(3))
            zero = list(word)
            zero[h] = zero[k] = 0
            # Multi-affinity: average over hidden signs equals substitution by zero.
            assert tuple(F(v, 4) for v in q) == tuple(F(v, 8) for v in numerator(zero))
            completion_checks += 1
            counts[orient(q)] += 1
        assert sum(counts.values()) == 1024
        name = family(h, k)
        z, top, means, radius_sq = EXPECTED[name]
        assert max(q[2] for q in counts) == z
        assert {q[:2] for q in counts if q[2] == z} == top
        assert all(abs(q[0]) <= 8 and abs(q[1]) <= 8 for q in counts)
        assert all(q[2] == z or q[2] <= z-1 for q in counts)
        vertices = hull(top)
        if len(vertices) > 1:
            distances_sq = []
            for p, q in zip(vertices, vertices[1:]+vertices[:1]):
                # Distances for conditional mean coordinates (Q/4).
                distance_sq = F((p[0]*q[1]-p[1]*q[0])**2,
                                16*((p[0]-q[0])**2+(p[1]-q[1])**2))
                distances_sq.append(distance_sq)
            assert min(distances_sq) == radius_sq
        else:
            assert radius_sq == 0
        # Check every mean used by the constructive upper bounds exists.
        if name == 'A':
            selected = [(-4,0), (4,0), (0,-4), (0,4)]
        elif name in ('B', 'C', 'F'):
            selected = [(2*x,2*y) for x,y in SIGNS]
        elif name == 'D':
            selected = [(0,0)]
        else:
            selected = [(2*x,3*y) for x,y in SIGNS]
            if name == 'G':
                selected = [(y,x) for x,y in selected]
            # Two additional means average the two right/left (or top/bottom) rows.
            assert all(((4*x,2*y) if name == 'E' else (2*y,4*x)) in top
                       for x,y in SIGNS)
            assert F(9,13) > F(9,16)  # oblique edges of the six-mean hexagon
        assert all(p in top for p in selected)
        totals[name] += 1
    assert totals == Counter(A=4,B=4,C=36,D=10,E=4,F=4,G=4)
    assert completion_checks == 66*1024
    for name in sorted(totals):
        z, _, means, qsq = EXPECTED[name]
        print(f'{name}: {totals[name]} hidden pairs; doubled axial={F(z,2)}; '
              f'radius/w={F(z,4)}*d+sqrt({qsq})*R; minimum means={means}')
    print(f'PASS: 4096 native rows and {completion_checks} conditional classes; '
          'averaging/zero-substitution agree exactly.')


if __name__ == '__main__':
    main()
