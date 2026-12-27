"""Second reader: own tracker (track.py) against own brute force (exact), n = 3, 4, 5, random half-spaces, criterion "affine 3x3 matrix
positive definite" (a convex condition).  Degenerate instances are detected and counted, not hidden.
Mutations that must be caught: (m1) no edges at cut-off bad vertices, (m2) signs dropped from the identification of a
crossing point (two different points merged)."""
import random
from fractions import Fraction as Fr
from itertools import combinations, product
import track as T

rng = random.Random(4242)


def solve(M, b):
    n = len(M)
    A = [[Fr(x) for x in r] + [Fr(y)] for r, y in zip(M, b)]
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None:
            return None
        A[k], A[p] = A[p], A[k]
        A[k] = [x / A[k][k] for x in A[k]]
        for i in range(n):
            if i != k and A[i][k]:
                f = A[i][k]
                A[i] = [x - f * y for x, y in zip(A[i], A[k])]
    return [A[i][n] for i in range(n)]


def instance(n):
    Ms = []
    for _ in range(n):
        R = [[rng.randint(-5, 5) for _ in range(3)] for _ in range(3)]
        Ms.append([[R[i][j] + R[j][i] for j in range(3)] for i in range(3)])
    c0 = rng.randint(8, 24)

    def good(N, den):
        M = [[(c0 * den if i == j else 0) + sum(N[k] * Ms[k][i][j] for k in range(n)) for j in range(3)] for i in range(3)]
        m1 = M[0][0]; m2 = M[0][0] * M[1][1] - M[0][1] ** 2
        m3 = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] ** 2) - M[0][1] * (M[0][1] * M[2][2] - M[1][2] * M[0][2])
              + M[0][2] * (M[0][1] * M[1][2] - M[1][1] * M[0][2]))
        return m1 > 0 and m2 > 0 and m3 > 0
    rows = {}
    for k in range(rng.randint(2, 5)):
        a = [rng.randint(-9, 9) for _ in range(n)]
        if not any(a):
            a[0] = 1
        q = rng.randint(3, 11)
        rows["h%d" % k] = ([q * x for x in a], rng.randint(-4 * n, 8 * n))
    return good, rows


def brute(n, rows, good):
    cons = []
    for m in range(n):
        for s in (1, -1):
            a = [0] * n; a[m] = s
            cons.append((a, 1))
    cons += list(rows.values())
    pts = {}
    for S in combinations(range(len(cons)), n):
        x = solve([cons[l][0] for l in S], [cons[l][1] for l in S])
        if x is None:
            continue
        sl = [b - sum(p * q for p, q in zip(a, x)) for a, b in cons]
        if min(sl) >= 0:
            pts[tuple(x)] = sum(1 for v in sl if v == 0)
    from math import lcm
    bad = set(); degbad = False; degany = False
    for x, k in pts.items():
        den = 1
        for v in x:
            den = lcm(den, v.denominator)
        if k > n:
            degany = True
        if not good([int(v * den) for v in x], den):
            bad.add(x)
            if k > n:
                degbad = True
    return bad, degbad, degany, len(pts)


def track(n, rows, good, mutate=0):
    P = T.Poly(n, rows)
    cur = {}
    for s in product((-1, 1), repeat=n):
        if not good(list(s), 1):
            cur[(s, ())] = (list(s), 1)
    act = []
    for name in rows:
        if mutate == 1:
            cur = {k: v for k, v in cur.items() if T.slack(rows[name], *v) > 0}
        if mutate == 2:
            # wrong identification: drop the signs of the fixed coordinates when removing duplicates
            full = T.add_halfspace(P, act, cur, name, good)
            seen = set(); out = {}
            for k, v in full.items():
                key = (tuple(abs(z) for z in k[0]), k[1])
                if name in k[1]:
                    if key in seen:
                        continue
                    seen.add(key)
                out[k] = v
            cur = out
        else:
            cur = T.add_halfspace(P, act, cur, name, good)
        act.append(name)
    return {tuple(Fr(x, d) for x in N) for N, d in cur.values()}


cnt = dict(tested=0, equal=0, skipped=0, raised_without_bad_degeneracy=0, final_deg_good=0)
nb = nv = 0; mut = {1: [0, 0], 2: [0, 0]}
for it in range(700):
    n = (3, 4, 5)[it % 3]
    good, rows = instance(n)
    bad, degbad, degany, npts = brute(n, rows, good)
    try:
        tb = track(n, rows, good)
    except T.Degenerate:
        cnt["skipped"] += 1
        continue
    cnt["tested"] += 1
    if degany:
        cnt["final_deg_good"] += 1
    assert not degbad
    if tb == bad:
        cnt["equal"] += 1
    else:
        print("MISMATCH", n, rows)
    nb += len(bad); nv += npts
    for mu in (1, 2):
        try:
            tm = track(n, rows, good, mutate=mu)
            mut[mu][0] += 1; mut[mu][1] += tm != bad
        except T.Degenerate:
            pass
print(cnt, "vertices", nv, "bad", nb)
print("mutation 1 (no edges at cut-off bad vertices): wrong on %d of %d" % (mut[1][1], mut[1][0]))
print("mutation 2 (signs dropped in the identification): wrong on %d of %d" % (mut[2][1], mut[2][0]))
print("RESULT: as stated" if cnt["tested"] == cnt["equal"] and mut[1][1] and mut[2][1] else "RESULT: FAIL")
