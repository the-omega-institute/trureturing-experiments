#!/usr/bin/env python3
"""The chained Bell quantity on the singlet when all directions are rational unit vectors of bounded denominator.

Setting of chain_rays.py: I = 1 - margin/2, margin = (1 - cos theta_L) - sum_i (1 - cos theta_i),
at most K chain steps.  Here all 2n measurement directions are rational unit vectors in
one common frame, written in lowest terms with denominator at most C:

  plane: (a/c, b/c) with a^2 + b^2 = c^2, c <= C (all in one plane);
  space: (a, b, c)/d with a^2 + b^2 + c^2 = d^2, d <= C.

Every chain of such directions is a configuration, so no realisability condition is
needed.  The cost of a step is 1 - p.q.  Let L be the least common multiple of the
denominators that occur and D = L^2; then D (1 - p.q) is an integer for every pair, and
the program runs the shortest-path search on these integers, so every comparison is exact.

The search: for a start s, layered Bellman-Ford with at most K steps (a step from a
point to itself costs 0, so "at most"), then margin(s) = max_t D(1 - s.t) - dist_K(t).
The point sets are invariant under signed permutations of the coordinates, which keep
all costs, so s runs over the points with coordinates in decreasing order and >= 0.
This is an exhaustive search over all chains; the result is the exact optimum.  The
optimal chain is rebuilt from the layers and its margin recomputed with fractions.

Integers: space uses int64; the program asserts that K * 2D + 2D stays below 2^62.  The
plane uses Python integers in numpy object arrays, because L grows faster there.

 1. vectors.plane_K35: C = 5, 13, 17, 25, 29, 37, 38, 39, 40, 41, 65.
 2. vectors.space_K35: C = 3, 5, 7, ..., 21.
 3. closed_form.gap_sum_plane: a closed form for the plane (hand derivation).  For a finite
    set of directions closed under taking the orthogonal polarization, the claim is that the
    smallest I with no step limit is the sum of sin^2 of the polarization gaps between
    neighbouring directions over a quarter turn of polarization, attained exactly when 2n is
    at least the number of gaps.  In the plane the polarization angle is half the angle of
    (a/c, b/c), so a quarter turn of polarization is a half turn of the vector, and the cost
    of neighbours p, q is sin^2(Delta/2) = (1 - p.q)/2.  The program does not use the
    argument.  For C = 5, 13, 17, 25, 29, 41 it sorts the points by angle, takes the half
    turn [0, 180] degrees and adds the costs exactly: G(C), the number of gaps and the
    smallest n = ceil(gaps / 2).  It asserts that G(C) equals the exact I of
    vectors.plane_K35 (K = 35 is n = 18, at least the smallest n for these C).  For
    C = 5, 13, 17 an exact dynamic programme over all starts with exactly 2n - 1 steps
    (a step to the same point allowed) plus the closing term (1 + p.q)/2, for n = 2 to the
    smallest n + 1, gives G(C) exactly from the smallest n on and a strictly larger value
    below.  Any failure fails the check.

Needs numpy.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

import numpy as np

RESULT = {}
FAILED = []
K = 35


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def plane(C):
    P = set()
    for c in range(1, C + 1):
        for a in range(c + 1):
            b = math.isqrt(c * c - a * a)
            if b * b == c * c - a * a and math.gcd(math.gcd(a, b), c) == 1:
                for sa, sb in itertools.product((1, -1), repeat=2):
                    P.add((sa * a, sb * b, 0, c))
    return sorted(P)


def space(C):
    P = set()
    for d in range(1, C + 1):
        for a in range(d + 1):
            for b in range(d + 1):
                r = d * d - a * a - b * b
                if r < 0:
                    break
                c = math.isqrt(r)
                if c * c == r and math.gcd(math.gcd(a, b), math.gcd(c, d)) == 1:
                    for sa, sb, sc in itertools.product((1, -1), repeat=3):
                        P.add((sa * a, sb * b, sc * c, d))
    return sorted(P)


def search(P, exact_int64):
    L = 1
    for p in P:
        L = L * p[3] // math.gcd(L, p[3])
    D = L * L
    n = len(P)
    W = [[D - (p[0] * q[0] + p[1] * q[1] + p[2] * q[2]) * (D // (p[3] * q[3])) for q in P] for p in P]
    if exact_int64:
        BIG = 1 << 62
        assert (K + 1) * 2 * D < BIG and BIG + 2 * D < 1 << 63
        W = np.array(W, dtype=np.int64)
    else:
        BIG = (K + 1) * 2 * D + 1
        W = np.array(W, dtype=object)
    assert all(W[i, i] == 0 for i in range(n)) and all(W[i, j] >= 0 for i in range(n) for j in range(n))
    starts = [i for i, p in enumerate(P) if p[0] >= p[1] >= p[2] >= 0]
    best = None
    for s in starts:
        d = np.full(n, BIG, dtype=W.dtype)
        d[s] = 0
        layers = [d]
        for _ in range(K):
            nd = (d[:, None] + W).min(axis=0)
            if all(nd == d):
                break
            d = nd
            layers.append(d)
        gain = W[s] - d
        t = int(np.argmax(gain))
        if best is None or gain[t] > best[0]:
            best = (gain[t], s, t, layers)
    g, s, t, layers = best
    path, cur = [t], t
    for k in range(len(layers) - 1, 0, -1):
        prev = int(np.argmin(layers[k - 1] + W[:, cur]))
        assert layers[k - 1][prev] + W[prev, cur] == layers[k][cur]
        if prev != cur:
            path.append(prev)
        cur = prev
    assert cur == s
    if path[-1] != s:
        path.append(s)
    path.reverse()

    def cost(p, q):
        return 1 - Fr(p[0] * q[0] + p[1] * q[1] + p[2] * q[2], p[3] * q[3])

    margin = cost(P[s], P[t]) - sum((cost(P[path[i]], P[path[i + 1]]) for i in range(len(path) - 1)), Fr(0))
    assert margin == Fr(int(g), D) and len(path) - 1 <= K
    fmt = lambda p: "(%d,%d,%d)/%d" % p
    return {"C": None, "points": n, "start_representatives": len(starts), "margin": str(margin),
            "I": str(1 - margin / 2), "I_decimal": "%.6f" % float(1 - margin / 2),
            "chain_steps": len(path) - 1, "start": fmt(P[s]), "end": fmt(P[t])}


PLANE = {5: ("0.440000", 12), 13: ("0.255385", 20), 17: ("0.226425", 28), 25: ("0.164887", 36),
         29: ("0.139869", 44), 37: ("0.133882", 52), 38: ("0.133882", 52), 39: ("0.133882", 52),
         40: ("0.133882", 52), 41: ("0.106564", 60), 65: ("0.082392", 92)}
ok = True
rows = []
for C, (dec, npts) in PLANE.items():
    row = search(plane(C), False)
    row["C"] = C
    ok &= (row["I_decimal"], row["points"]) == (dec, npts)
    rows.append(row)
ok &= rows[0]["I"] == "11/25"
check("vectors.plane_K35", ok, {"K": K, "rows": rows})
plane_I = {row["C"]: Fr(row["I"]) for row in rows}


def half_turn_gaps(C):
    P = sorted({(a, b, c) for a, b, _, c in plane(C)}, key=lambda p: math.atan2(p[1], p[0]) % (2 * math.pi))
    half = [p for p in P if p[1] > 0 or (p[1] == 0 and p[0] > 0)] + [(-1, 0, 1)]
    assert half[0] == (1, 0, 1) and len(half) == len(P) // 2 + 1
    return [(1 - Fr(p[0] * q[0] + p[1] * q[1], p[2] * q[2])) / 2 for p, q in zip(half, half[1:])]


ok = True
gap_rows = {}
for C in (5, 13, 17, 25, 29, 41):
    gaps = half_turn_gaps(C)
    G = sum(gaps, Fr(0))
    n_min = (len(gaps) + 1) // 2
    row = {"G": str(G), "G_decimal": "%.6f" % float(G), "gaps": len(gaps), "smallest_n": n_min,
           "equals_plane_K35_I": G == plane_I[C]}
    ok &= G == plane_I[C] and n_min <= 18
    if C in (5, 13, 17):
        P = [(a, b, c) for a, b, _, c in plane(C)]
        N = len(P)
        dot = [[Fr(p[0] * q[0] + p[1] * q[1], p[2] * q[2]) for q in P] for p in P]
        step = [[(1 - x) / 2 for x in r] for r in dot]
        best = {}
        for s0 in range(N):
            f = step[s0][:]                               # exactly one step from s0
            for k in range(2, 2 * (n_min + 1)):
                f = [min(f[u] + step[u][v] for u in range(N)) for v in range(N)]
                if k % 2 == 1:                            # k = 2n - 1 steps, then the closing term
                    n = (k + 1) // 2
                    val = min(f[v] + (1 + dot[s0][v]) / 2 for v in range(N))
                    best[n] = val if n not in best else min(best[n], val)
        ok &= sorted(best) == list(range(2, n_min + 2))
        ok &= all((best[n] == G) if n >= n_min else (best[n] > G) for n in best)
        row["dynamic_programme_minimum_by_n"] = {str(n): "%.6f" % float(v) for n, v in sorted(best.items())}
        row["dynamic_programme_equal_from_n"] = min((n for n in best if best[n] == G), default=None)
    gap_rows[str(C)] = row
check("closed_form.gap_sum_plane", ok, gap_rows)

SPACE = {3: ("0.500000", 30), 5: ("0.366667", 54), 7: ("0.262041", 102), 9: ("0.187851", 174),
         11: ("0.168222", 246), 13: ("0.155502", 318), 15: ("0.122262", 414), 17: ("0.118251", 510),
         19: ("0.103071", 630), 21: ("0.092210", 822)}
ok = True
rows = []
for C, (dec, npts) in SPACE.items():
    row = search(space(C), True)
    row["C"] = C
    ok &= (row["I_decimal"], row["points"]) == (dec, npts)
    rows.append(row)
check("vectors.space_K35", ok, {"K": K, "rows": rows})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
