#!/usr/bin/env python3
"""The chained Bell quantity on the singlet when all directions lie on a finite projective circle.

Setting of chain_rays.py: I = 1 - margin/2 with margin = (1 - cos theta_L) - sum_i (1 - cos theta_i)
over at most K chain steps.  Here all 2n measurement directions lie in one plane, in one
common frame, at the points of the finite projective circle

    C([p:q]) = ((q^2 - p^2)/(p^2 + q^2), 2pq/(p^2 + q^2)),   gcd(p, q) = 1, max(|p|, |q|) <= M,

with [p:q] = [-p:-q].  The angle between C(a) and C(b) is twice the angle between the
vectors a and b, so 1 - cos = 2 d^2/(|a|^2 |b|^2) with d = a0 b1 - a1 b0, an exact rational.
A chain is a path s -> t through these points; the closing pair is (s, t).  Because all
points lie in one plane, every path is a configuration, and no realisability condition
is needed.

The program finds the largest margin by a min-plus matrix power (shortest paths with at
most K steps; the zero diagonal allows a direction to repeat, which is a step of cost 0).
Evidence level: the min-plus power and the choice of the best (s, t) are computed in
float64.  The program then rebuilds one optimal path and recomputes its margin with exact
rationals; it asserts that the float maximum and the exact value differ by less than 1e-9.
So the reported margin is attained exactly.  That no configuration exceeds it rests on the
float search: the rounding error of a sum of at most K float64 costs is far below 1e-9,
but there is no separate exact proof of optimality.

 1. circle.K35: K = 35 (n = 18), M = 13, 14, 15.
 2. circle.K600: K = 600 steps at most, M = 13, 14, 15.

Needs numpy.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import json
import math
import sys

import numpy as np

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def points(M):
    pts = set()
    for p in range(-M, M + 1):
        for q in range(-M, M + 1):
            if (p, q) == (0, 0) or math.gcd(p, q) != 1:
                continue
            pts.add((p, q) if q > 0 or (q == 0 and p > 0) else (-p, -q))
    return sorted(pts, key=lambda a: math.atan2(2 * a[0] * a[1], a[1] ** 2 - a[0] ** 2))


def cost(a, b):
    d = a[0] * b[1] - a[1] * b[0]
    return Fr(2 * d * d, (a[0] ** 2 + a[1] ** 2) * (b[0] ** 2 + b[1] ** 2))


def minplus(A, B):
    out = np.empty_like(A)
    for i in range(A.shape[0]):
        out[i] = np.min(A[i][:, None] + B, axis=0)
    return out


def run(M, K):
    P = points(M)
    n = len(P)
    W = np.array([[float(cost(a, b)) for b in P] for a in P])
    res, base, k = None, W.copy(), K
    while k:
        if k & 1:
            res = base if res is None else minplus(res, base)
        base = minplus(base, base)
        k >>= 1
    gain = W - res
    s, t = (int(x) for x in np.unravel_index(np.argmax(gain), gain.shape))
    layers = [np.full(n, np.inf)]
    layers[0][s] = 0.0
    for _ in range(K):
        layers.append(np.min(layers[-1][:, None] + W, axis=0))
    path, cur = [t], t
    for kk in range(K, 0, -1):
        cur = int(np.argmin(layers[kk - 1] + W[:, cur]))
        path.append(cur)
    path.reverse()
    walk = [path[0]]
    for x in path[1:]:
        if x != walk[-1]:
            walk.append(x)
    assert walk[0] == s and walk[-1] == t and len(walk) - 1 <= K
    margin = cost(P[s], P[t]) - sum((cost(P[walk[i]], P[walk[i + 1]]) for i in range(len(walk) - 1)), Fr(0))
    ok = abs(float(margin) - float(gain[s, t])) < 1e-9
    return ok, {"M": M, "points": n, "margin": str(margin), "margin_decimal": "%.6f" % float(margin),
                "I": str(1 - margin / 2), "I_decimal": "%.6f" % float(1 - margin / 2),
                "chain_steps": len(walk) - 1, "closing_pair": [list(P[s]), list(P[t])]}


CLAIMS = {35: {13: ("1.856676", "0.071662"), 14: ("1.858574", "0.070713"), 15: ("1.859600", "0.070200")},
          600: {13: ("1.929463", "0.035269"), 14: ("1.936211", "0.031894"), 15: ("1.943045", "0.028478")}}
NPOINTS = {13: 232, 14: 256, 15: 288}
for K in (35, 600):
    ok = True
    rows = []
    for M in (13, 14, 15):
        good, row = run(M, K)
        ok &= good and row["points"] == NPOINTS[M]
        ok &= (row["margin_decimal"], row["I_decimal"]) == CLAIMS[K][M]
        rows.append(row)
    check("circle.K%d" % K, ok, {"K": K, "rows": rows})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
