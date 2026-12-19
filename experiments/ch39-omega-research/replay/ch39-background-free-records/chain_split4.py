#!/usr/bin/env python3
"""The chained Bell quantity on the singlet when the directions are those of the edge-sum subdivision.

Construction.  The edge-sum subdivision splits a cell (a, b, c) of three integer vectors
into four cells,

    split4(a, b, c) = {(a, a+b, a+c), (a+b, b, b+c), (a+c, b+c, c), (a+b, b+c, c+a)},

without reducing the new vectors.  Starting from the root cell (e1, e2, e3), depth L has
4^L cells in one octant and C(2^L + 2, 2) distinct vertices.  Reading E, the depth-L
edge-sum direction set, takes as measurement directions either the vertices or the face
directions (the sum of the three vertices of a cell, divided by the gcd of its entries),
together with their images under the eight sign changes, so all eight octants.

Quantity.  As in chain_rays.py: I = 1 - margin/2, margin = (1 - cos theta_L) -
sum_i (1 - cos theta_i), at most K chain steps; a step of angle 0 costs nothing and is not
counted.  The directions are actual vectors, so every chain is a configuration.

Floats.  The program computes every inner product exactly as an integer and every cosine
as dot / sqrt(N N') with elementwise IEEE operations, so the floats do not depend on a
linear-algebra library.  The search is single-source Bellman-Ford with a step limit, from
one representative of each orbit of the 48 signed coordinate permutations (part b checks
that each set is closed under them, so every chain is the image of one that starts at a
representative).  "No limit" means: until no distance changes.

Guaranteed lower bound.  The float optimum is not a proof.  The program therefore runs the
same search again with every edge cost lowered by DELTA = 1e-12 (costs of nonzero steps are
above 2e-4, so they stay positive) and every closing term 1 - cos theta_L raised by DELTA.
Every float cost differs from the true cost by at most 8 u (u = 2^-53; one rounding each in
the square root, the product, the division and the subtraction, and a cosine below 1); every
addition in the search adds at most 4 u to a partial sum below 2.  So the float distance of
each path is below its true cost as long as one step's slack DELTA exceeds 12 u, and the
raised closing term is above the true one.  The program asserts 12 u < DELTA.  Then the I of
this second search is at most the true I of every chain, a lower bound on the true minimum.
For the reported chain the program recomputes I with 40 digits (mpmath) and asserts
lower bound <= recomputed I <= lower bound + 1e-9.

 a. construct.depths_0_to_4: vertex and cell counts, primitivity of the vertices, the
    primes dividing the squared norms of the vertices.
 b. directions.symmetry: each direction set is closed under the 48 signed permutations.
 c, d, g. chain.vertices_L*, chain.faces_L*: the smallest I for K = 35 and for no limit,
    the guaranteed lower bounds, the recomputed chain, its steps and its closing angle.
 e. chain.closed_form_L3_vertices: the 40-digit value equals
    8 - 6/sqrt10 - 14/sqrt50 - 16/sqrt65 - 10/sqrt26 to within 1e-30.
 f. chsh.*: the largest CHSH value over each set (floats), the four directions attaining
    it, recomputed with 40 digits; on the vertex sets (1,0,0), (0,1,0), (1,1,0), (1,-1,0)
    give 2 sqrt2.

Default run: L = 2, 3, 4, vertices and faces.  Needs numpy and mpmath.  Prints one JSON
document; exit status 0 on success.
"""
import itertools
import json
import math
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 40
RESULT = {}
FAILED = []
DELTA = 1e-12
U = 2.0 ** -53


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def cells(L):
    cs = [((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    for _ in range(L):
        nxt = []
        for a, b, c in cs:
            ab, bc, ca = add(a, b), add(b, c), add(c, a)
            nxt += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        cs = nxt
    return cs


def prime_factors(n):
    out, p = set(), 2
    while p * p <= n:
        while n % p == 0:
            out.add(p)
            n //= p
        p += 1
    if n > 1:
        out.add(n)
    return out


def directions(L, kind):
    base = set()
    for a, b, c in cells(L):
        if kind == "vertices":
            base.update((a, b, c))
        else:
            s = add(add(a, b), c)
            g = math.gcd(math.gcd(s[0], s[1]), s[2])
            base.add(tuple(x // g for x in s))
    out = set()
    for v in base:
        for sg in itertools.product((1, -1), repeat=3):
            out.add(tuple(s * x for s, x in zip(sg, v)))
    return sorted(out)


SIGNED_PERMS = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]


def mcos(u, v):
    return mp.mpf(sum(x * y for x, y in zip(u, v))) / mp.sqrt(sum(x * x for x in u) * sum(x * x for x in v))


# ---------- a. construction ----------
ok = True
rows = []
primes = {}
for L in range(5):
    cs = cells(L)
    verts = sorted({v for c in cs for v in c})
    ok &= len(cs) == 4 ** L and len(verts) == math.comb(2 ** L + 2, 2)
    ok &= all(math.gcd(math.gcd(*v[:2]), v[2]) == 1 for v in verts)
    ps = set()
    for v in verts:
        ps |= prime_factors(sum(x * x for x in v))
    primes[L] = sorted(ps)
    rows.append({"L": L, "cells": len(cs), "vertices": len(verts), "primes_of_squared_norms": primes[L]})
ok &= primes[3] == [2, 3, 5, 7, 11, 13]
ok &= not {31, 37, 47} & set(primes[4])
check("construct.depths_0_to_4", ok, rows)

# ---------- b. symmetry ----------
SETS = {(L, kind): directions(L, kind) for L in (2, 3, 4) for kind in ("vertices", "faces")}
ok = True
for D in SETS.values():
    S = set(D)
    ok &= all(tuple(s * v[p[i]] for i, s in enumerate(sg)) in S for v in D for p, sg in SIGNED_PERMS)
check("directions.symmetry", ok, {"%s_L%d" % (k, L): len(D) for (L, k), D in sorted(SETS.items())})


# ---------- c, d, g. chains ----------
def cosines(D):
    V = np.array(D, dtype=np.int64)
    dots = V @ V.T                                     # exact integers (no BLAS for int64)
    N = (V * V).sum(axis=1).astype(np.float64)
    return dots.astype(np.float64) / np.sqrt(N[:, None] * N[None, :])


def search(cost, closing, reps, K):
    """best (I, start, end) for at most K steps (K = None: until nothing changes)"""
    n = cost.shape[0]
    best = None
    for a in reps:
        d = np.full(n, np.inf)
        d[a] = 0.0
        k = 0
        while K is None or k < K:
            nd = (d[:, None] + cost).min(axis=0)
            k += 1
            if np.array_equal(nd, d):
                break
            d = nd
        assert K is not None or k < n + 2
        gain = closing[a] - d
        b = int(np.argmax(gain))
        val = 1 - gain[b] / 2
        if best is None or val < best[0]:
            best = (val, a, b)
    return best


def chain(cost, a, b, K):
    n = cost.shape[0]
    d = np.full(n, np.inf)
    d[a] = 0.0
    layers = [d]
    while K is None or len(layers) <= K:
        nd = (d[:, None] + cost).min(axis=0)
        if np.array_equal(nd, d):
            break
        d = nd
        layers.append(d)
    path, cur = [b], b
    for k in range(len(layers) - 1, 0, -1):
        if layers[k][cur] == layers[k - 1][cur]:
            continue
        prev = int(np.argmin(layers[k - 1] + cost[:, cur]))
        assert layers[k - 1][prev] + cost[prev, cur] == layers[k][cur]
        path.append(prev)
        cur = prev
    assert cur == a
    return path[::-1]


assert 12 * U < DELTA
CLAIM = {}
for (L, kind), D in sorted(SETS.items()):
    n = len(D)
    C = cosines(D)
    cost = 1.0 - C
    np.fill_diagonal(cost, 0.0)
    off = cost + np.eye(n) * 9
    assert off.min() > 1e-4                              # nonzero steps stay positive after DELTA
    closing = 1.0 - C
    reps = [i for i, v in enumerate(D) if v[0] >= v[1] >= v[2] >= 0]
    cost_lb = cost - DELTA
    np.fill_diagonal(cost_lb, 0.0)
    ok = True
    out = {"directions": n, "orbit_representatives": len(reps),
           "smallest_angle_deg": "%.4f" % math.degrees(math.acos(1 - off.min()))}
    for K in (35, None):
        val, a, b = search(cost, closing, reps, K)
        lb = search(cost_lb, closing + DELTA, reps, K)[0]
        path = chain(cost, a, b, K)
        I40 = 1 - ((1 - mcos(D[path[0]], D[path[-1]]))
                   - sum(1 - mcos(D[path[i]], D[path[i + 1]]) for i in range(len(path) - 1))) / 2
        ok &= mp.mpf(lb) <= I40 <= mp.mpf(lb) + mp.mpf("1e-9") and len(path) - 1 <= (K or n)
        CLAIM[(L, kind, K)] = I40
        out["K_35" if K else "no_limit"] = {
            "I_float": "%.12f" % val, "I_lower_bound": "%.12f" % lb, "I_chain_40_digits": mp.nstr(I40, 25),
            "chain_steps": len(path) - 1,
            "closing_angle_deg": mp.nstr(mp.degrees(mp.acos(mcos(D[path[0]], D[path[-1]]))), 12),
            "chain": [list(D[i]) for i in path]}
    check("chain.%s_L%d" % (kind, L), ok, out)

# ---------- e. closed form ----------
closed = 8 - 6 / mp.sqrt(10) - 14 / mp.sqrt(50) - 16 / mp.sqrt(65) - 10 / mp.sqrt(26)
check("chain.closed_form_L3_vertices", abs(CLAIM[(3, "vertices", None)] - closed) < mp.mpf("1e-30")
      and abs(CLAIM[(3, "vertices", 35)] - closed) < mp.mpf("1e-30"), {"value": mp.nstr(closed, 25)})

# ---------- f. CHSH ----------
for (L, kind), D in sorted(SETS.items()):
    n = len(D)
    C = cosines(D)
    reps = [i for i, v in enumerate(D) if v[0] >= v[1] >= v[2] >= 0]
    best = None
    for r in reps:
        plus = (C[:, r][:, None] + C)                     # (a, b2) -> a.b1 + a.b2 with b1 = rep r
        minus = (C[:, r][:, None] - C)
        S = plus.max(axis=0) + minus.max(axis=0)
        b2 = int(np.argmax(S))
        if best is None or S[b2] > best[0]:
            best = (float(S[b2]), r, b2, int(np.argmax(plus[:, b2])), int(np.argmax(minus[:, b2])))
    Sf, b1, b2, a1, a2 = best
    S40 = mcos(D[a1], D[b1]) + mcos(D[a1], D[b2]) + mcos(D[a2], D[b1]) - mcos(D[a2], D[b2])
    ok = abs(S40 - Sf) < 1e-12
    value = {"S_float": "%.12f" % Sf, "S_40_digits": mp.nstr(S40, 25),
             "b1_b2_a1_a2": [list(D[i]) for i in (b1, b2, a1, a2)]}
    if kind == "vertices":
        Q = [(1, 0, 0), (0, 1, 0), (1, 1, 0), (1, -1, 0)]
        T = mcos(Q[2], Q[0]) + mcos(Q[2], Q[1]) + mcos(Q[3], Q[0]) - mcos(Q[3], Q[1])
        ok &= all(q in set(D) for q in Q) and abs(T - 2 * mp.sqrt(2)) < mp.mpf("1e-35")
        ok &= abs(S40 - 2 * mp.sqrt(2)) < mp.mpf("1e-30")
    check("chsh.%s_L%d" % (kind, L), ok, value)

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
