#!/usr/bin/env python3
"""CHSH on the singlet when the four measurement directions are rational unit vectors.

S = a1.b1 + a1.b2 + a2.b1 - a2.b2 for unit vectors a1, a2, b1, b2 in three dimensions,
taken from a finite set of rational unit vectors (x, y, z)/d in lowest terms.

  reading C ("den C"): all rational unit vectors with denominator d <= C (d is odd).
  reading D ("amp M"): the directions of the rays P|0> + Q|1> with Gaussian integers P, Q,
      |P|, |Q| <= M, that is (2 Re(conj(P) Q), 2 Im(conj(P) Q), |P|^2 - |Q|^2)/(|P|^2 + |Q|^2).

The largest S over a set is max over b1, b2 of |b1 + b2| + |b1 - b2| restricted to the
set: S(b1, b2) = max_a1 a1.(b1 + b2) + max_a2 a2.(b1 - b2).  Every symmetry of the set
(a signed permutation of the coordinates that maps the set to itself, found by the
program) maps a configuration to one with the same S, so b1 runs over orbit
representatives.

Two searches; every reported value is an exact rational.

 1. exact brute force (reading C, C <= 23): all coordinates are scaled to integers over
    the common denominator, so every S is an exact integer multiple of 1/L^2 (int64, no
    overflow for C <= 23).  Ladder: C = 1, 3, ..., 13 gives 2, 8/3, 14/5, 492/175,
    1244/441, 2515/891, 478/169, and 478/169 stays up to 23.
 2. pruned search for every configuration with S > 478/169.  S > T needs
    |b1.b2| < sqrt(1 - ((T^2 - 4)/4)^2), a1 within chord distance r1 of (b1 + b2)/|b1 + b2|
    with 1 - r1^2/2 = (T - |b1 - b2|)/|b1 + b2|, and a2 likewise.  The points are hashed
    into cubes of side h; the program asserts r1, r2 < h for every query, so the 27 cubes
    around a query contain every admissible point.  Floats only select candidates
    (margin 1e-9); each candidate is recomputed with exact rationals and kept only if
    S > 478/169 exactly.  For reading C the ladder above 478/169 follows from the largest
    denominator in each configuration: 4879/1725 at C = 69, 5706556/2017575 at C = 81 and
    9314/3293 at C = 89, unchanged to 101.  For reading D the maximum at M = 13, 14, 15 is
    70769392/25020765, 1930669784/682594965 and 20656/7303.
 3. with --full, an unpruned float search with exact recheck of the near-maximal pairs
    (as the brute force, but in float64) for C = 25, 27, ..., --brute-max, as a cross-check
    of the pruned search.

Default run: brute force to C = 23, pruned reading C to C = 101, reading D at M = 13.
With --full: also reading D at M = 14 and 15, and the unpruned search to C = 51.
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
FULL = "--full" in sys.argv


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


T = Fr(478, 169)


# ---------- point sets ----------

def sphere_points(d):
    out = set()
    for a in range(-d, d + 1):
        for b in range(-d, d + 1):
            r = d * d - a * a - b * b
            if r < 0:
                continue
            c = math.isqrt(r)
            if c * c == r:
                for cc in {c, -c}:
                    if math.gcd(math.gcd(a, b), math.gcd(cc, d)) == 1:
                        out.add((a, b, cc, d))
    return out


def den_points(C):
    pts = set()
    for d in range(1, C + 1, 2):
        pts |= sphere_points(d)
    return pts


def amp_points(M):
    G = [(a, b) for a in range(-M, M + 1) for b in range(-M, M + 1) if a * a + b * b <= M * M]
    pts = set()
    for P in G:
        for Q in G:
            if P == (0, 0) and Q == (0, 0):
                continue
            w = (P[0] * Q[0] + P[1] * Q[1], P[0] * Q[1] - P[1] * Q[0])     # conj(P) Q
            p2, q2 = P[0] ** 2 + P[1] ** 2, Q[0] ** 2 + Q[1] ** 2
            x, y, z, n = 2 * w[0], 2 * w[1], p2 - q2, p2 + q2
            g = math.gcd(math.gcd(x, y), math.gcd(z, n))
            pts.add((x // g, y // g, z // g, n // g))
    return pts


def symmetries(pts):
    """signed coordinate permutations that map the set onto itself"""
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            img = {tuple(signs[k] * p[perm[k]] for k in range(3)) + (p[3],) for p in pts}
            if img == pts:
                out.append((perm, signs))
    return out


def representatives(pts, syms):
    reps = []
    for p in pts:
        imgs = [tuple(signs[k] * p[perm[k]] for k in range(3)) + (p[3],) for perm, signs in syms]
        if p == max(imgs):
            reps.append(p)
    return reps


def exact_S(b1, b2, a1, a2):
    v = lambda p: [Fr(c, p[3]) for c in p[:3]]
    dot = lambda p, q: sum(x * y for x, y in zip(v(p), v(q)))
    return dot(a1, b1) + dot(a1, b2) + dot(a2, b1) - dot(a2, b2)


def fmt(p):
    return "(%d,%d,%d)/%d" % p


# ---------- part 1: exact brute force for small C ----------

def brute_exact(C):
    pts = den_points(C)
    P = sorted(pts, key=lambda p: (p[3], p))
    L = 1
    for p in P:
        L = L * p[3] // math.gcd(L, p[3])
    V = np.array([[c * (L // p[3]) for c in p[:3]] for p in P], dtype=np.int64)
    assert 4 * L * L < 2 ** 63
    G = V @ V.T                                                   # exact: |entries| <= L^2
    reps = set(representatives(pts, symmetries(pts)))
    best, arg = None, None
    for i, p in enumerate(P):
        if p not in reps:
            continue
        s = (G + G[i][None, :]).max(axis=1) + (G[i][None, :] - G).max(axis=1)
        j = int(s.argmax())
        if best is None or s[j] > best:
            best, arg = int(s[j]), (i, j)
    i, j = arg
    a1 = int((G[i] + G[j]).argmax())
    a2 = int((G[i] - G[j]).argmax())
    S = Fr(best, L * L)
    assert S == exact_S(P[i], P[j], P[a1], P[a2])
    return S, len(P), [fmt(P[i]), fmt(P[j]), fmt(P[a1]), fmt(P[a2])]


ladder = []
prev = None
for C in range(1, 24, 2):
    S, n, conf = brute_exact(C)
    if S != prev:
        ladder.append({"C": C, "points": n, "S_max": str(S), "b1_b2_a1_a2": conf})
        prev = S
want = [(1, "2"), (3, "8/3"), (5, "14/5"), (7, "492/175"), (9, "1244/441"), (11, "2515/891"), (13, "478/169")]
check("reading_c.brute_force", [(r["C"], r["S_max"]) for r in ladder] == want, {"largest_C": 23, "steps": ladder})


# ---------- part 2: pruned search for S > 478/169 ----------

def pruned(pts):
    P = sorted(pts, key=lambda p: (p[3], p))
    I = np.array(P, dtype=np.int64)
    V = I[:, :3] / I[:, 3:4]
    n = len(P)
    Tf = float(T)
    cmax = math.sqrt(1 - ((Tf * Tf - 4) / 4) ** 2) + 1e-9
    # largest chord radius over the admissible range of b1.b2, with 5% room
    rmax = 0.0
    for t in np.linspace(-cmax, cmax, 2001):
        lu, lw = math.sqrt(2 + 2 * t), math.sqrt(2 - 2 * t)
        for kappa in ((Tf - lw) / lu, (Tf - lu) / lw):
            if kappa <= 1:
                rmax = max(rmax, math.sqrt(max(0.0, 2 - 2 * kappa)))
    h = 1.05 * rmax + 1e-6
    K = np.floor((V + 1.5) / h).astype(np.int64)
    B = int(3.0 / h) + 3
    key = (K[:, 0] * B + K[:, 1]) * B + K[:, 2]
    order = np.argsort(key, kind="stable")
    skey = key[order]
    offs = [((dx * B) + dy) * B + dz for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]

    def near(Q):
        rows, idxs = [], []
        Kq = np.floor((Q + 1.5) / h).astype(np.int64)
        kq = (Kq[:, 0] * B + Kq[:, 1]) * B + Kq[:, 2]
        for o in offs:
            lo = np.searchsorted(skey, kq + o, "left")
            hi = np.searchsorted(skey, kq + o, "right")
            m = int((hi - lo).max()) if len(lo) else 0
            for r in range(m):
                okr = lo + r < hi
                rr = np.nonzero(okr)[0]
                rows.append(rr)
                idxs.append(order[lo[rr] + r])
        if not rows:
            return np.zeros(0, np.int64), np.zeros(0, np.int64)
        return np.concatenate(rows), np.concatenate(idxs)

    reps = set(representatives(pts, symmetries(pts)))
    found = {}
    worst_r = 0.0
    for i, p in enumerate(P):
        if p not in reps:
            continue
        t = V @ V[i]
        J = np.nonzero(np.abs(t) <= cmax)[0]
        if len(J) == 0:
            continue
        U = V[i][None, :] + V[J]
        W = V[i][None, :] - V[J]
        lu = np.linalg.norm(U, axis=1)
        lw = np.linalg.norm(W, axis=1)
        k1 = (Tf - lw) / lu
        k2 = (Tf - lu) / lw
        live = (k1 <= 1 + 1e-12) & (k2 <= 1 + 1e-12)
        if not live.any():
            continue
        J, U, W, lu, lw, k1, k2 = J[live], U[live], W[live], lu[live], lw[live], k1[live], k2[live]
        r = np.sqrt(np.maximum(0.0, 2 - 2 * np.minimum(k1, k2)))
        worst_r = max(worst_r, float(r.max()))
        assert (r < h).all()
        r1, a1 = near(U / lu[:, None])
        r2, a2 = near(W / lw[:, None])
        if len(r1) == 0 or len(r2) == 0:
            continue
        d1 = (U[r1] * V[a1]).sum(1)
        d2 = (W[r2] * V[a2]).sum(1)
        keep1 = d1 > Tf - lw[r1] - 1e-9
        keep2 = d2 > Tf - lu[r2] - 1e-9
        r1, a1, d1 = r1[keep1], a1[keep1], d1[keep1]
        r2, a2, d2 = r2[keep2], a2[keep2], d2[keep2]
        for row in np.intersect1d(r1, r2):
            for x, dx in zip(a1[r1 == row], d1[r1 == row]):
                for y, dy in zip(a2[r2 == row], d2[r2 == row]):
                    if dx + dy > Tf - 1e-9:
                        conf = (P[i], P[int(J[row])], P[int(x)], P[int(y)])
                        S = exact_S(*conf)
                        if S > T:
                            found[conf] = S
    return found, n, len(reps), h, worst_r


def ladder_by_denominator(found):
    by = sorted(found.items(), key=lambda kv: (max(p[3] for p in kv[0]), -kv[1]))
    steps = []
    best = T
    for conf, S in by:
        if S > best:
            best = S
            steps.append({"C": max(p[3] for p in conf), "S_max": str(S), "b1_b2_a1_a2": [fmt(p) for p in conf]})
    return steps


CMAX = 101
found, n, nreps, h, worst = pruned(den_points(CMAX))
steps = ladder_by_denominator(found)
want = [(69, "4879/1725"), (81, "5706556/2017575"), (89, "9314/3293")]
check("reading_c.pruned_above_478_169",
      [(s["C"], s["S_max"]) for s in steps] == want and all(max(p[3] for p in c) >= 25 for c in found),
      {"largest_C": CMAX, "points": n, "b1_representatives": nreps, "cube_side": round(h, 6),
       "largest_query_radius": round(worst, 6), "configurations_above_478_169": len(found), "steps": steps})

amp_want = {13: "70769392/25020765", 14: "1930669784/682594965", 15: "20656/7303"}
amp = {}
for M in ((13, 14, 15) if FULL else (13,)):
    pts = amp_points(M)
    found, n, nreps, h, worst = pruned(pts)
    S, conf = max(((S, c) for c, S in found.items()), key=lambda t: t[0])
    amp[M] = {"points": n, "b1_representatives": nreps, "configurations_above_478_169": len(found),
              "S_max": str(S), "b1_b2_a1_a2": [fmt(p) for p in conf]}
check("reading_d.pruned_maximum", all(amp[M]["S_max"] == amp_want[M] for M in amp), {"M": amp})

# ---------- part 3 (--full): unpruned float search with exact recheck ----------
if FULL:
    BRUTE_MAX = 51
    for a in sys.argv:
        if a.startswith("--brute-max="):
            BRUTE_MAX = int(a.split("=")[1])
    rows = []
    for C in range(25, BRUTE_MAX + 1, 2):
        pts = den_points(C)
        P = sorted(pts, key=lambda p: (p[3], p))
        V = np.array([[c / p[3] for c in p[:3]] for p in P])
        G = V @ V.T
        reps = set(representatives(pts, symmetries(pts)))
        cand = []
        bestf = 0.0
        for i, p in enumerate(P):
            if p not in reps:
                continue
            s = np.empty(len(P))
            for k in range(0, len(P), 2000):
                blk = G[k:k + 2000]
                s[k:k + 2000] = (blk + G[i][None, :]).max(axis=1) + (G[i][None, :] - blk).max(axis=1)
            bestf = max(bestf, float(s.max()))
            for j in np.nonzero(s > bestf - 1e-9)[0]:
                cand.append((float(s[j]), i, int(j)))
        exact = None
        for f, i, j in cand:
            if f < bestf - 1e-9:
                continue
            # exact maxima over a1 and a2 among the points within 1e-9 of the float maxima
            plus, minus = G[:, i] + G[:, j], G[:, i] - G[:, j]
            Z = (0, 0, 0, 1)                                      # the zero vector
            S1 = max(exact_S(P[i], P[j], P[k], Z) for k in np.nonzero(plus > plus.max() - 1e-9)[0])
            S2 = max(exact_S(P[i], P[j], Z, P[k]) for k in np.nonzero(minus > minus.max() - 1e-9)[0])
            val = S1 + S2
            exact = val if exact is None or val > exact else exact
        rows.append({"C": C, "points": len(P), "S_max": str(exact)})
    pruned_value = lambda C: max([T] + [Fr(s["S_max"]) for s in steps if s["C"] <= C])
    check("reading_c.unpruned_cross_check", all(Fr(r["S_max"]) == pruned_value(r["C"]) for r in rows),
          {"C_range": [25, BRUTE_MAX], "rows": rows})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
