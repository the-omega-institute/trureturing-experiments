#!/usr/bin/env python3
"""The chained quantity and a polarizer fan on the finite projective circle in one common frame.

Grid.  The points are the rays [p:q] with p, q coprime integers, max(|p|, |q|) <= M, and
[p:q] = [-p:-q].  The physical polarization angle of [p:q] is x = atan2(q, p) modulo pi.
For two points the angle satisfies

    sin^2(x1 - x2) = (p1 q2 - p2 q1)^2 / ((p1^2 + q1^2)(p2^2 + q2^2)),

a rational number, and cos^2 = 1 - sin^2 = (p1 p2 + q1 q2)^2 / ((p1^2 + q1^2)(p2^2 + q2^2)).
This is the point set of chain_circle.py written with half angles: C([p:q]) of that
program is the Bloch vector of the polarization x.

Two set-ups.
 - Chain (pairs).  The chained quantity of chain_rays.py with n settings per side is
   I = sum over the 2n - 1 chain pairs of sin^2(dx) + cos^2(dx_L) for the closing pair,
   since (1 - cos 2y)/2 = sin^2 y and (1 + cos 2y)/2 = cos^2 y.  A chain is a path through
   the grid; a step of angle 0 costs nothing, so "at most K steps" and "exactly K steps"
   give the same minimum.  The set-up assumes that the weights of the mixture of states
   do not depend on which pair is chosen.
 - Fan (one beam).  A photon passes polarizers at grid points y_0, ..., y_N in turn, with
   y_N orthogonal to y_0 (y_N = [-q:p] when y_0 = [p:q]).  The transmission is
   prod cos^2(dx), and the cost is the sum of -ln cos^2(dx).  The quantum value with N
   equal steps of pi/(2N) is -2N ln cos(pi/(2N)).  The set-up assumes that each photon
   leaving a polarizer is in the state of that polarizer's grid point, that the
   orthogonality of the first and last polarizer is given by a separate extinction
   measurement, and that the insertion loss is normalised by the arrangement with all
   polarizers parallel.

Guaranteed lower bounds.  Every weight w is replaced by the integer floor(w 2^60), computed
from the exact rational with Python integers, without floats.  For the fan, w is
s + s^2/2 with s = sin^2(dx): for 0 <= s < 1 the series -ln(1 - s) = s + s^2/2 + s^3/3 + ...
has positive terms, so -ln cos^2(dx) >= s + s^2/2.  An edge with s = 1 (orthogonal
neighbours) cannot be passed by a photon; it gets the sentinel weight 2^61.  The shortest
paths on these integer weights are exact: numpy int64 Floyd-Warshall for any number of
steps, and min-plus powers computed in row blocks for at most K steps.  Every weight is
below 2^61 and every distance below 2^62, so no sum overflows int64.  The integer length
of each path is at most 2^60 times the true cost of the same path, and the closing term
likewise, so (integer minimum) / 2^60 is at most the true minimum.  A sentinel edge only
adds a path, which can only lower the minimum, so the bound stays valid; the program also
checks that no reported fan path and no fan minimum uses one.

 1. grid.count: the number of points for M = 13, 14, 15, 16.
 2. chain.unlimited: the smallest I over all paths and endpoints.  (a) a path attaining the
    integer minimum, rebuilt from the distances, with its exact rational cost (fractions
    added step by step); (b) the guaranteed lower bound; (c) the difference, and the
    comparison with circle.K600 of chain_circle.expected.json (at most 600 steps,
    M = 13, 14, 15).  The true minimum lies between (b) and (a).
 3. chain.steps: at most K steps, K = 35, 45, 89, 90, 179 (K = 35, 89, 179 are n = 18, 45,
    90): the guaranteed lower bound and the float minimum.
 4. fan.unlimited, fan.steps: N = 45, 90, 180 and no limit: the guaranteed lower bound with
    s + s^2/2, and the float minimum of the sum of -ln cos^2.  For no limit, also a path
    attaining the integer minimum and its -ln cost in floats.
 5. quantum.values: n (1 - cos(pi/(2n))) for n = 18, 45, 90 and -2N ln cos(pi/(2N)) for
    N = 45, 90, 180 (floats).
 6. spec.pair_chain: the specification of the chain of pairs for n = 18, 45, 90 settings per
    side and M = 13, 14, 15, 16.  terms = 2n (the 2n - 1 blocked fractions and the passed
    fraction of the closing pair); step_degrees = 45/n, the angle between neighbouring
    polarizer directions (exact); quantum_total = n (1 - cos(pi/2n)) and quantum_per_term =
    sin^2(pi/4n) (floats); threshold = the guaranteed lower bound of chain.steps with
    K = 2n - 1, taken from the integer minimum computed above.  margin is the lower bound
    minus the float quantum value minus a guard of 1e-12, truncated down to six decimals;
    it is not an exact number.  margin_per_term = margin / (2n) truncated down to two
    significant digits, and relative_accuracy = margin_per_term / quantum_per_term
    truncated down to three decimals.  The check passes when every margin is positive.
    The margins hold only for the chain of pairs, under its assumption above; the program
    simulates no apparatus.  When a margin is not positive, margin_per_term and
    relative_accuracy are output as null and the check fails.
 7. closed_form.farey: a closed form for the chain with no step limit (hand derivation).
    With a/b < c/d neighbours in the Farey sequence F_M (bc - ad = 1, from 0/1 to 1/1),
        S(M) = 2 sum 1 / (1 + (ac + bd)^2),
    and the claim is I_n >= S(M) for every n, with equality exactly when n >= |F_M| - 1.
    The argument: the directions with tan = a/b and c/d have sin^2 = 1/(1 + (ac + bd)^2)
    between them, since (a^2 + b^2)(c^2 + d^2) = (ac + bd)^2 + (bc - ad)^2; the grid is
    invariant under a rotation by 90 degrees; the closing term cos^2(D) is the cost of one
    more step to the direction orthogonal to the start; and sin^2(x + y) >= sin^2 x +
    sin^2 y for x, y >= 0 with x + y <= 90 degrees, so a step across several gaps costs at
    least as much as one step per gap.  The program checks, without using the argument:
    (a) for M = 13..16, S(M) as an exact fraction and rounded down to 15 decimals, |F_M| and
    the smallest n with equality; S(M) equals the exact cost of the optimal path of
    chain.unlimited, the guaranteed lower bound for n = 90 (K = 179) is at most S(M) and
    within 1e-12 of it, and the guaranteed lower bound for n = 45 (K = 89) is strictly
    above S(M); (b) for M = 2..6, an exact dynamic programme over all starts with exactly
    2n - 1 steps (a step of angle 0 allowed) plus the closing term, n = 2..|F_M| + 1: the
    minimum equals S(M) for n >= |F_M| - 1 and is strictly larger for smaller n.  Any
    failure fails the check.
 8. self.*: the grid is closed under [p:q] -> [q:p] and [p:q] -> [-q:p]; the integer
    distances satisfy the triangle inequality on 20000 sampled triples per matrix (fixed
    seed); every step of each reported path joins two grid points.  self.reference_floats
    compares the float minima at six decimals with values from an independent computation.
    self.lower_bound_strings checks every printed lower_bound and threshold string s against
    its integer n: Fr(s) <= n / 2^60 and n / 2^60 - Fr(s) < 10^-15.

Evidence.  Exact: the grid, the integer weights and shortest paths, and the rational cost
of the reported chain path.  Guaranteed lower bounds: the values marked lower_bound (and
threshold), printed rounded down to 15 decimals with integer arithmetic, so each printed
string is itself a guaranteed lower bound.
Floats only: the values marked float, the -ln costs and the quantum values.  The float
minima are a comparison, not a bound.

Default run: everything above.  Needs numpy.  Prints one JSON document; exit status 0 on
success.
"""
import json
import math
import random
import sys
from decimal import Decimal
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RESULT = {}
FAILED = []
SCALE = 1 << 60
SENTINEL = 1 << 61
MS = (13, 14, 15, 16)
CHAIN_K = (35, 45, 89, 90, 179)
FAN_N = (45, 90, 180)
BLOCK = 8


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def canon(p, q):
    return (-p, -q) if p < 0 or (p == 0 and q < 0) else (p, q)


def grid(M):
    pts = {canon(p, q) for p in range(-M, M + 1) for q in range(-M, M + 1)
           if (p, q) != (0, 0) and gcd(p, q) == 1}
    return sorted(pts, key=lambda t: (math.atan2(t[1], t[0]) % math.pi, t))


LB_STRINGS = []


def lb_str(n):
    """n / 2^60 rounded down to 15 decimals, with integers only"""
    n = int(n)
    assert n >= 0
    k = n * 10 ** 15 // SCALE
    out = f"{k // 10 ** 15}.{k % 10 ** 15:015d}"
    LB_STRINGS.append((out, n))
    return out


def f6(x):
    return f"{x:.6f}"


def floyd(W):
    D = W.copy()
    for k in range(len(D)):
        np.minimum(D, D[:, k, None] + D[None, k, :], out=D)
    return D


def minplus(A, B):
    out = np.empty_like(A)
    for i in range(0, len(A), BLOCK):
        out[i:i + BLOCK] = (A[i:i + BLOCK, :, None] + B[None, :, :]).min(axis=1)
    return out


def powers(W, Ks):
    """the min-plus power W^K (diagonal 0, so at most K steps) for each K in Ks"""
    acc = {K: None for K in Ks}
    sq, bit = W, 1
    while bit <= max(Ks):
        for K in Ks:
            if K & bit:
                acc[K] = sq if acc[K] is None else minplus(acc[K], sq)
        bit <<= 1
        if bit <= max(Ks):
            sq = minplus(sq, sq)
    return acc


def rebuild(W, D, s, t):
    path = [s]
    while path[-1] != t:
        u = path[-1]
        cand = np.nonzero((W[u] + D[:, t] == D[u, t]) & (np.arange(len(W)) != u) & (W[u] < SENTINEL))[0]
        if len(cand) == 0 or len(path) > len(W):
            return None
        path.append(int(cand[0]))
    return path


def triangle_ok(D, rng):
    n = len(D)
    i, j, k = (np.array([rng.randrange(n) for _ in range(20000)]) for _ in range(3))
    return bool(np.all(D[i, j] <= D[i, k] + D[k, j]))


# Float minima from an independent computation, compared at six decimals.
REF = {
    13: {"chain": {35: "0.071662", 45: "0.058166", 89: "0.038146", 90: "0.037960", 179: "0.035269",
                   "unlimited": "0.035269"},
         "fan": {45: "0.059310", 90: "0.038188", 180: "0.035310", "unlimited": "0.035310"}},
    14: {"chain": {35: "0.070713", 45: "0.057225", 89: "0.036118", 90: "0.035903", 179: "0.031894",
                   "unlimited": "0.031894"},
         "fan": {45: "0.058289", 90: "0.036151", 180: "0.031926", "unlimited": "0.031926"}},
    15: {"chain": {35: "0.070200", 89: "0.034351", 179: "0.028478", "unlimited": "0.028478"},
         "fan": {45: "0.057280", 90: "0.034376", 180: "0.028501", "unlimited": "0.028501"}},
}
REF_COUNT = {13: 232, 14: 256, 15: 288}
mismatch = []


def compare(M, kind, key, value):
    ref = REF.get(M, {}).get(kind, {}).get(key)
    if ref is not None and ref != value:
        mismatch.append([M, kind, str(key), value, ref])


circle = json.loads((HERE / "chain_circle.expected.json").read_text(encoding="utf-8"))
K600 = {r["M"]: r for r in circle["checks"]["circle.K600"]["value"]["rows"]}

counts, closure = {}, True
chain_int = {}
chain_unl, chain_steps, fan_unl, fan_steps = {}, {}, {}, {}
tri_ok, path_ok, no_sentinel = True, True, True
rng = random.Random(4011)
for M in MS:
    P = grid(M)
    N = len(P)
    counts[str(M)] = N
    S = set(P)
    closure &= all(canon(q, p) in S and canon(-q, p) in S for p, q in P)
    norm = [p * p + q * q for p, q in P]
    index = {pt: i for i, pt in enumerate(P)}
    perp = np.array([index[canon(-q, p)] for p, q in P])
    rows_ = np.arange(N)

    Wc = np.zeros((N, N), np.int64)      # floor(sin^2 2^60)
    Cc = np.zeros((N, N), np.int64)      # floor(cos^2 2^60), closing term
    Wf = np.zeros((N, N), np.int64)      # floor((s + s^2/2) 2^60), or the sentinel
    wc, cc, wf = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
    for i, (p1, q1) in enumerate(P):
        for j, (p2, q2) in enumerate(P):
            cr, dt, den = (p1 * q2 - p2 * q1) ** 2, (p1 * p2 + q1 * q2) ** 2, norm[i] * norm[j]
            Wc[i, j] = cr * SCALE // den
            Cc[i, j] = dt * SCALE // den
            wc[i, j] = cr / den
            cc[i, j] = dt / den
            if dt == 0:
                Wf[i, j] = SENTINEL
                wf[i, j] = math.inf
            else:   # s + s^2/2 = (2 cr den + cr^2) / (2 den^2)
                Wf[i, j] = (2 * cr * den + cr * cr) * SCALE // (2 * den * den)
                wf[i, j] = math.log(den) - math.log(dt)
    assert int(Wc.max()) <= SCALE and int(Wf[Wf < SENTINEL].max()) < 3 * SCALE // 2

    # chain, no step limit
    Dc = floyd(Wc)
    tri_ok &= triangle_ok(Dc, rng)
    tot = Dc + Cc
    s, t = map(int, np.unravel_index(np.argmin(tot), tot.shape))
    path = rebuild(Wc, Dc, s, t)
    path_ok &= path is not None and all(P[a] in S for a in path)
    exact = Fr(0)
    for a, b in zip(path, path[1:]):
        exact += Fr((P[a][0] * P[b][1] - P[b][0] * P[a][1]) ** 2, norm[a] * norm[b])
    exact += Fr((P[s][0] * P[t][0] + P[s][1] * P[t][1]) ** 2, norm[s] * norm[t])
    lb = int(tot[s, t])
    row = {"lower_bound": lb_str(lb), "path_exact": str(exact), "path_decimal": f"{float(exact):.15f}",
           "path_minus_lower_bound": f"{float(exact - Fr(lb, SCALE)):.1e}",
           "float": f6(float((floyd(wc) + cc).min())),
           "path_steps": len(path) - 1, "path": [list(P[a]) for a in path]}
    compare(M, "chain", "unlimited", row["float"])
    if M in K600:
        row["circle_K600"] = K600[M]["I_decimal"]
        row["path_equals_circle_K600"] = exact == Fr(K600[M]["I"])
    chain_unl[str(M)] = row

    # chain, at most K steps
    pint, pflt = powers(Wc, CHAIN_K), powers(wc, CHAIN_K)
    rows = {}
    for K in CHAIN_K:
        rows[str(K)] = {"lower_bound": lb_str((pint[K] + Cc).min()), "float": f6(float((pflt[K] + cc).min()))}
        compare(M, "chain", K, rows[str(K)]["float"])
    chain_steps[str(M)] = rows
    chain_int[M] = {K: int((pint[K] + Cc).min()) for K in CHAIN_K}

    # fan, no step limit: from y_0 to its orthogonal point
    Df = floyd(Wf)
    tri_ok &= triangle_ok(Df, rng)
    ends = Df[rows_, perp]
    s = int(np.argmin(ends))
    t = int(perp[s])
    path = rebuild(Wf, Df, s, t)
    path_ok &= path is not None and all(P[a] in S for a in path)
    no_sentinel &= all(Wf[a, b] < SENTINEL for a, b in zip(path, path[1:]))
    lncost = math.fsum(wf[a, b] for a, b in zip(path, path[1:]))
    row = {"lower_bound": lb_str(ends[s]), "float": f6(float(floyd(wf)[rows_, perp].min())),
           "path_minus_ln_float": f"{lncost:.9f}", "path_steps": len(path) - 1,
           "path": [list(P[a]) for a in path]}
    compare(M, "fan", "unlimited", row["float"])
    fan_unl[str(M)] = row

    # fan, at most N steps
    pint, pflt = powers(Wf, FAN_N), powers(wf, FAN_N)
    rows = {}
    for K in FAN_N:
        v = pint[K][rows_, perp]
        no_sentinel &= bool(v.min() < SENTINEL)
        rows[str(K)] = {"lower_bound": lb_str(v.min()), "float": f6(float(pflt[K][rows_, perp].min()))}
        compare(M, "fan", K, rows[str(K)]["float"])
    fan_steps[str(M)] = rows

check("grid.count", all(counts[str(M)] == c for M, c in REF_COUNT.items()), counts)
check("chain.unlimited",
      all(r["path_equals_circle_K600"] for r in chain_unl.values() if "circle_K600" in r)
      and all(Fr(r["lower_bound"]) <= Fr(r["path_exact"]) and float(r["path_minus_lower_bound"]) < 1e-14
              for r in chain_unl.values()), chain_unl)
check("chain.steps", all(Fr(chain_steps[M][str(K)]["lower_bound"]) >= Fr(chain_unl[M]["lower_bound"])
                         for M in chain_steps for K in CHAIN_K), chain_steps)
check("fan.unlimited", no_sentinel, fan_unl)
check("fan.steps", no_sentinel and all(Fr(fan_steps[M][str(K)]["lower_bound"]) >= Fr(fan_unl[M]["lower_bound"])
                                       for M in fan_steps for K in FAN_N), fan_steps)


def floor_dec(x, digits):
    k = math.floor(x * 10 ** digits)
    return f"{Decimal(k).scaleb(-digits):.{digits}f}", Fr(k, 10 ** digits)


def floor_sig(x, sig):
    if x <= 0:
        raise ValueError("floor_sig needs a positive number")
    e = 0
    while Fr(10) ** e > x:
        e -= 1
    while Fr(10) ** (e + 1) <= x:
        e += 1
    k = math.floor(x / Fr(10) ** (e - sig + 1))
    return f"{Decimal(k).scaleb(1 - sig):.{sig - 1}f}e{e:+03d}", k * Fr(10) ** (e - sig + 1)


spec, spec_ok = {}, True
for n in (18, 45, 90):
    quantum_total = n * (1 - math.cos(math.pi / (2 * n)))
    quantum_per_term = math.sin(math.pi / (4 * n)) ** 2
    row = {"terms": 2 * n, "step_degrees": str(Fr(45, n)), "quantum_total": f6(quantum_total),
           "quantum_per_term": f"{quantum_per_term:.2e}", "K": 2 * n - 1, "threshold": {}, "margin": {},
           "margin_per_term": {}, "relative_accuracy": {}}
    for M in MS:
        lb = Fr(chain_int[M][2 * n - 1], SCALE)
        guarded = lb - Fr(quantum_total) - Fr(1, 10 ** 12)
        spec_ok &= guarded > 0
        row["threshold"][str(M)] = lb_str(chain_int[M][2 * n - 1])
        row["margin"][str(M)] = floor_dec(guarded, 6)[0]
        if guarded > 0:
            per_str, per = floor_sig(guarded / (2 * n), 2)
            row["margin_per_term"][str(M)] = per_str
            row["relative_accuracy"][str(M)] = floor_dec(per / Fr(quantum_per_term), 3)[0]
        else:
            row["margin_per_term"][str(M)] = None
            row["relative_accuracy"][str(M)] = None
    spec[str(n)] = row
check("spec.pair_chain", spec_ok, spec)


def farey(M):
    a, b, c, d = 0, 1, 1, M
    out = [(0, 1)]
    while c <= M:
        k = (M + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
        out.append((a, b))
    return out


def farey_sum(M):
    F = farey(M)
    assert all(b * c - a * d == 1 for (a, b), (c, d) in zip(F, F[1:]))
    return 2 * sum((Fr(1, 1 + (a * c + b * d) ** 2) for (a, b), (c, d) in zip(F, F[1:])), Fr(0)), len(F)


def dec15_down(x):
    k = math.floor(x * 10 ** 15)
    return f"{k // 10 ** 15}.{k % 10 ** 15:015d}"


farey_ok, farey_large, farey_small = True, {}, {}
for M in MS:
    S_M, nF = farey_sum(M)
    lb179, lb89 = Fr(chain_int[M][179], SCALE), Fr(chain_int[M][89], SCALE)
    path = Fr(chain_unl[str(M)]["path_exact"])
    row = {"S": str(S_M), "S_rounded_down": dec15_down(S_M), "farey_terms": nF, "smallest_n_equality": nF - 1,
           "equals_chain_unlimited_path": path == S_M,
           "lower_bound_K179_at_most_S": lb179 <= S_M, "S_minus_lower_bound_K179": f"{float(S_M - lb179):.1e}",
           "lower_bound_K89_above_S": lb89 > S_M}
    farey_ok &= path == S_M and lb179 <= S_M and S_M - lb179 <= Fr(1, 10 ** 12) and lb89 > S_M and nF - 1 <= 90
    farey_large[str(M)] = row
for M in range(2, 7):
    S_M, nF = farey_sum(M)
    P = grid(M)
    N = len(P)
    nm = [u * u + t * t for u, t in P]
    sin2 = [[Fr((P[i][0] * P[j][1] - P[j][0] * P[i][1]) ** 2, nm[i] * nm[j]) for j in range(N)] for i in range(N)]
    nmax = nF + 1
    best = {}
    for s0 in range(N):
        f = sin2[s0][:]                                   # exactly one step from s0
        for k in range(2, 2 * nmax):
            f = [min(f[u] + sin2[u][v] for u in range(N)) for v in range(N)]
            if k % 2 == 1:                                # k = 2n - 1 steps, then the closing term
                n = (k + 1) // 2
                val = min(f[v] + 1 - sin2[s0][v] for v in range(N))
                best[n] = val if n not in best else min(best[n], val)
    ok = all((best[n] == S_M) if n >= nF - 1 else (best[n] > S_M) for n in best)
    farey_ok &= ok and sorted(best) == list(range(2, nmax + 1))
    farey_small[str(M)] = {"S": str(S_M), "farey_terms": nF, "points": N,
                           "minimum_by_n": {str(n): f"{float(v):.6f}" for n, v in sorted(best.items())},
                           "equal_exactly_from_n": min((n for n in best if best[n] == S_M), default=None)}
check("closed_form.farey", farey_ok, {"M_13_to_16": farey_large, "dynamic_programme_M_2_to_6": farey_small})
check("quantum.values", True,
      {"chain": {str(n): f6(n * (1 - math.cos(math.pi / (2 * n)))) for n in (18, 45, 90)},
       "fan": {str(n): f6(-2 * n * math.log(math.cos(math.pi / (2 * n)))) for n in FAN_N}})
check("self.grid_closure", closure)
check("self.triangle_inequality", tri_ok, {"sampled_triples_per_matrix": 20000})
check("self.paths_on_grid", path_ok)
check("self.reference_floats", not mismatch, {"mismatches": mismatch})
check("self.lower_bound_strings",
      all(Fr(t) <= Fr(n, SCALE) and Fr(n, SCALE) - Fr(t) < Fr(1, 10 ** 15) for t, n in LB_STRINGS),
      {"strings_checked": len(LB_STRINGS)})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
