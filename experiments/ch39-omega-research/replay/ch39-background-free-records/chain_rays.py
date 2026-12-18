#!/usr/bin/env python3
"""The chained Bell quantity on the singlet when each jointly measured pair has a bounded relative ray.

Chained Bell with n settings per side: 2n - 1 chain pairs and one closing pair.  On the
singlet, with the probability normalisation in which the local bound is 1,

    I_n = 1 - margin/2,   margin = (1 - cos theta_L) - sum_i (1 - cos theta_i),

where theta_i are the angles of the chain pairs and theta_L the angle of the closing pair.
A configuration needs theta_L <= sum_i theta_i (triangle inequality).  The search uses only
this necessary condition, so its optimum is a lower bound on I.  For every reported optimal
chain the program then shows that the chain is realisable, so the bound is attained: it
propagates the interval of distances reachable from the start, using the spherical triangle
fact that d(x, y) = d and d(y, z) = t allow every d(x, z) in [|d - t|, min(d + t, 2pi - d - t)].
The upper end of the interval is min(prefix sum, pi) only while every step has pi - t larger
than the current lower end; the program asserts this before every step (chain.interval_self_test
checks that the propagation rejects chains that break it).  The fact is cited, not checked; the
program only checks the inequalities.  It also reports
the polygon test (each side at most the sum of the others, perimeter at most 2 pi), which is
sufficient but fails for optimal chains closed by [0:1], whose perimeter exceeds 2 pi.
A chain step may also have angle 0; such steps cost nothing and are not counted,
so there are at most K = 2n - 1 chain steps.

The reading: every jointly measured pair has a relative ray [m:n] (coprime, m >= 0, n >= 1)
of height max(m, n) <= M, that is tan(theta/2) = n/m.  Then 1 - cos theta = 2n^2/(m^2 + n^2)
is an exact rational.  The program finds the largest margin, that is the smallest I, by
branch and bound.  For a fixed closing ray it finds the smallest total cost of at most K
chain rays whose angles add up to at least theta_L.  Two lower bounds prune the search:
cost >= kappa * angle, with kappa = (1 - cos theta_min)/theta_min the smallest cost per
angle, and cost >= k (1 - cos(R/k)) for at most k steps covering the angle R <= pi (for
a + b <= pi, cos a + cos b <= 2 cos((a + b)/2)).  Costs and margins are exact fractions.
Angle sums are compared with floats when they differ by more than 1e-9; otherwise the sign
of Im(prod g_i * conj(g_L)), with g = m + i n in Z[i], decides exactly.  Pruning keeps every
branch that a float bound cannot exclude by more than 1e-9.

 1. chain.ladder_K35: K = 35 (n = 18), M = 5..17.
 2. chain.ladder_unlimited: no limit on K, M = 5..41.  An optimal chain never needs more
    than j(M) steps, the smallest j with j theta_min >= pi (with more steps one could drop
    the smallest and still cover theta_L), so K = j(M) is the same as no limit.
 2b. chain.brute_force_small_M: for M = 5..9, every multiset of chain rays that covers
    theta_L is listed, with no cost bound and no step limit, and the largest margin agrees
    with part 2.  (M = 10 and 11 also agree, with 1581142 and 9771697 multisets, but take
    about 90 seconds and are not in this run.)
 3. chain.min_steps_formula: using only the smallest step [M:1] gives the upper bound
    I = j(M)/(M^2 + 1), where j(M) is the smallest j with Re((M + i)^j) <= 0.  It equals
    the exact minimum at the listed M and is strictly larger at M = 14.
 4. chain.kappa_bound: since every chain costs at least kappa * theta_L, the margin is at
    most max over theta of (1 - cos theta) - kappa theta = 1 + sqrt(1 - kappa^2) - kappa pi
    + kappa asin(kappa) (hand argument); the exact minima for M = 5..41 obey it.

 5. chain.kappa_bound_correlation_denominator: the reading in which each correlation is a
    rational a/c with c <= M, in any geometry.  The smallest angle is arccos(1 - 1/M), and
    the bound of part 4 with this angle gives I >= 0.20137, 0.17007, 0.14111, 0.13082 and
    0.12901 at M = 29, 41, 60, 70 and 72 (floats, printed to five decimals; no search).

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import json
import math
import sys

RESULT = {}
FAILED = []
EPS = 1e-9


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def gpow(g, k):
    re, im = 1, 0
    for _ in range(k):
        re, im = re * g[0] - im * g[1], re * g[1] + im * g[0]
    return re, im


def gmul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def steps_needed(M):
    """smallest j with Re((M + i)^j) <= 0, that is j * arg(M + i) >= pi/2"""
    re, im, j = 1, 0, 0
    while re > 0:
        re, im = re * M - im, re + im * M
        j += 1
    return j


class Grid:
    def __init__(self, M):
        rays = [(m, n) for m in range(M + 1) for n in range(1, M + 1) if math.gcd(m, n) == 1]
        rays.sort(key=lambda g: math.atan2(g[1], g[0]))
        self.rays = rays
        self.half = [math.atan2(n, m) for m, n in rays]          # half-angles, in (0, pi/2]
        self.cost = [Fr(2 * n * n, m * m + n * n) for m, n in rays]
        self.costf = [float(c) for c in self.cost]
        assert rays[0] == (M, 1) and all(h > self.half[0] for h in self.half[1:])
        self.kappa = self.costf[0] / (2 * self.half[0])


def covers(G, chosen, j, L):
    """exact: sum of the half-angles of chosen + j copies of ray 0 >= half-angle of ray L"""
    s = sum(G.half[i] for i in chosen) + j * G.half[0] - G.half[L]
    if s > EPS:
        return True
    if s < -EPS:
        return False
    P = gpow(G.rays[0], j)
    for i in chosen:
        P = gmul(P, G.rays[i])
    m, n = G.rays[L]
    return P[1] * m - P[0] * n >= 0                    # Im(P conj g_L) >= 0, difference near 0


def min_chain(G, L, K, cap):
    """smallest exact cost of at most K chain rays covering theta_L, if below cap (float); else None"""
    best = [None, None]
    bestf = [cap]
    c0, c0f, t0 = G.cost[0], G.costf[0], 2 * G.half[0]

    def lower(R, k):
        R = max(R - 2 * EPS, 0.0)
        if R == 0:
            return 0.0
        return max(G.kappa * R, k * (1 - math.cos(R / k)))

    def dfs(idx, chosen, cost, costf):
        if covers(G, chosen, 0, L):
            if best[0] is None or cost < best[0]:
                best[0], best[1], bestf[0] = cost, list(chosen), min(bestf[0], float(cost))
            return
        k = K - len(chosen)
        if k == 0:
            return
        R = 2 * (G.half[L] - sum(G.half[i] for i in chosen))
        if costf + lower(R, k) > bestf[0] + EPS:
            return
        j = max(1, math.ceil(R / t0 - 1e-6))
        while not covers(G, chosen, j, L):
            j += 1
        while j > 1 and covers(G, chosen, j - 1, L):
            j -= 1
        if j <= k:
            tot = cost + j * c0
            if (best[0] is None and float(tot) <= bestf[0] + EPS) or (best[0] is not None and tot < best[0]):
                best[0], best[1], bestf[0] = tot, list(chosen) + [0] * j, min(bestf[0], float(tot))
        for i in range(idx, 0, -1):
            if costf + G.costf[i] > bestf[0] + EPS:
                continue
            chosen.append(i)
            dfs(i, chosen, cost + G.cost[i], costf + G.costf[i])
            chosen.pop()

    dfs(len(G.rays) - 1, [], Fr(0), 0.0)
    return best[0], best[1]


def half_cmp(rays_a, rays_b, extra):
    """exact sign of (sum of the half-angles of rays_a) - (sum over rays_b) - extra * pi/2;
    a float decides when the difference exceeds EPS, otherwise the sign of
    Im(prod_a * conj(prod_b) * (-i)^extra), whose argument is then near 0"""
    s = sum(math.atan2(n, m) for m, n in rays_a) - sum(math.atan2(n, m) for m, n in rays_b) - extra * math.pi / 2
    if abs(s) > EPS:
        return 1 if s > 0 else -1
    P = (1, 0)
    for g in rays_a:
        P = gmul(P, g)
    for m, n in rays_b:
        P = gmul(P, (m, -n))
    for _ in range(extra):
        P = gmul(P, (0, -1))
    assert P[0] > 0
    return (P[1] > 0) - (P[1] < 0)


def propagate(ts, reaches_pi=None):
    """Distances reachable from the start of a chain with step angles ts, in this order.
    Spherical triangle fact (cited, not checked): if d(x, y) = d and d(y, z) = t, then d(x, z)
    takes every value in [|d - t|, min(d + t, 2 pi - d - t)].  So after each step the reachable
    distances form an interval [lo, hi] with
        lo' = 0 if lo <= t <= hi, else min(|lo - t|, |hi - t|);
        hi' = pi if lo <= pi - t <= hi;  hi + t if pi - t > hi;  2 pi - lo - t if pi - t < lo.
    The program does not use the third case: before every step it requires pi - t - lo > EPS
    with the lower end before the step, and raises ValueError otherwise.  Under that condition
    hi is min(prefix sum, pi).  reaches_pi(k) decides whether the sum of the first k + 1 steps
    is at least pi (default: floats); once it is, hi = pi."""
    if reaches_pi is None:
        reaches_pi = lambda k: sum(ts[:k + 1]) >= math.pi
    lo = hi = 0.0
    capped = False
    for k, t in enumerate(ts):
        if not math.pi - t - lo > EPS:
            raise ValueError("pi - t < lo: the reachable interval would fall below pi")
        lo, hi_old = (0.0 if lo <= t <= hi else min(abs(lo - t), abs(hi - t))), hi
        if capped or reaches_pi(k):
            capped, hi = True, math.pi
        else:
            hi = hi_old + t
    return lo, hi, capped


def realisable(G, chosen, L):
    """Can a chain with the steps `chosen` (taken in increasing order) end at distance theta_L?
    It uses propagate().  Until hi reaches pi it is the exact prefix sum, and whether a prefix
    reaches pi is decided exactly with Gaussian integers; the other tests are floats with the
    margin EPS.  Also returned: the polygon test (each side at most the sum of the others,
    perimeter at most 2 pi), a sufficient condition that does not hold for every optimal chain."""
    steps = sorted(chosen, key=lambda i: G.half[i])
    rays = [G.rays[i] for i in steps]
    try:
        lo, hi, capped = propagate([2 * G.half[i] for i in steps],
                                   lambda k: half_cmp(rays[:k + 1], [], 1) >= 0)
    except ValueError:
        return False, False
    assert 2 * G.half[L] - lo > EPS
    reach = capped or half_cmp(rays, [G.rays[L]], 0) >= 0
    sides = rays + [G.rays[L]]
    polygon = all(half_cmp(sides[:j] + sides[j + 1:], [sides[j]], 0) >= 0 for j in range(len(sides)))
    polygon = polygon and half_cmp(sides, [], 2) <= 0
    return reach, polygon


def propagate_raises(ts):
    try:
        propagate(ts)
    except ValueError:
        return True
    return False


def floor(M, K):
    G = Grid(M)
    order = sorted(range(len(G.rays)), key=lambda L: -(G.costf[L] - G.kappa * 2 * G.half[L]))
    best = None
    for L in order:
        ub = G.costf[L] - G.kappa * 2 * G.half[L]
        if best is not None and ub < float(best[0]) - EPS:
            break
        cap = G.costf[L] - (float(best[0]) if best is not None else -10.0)
        cost, chosen = min_chain(G, L, K, cap)
        if cost is None:
            continue
        margin = G.cost[L] - cost
        if best is None or margin > best[0]:
            best = (margin, chosen, L)
    margin, chosen, L = best
    # independent exact check of the winner: the chain covers the closing angle
    P = (1, 0)
    for i in chosen:
        P = gmul(P, G.rays[i])
    assert sum(G.half[i] for i in chosen) < math.pi - 1e-6
    m, n = G.rays[L]
    ok = P[1] * m - P[0] * n >= 0 and margin == G.cost[L] - sum((G.cost[i] for i in chosen), Fr(0))
    reach, polygon = realisable(G, chosen, L)
    ok = ok and reach
    steps = {}
    for i in chosen:
        steps[G.rays[i]] = steps.get(G.rays[i], 0) + 1
    return ok, margin, {"realised": reach, "polygon_test": polygon,
        "M": M, "margin": str(margin), "I": str(1 - margin / 2), "I_decimal": "%.6f" % float(1 - margin / 2),
        "closing_ray": list(G.rays[L]), "chain_steps": len(chosen),
        "chain": [[c, list(r)] for r, c in sorted(steps.items(), key=lambda t: (-t[1], t[0]))]}


# ---------- 0. the interval propagation on its own ----------
# Two steps of angle pi cannot close at angle pi (they return to the start).  Steps 0.5, 2.9,
# 2.9 already hit the third case at the second step (pi - 2.9 < 0.5; the true interval is
# [2.4, 2pi - 3.4]).  Both must be rejected; twelve steps of 0.3 reach [0, pi].
lo12, hi12, cap12 = propagate([0.3] * 12)
check("chain.interval_self_test",
      propagate_raises([math.pi, math.pi]) and propagate_raises([0.5, 2.9, 2.9])
      and cap12 and hi12 == math.pi and lo12 == 0.0)

# ---------- 1. K = 35 ----------
CLAIM35 = {5: "4/13", 6: "10/37", 7: "42/185", 8: "1/5", 9: "472/2665", 10: "16/101", 11: "1801/12322",
           12: "19/145", 13: "21/170", 14: "3767/33490", 15: "12/113", 16: "5743/58082", 17: "27/290"}
ok = True
rows = []
for M in range(5, 18):
    good, margin, row = floor(M, 35)
    ok &= good and row["I"] == CLAIM35[M]
    rows.append(row)
check("chain.ladder_K35", ok, {"K": 35, "rows": rows})

# ---------- 2. no limit on K ----------
CLAIM = {18: "85411/968890", 19: "15/181", 20: "10379/130325", 22: "7/97", 23: "1764/25705", 26: "41/677",
         35: "55/1226", 41: "57092288998/1480607113445"}
ok = True
rows = []
exact = {}
for M in range(5, 42):
    K = steps_needed(M)
    good, margin, row = floor(M, K)
    row["K_used"] = K
    ok &= good and row["I"] == CLAIM.get(M, row["I"])
    if M <= 17:
        ok &= row["I"] == CLAIM35[M]
    exact[M] = Fr(row["I"])
    rows.append(row)
check("chain.ladder_unlimited", ok, {"rows": rows})

# ---------- 2b. brute force for small M, without cost bounds ----------
def brute(M):
    """every multiset of chain rays that covers theta_L, none of whose proper sub-multisets
    obtained by dropping the last ray (in index order) covers it; no cost pruning"""
    G = Grid(M)
    best = None
    count = 0
    for L in range(len(G.rays)):
        stack = [(len(G.rays) - 1, [])]
        while stack:
            idx, chosen = stack.pop()
            for i in range(idx, -1, -1):
                nxt = chosen + [i]
                if covers(G, nxt, 0, L):
                    count += 1
                    margin = G.cost[L] - sum((G.cost[t] for t in nxt), Fr(0))
                    if best is None or margin > best:
                        best = margin
                else:
                    stack.append((i, nxt))
    return 1 - best / 2, count


ok = True
brute_rows = []
for M in range(5, 10):
    I, count = brute(M)
    ok &= I == exact[M]
    brute_rows.append({"M": M, "I": str(I), "covering_multisets": count})
check("chain.brute_force_small_M", ok, brute_rows)

# ---------- 3. only the smallest step ----------
ok = True
equal_at = []
formula = {}
for M in range(5, 42):
    j = steps_needed(M)
    U = Fr(j, M * M + 1)
    formula[M] = U
    ok &= U >= exact[M]
    if U == exact[M]:
        equal_at.append(M)
ok &= all(M in equal_at for M in (5, 6, 8, 10, 12, 13, 15, 17, 19, 22, 26, 35))
ok &= formula[14] == Fr(23, 197) and formula[14] > exact[14]
check("chain.min_steps_formula", ok, {"equal_to_the_minimum_at_M": equal_at, "M_14": str(formula[14])})

# ---------- 4. the kappa bound ----------
ok = True
smallest_gap = None
for M in range(5, 42):
    t = 2 * math.atan2(1, M)
    kap = (2 / (M * M + 1)) / t
    bound = 1 + math.sqrt(1 - kap * kap) - kap * math.pi + kap * math.asin(kap)
    gap = bound - float(2 * (1 - exact[M]))
    ok &= gap > EPS
    smallest_gap = gap if smallest_gap is None else min(smallest_gap, gap)
check("chain.kappa_bound", ok, {"M_range": [5, 41], "smallest_gap": "%.3e" % smallest_gap})

# ---------- 5. the kappa bound when each correlation has denominator <= M ----------
# Reading: each correlation cos(theta) = a/c with c <= M, any geometry.  The smallest
# angle is arccos(1 - 1/M), and (1 - cos theta)/theta is smallest there among all allowed
# angles, so the bound of part 4 applies with this angle (hand argument; no search).
CLAIM5 = {29: "0.20137", 41: "0.17007", 60: "0.14111", 70: "0.13082", 72: "0.12901"}
rows = {}
for M in CLAIM5:
    t = math.acos(1 - 1 / M)
    kap = (1 / M) / t
    bound = 1 + math.sqrt(1 - kap * kap) - kap * math.pi + kap * math.asin(kap)
    rows[str(M)] = "%.5f" % (1 - bound / 2)
check("chain.kappa_bound_correlation_denominator", all(rows[str(M)] == v for M, v in CLAIM5.items()),
      {"I_at_least": rows})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
