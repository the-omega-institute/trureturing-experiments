#!/usr/bin/env python3
"""Exact checks for l1-five-bound-not-attained.md (Fractions and integers only; standard library only).

(a) direction-loss lemma  E|<phi,eps>| <= 15/8 |phi|_inf - 3/8 (|phi|_inf - min|phi_i|)
(b) Hamming obstruction for two tight edges into one vertex, and the exact
    quantitative pair constants c_h (h = Hamming distance)
(c) compatible sign families (pairwise Hamming <= 2) never sum to zero with
    positive weights; quadratic inequality
(d) Hadamard instance of the crude local elimination bound: T(a)/A = 3/4
(e) lexicographic ("first differing coordinate") extension of a pinned clique
(f) clique number <= 3: midpoint insertion gives residual <= 1
(g) deliberately broken controls, each of which must be detected

The last line is RESULT: as stated  or  RESULT: FAILED.
"""
import itertools
import random
import sys
from fractions import Fraction as F

random.seed(178)
EPS = list(itertools.product((1, -1), repeat=5))
RESULTS = []


def record(name, ok):
    RESULTS.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def n1(v):
    return sum(abs(x) for x in v)


def ninf(v):
    return max(abs(x) for x in v)


def ham(s, t):
    return sum(1 for a, b in zip(s, t) if a != b)


def eabs(phi):
    return F(sum(abs(dot(phi, e)) for e in EPS), 32)


# ---------------------------------------------------------------- (a)
def dirloss_ok(c):
    """Check F_k(t) <= 15/8 - c (1 - t) on [0,1] for k = 1..5 at every
    breakpoint and endpoint (F_k is piecewise linear, so this covers [0,1])."""
    ok = True
    for k in range(1, 6):
        bps = {F(0), F(1)}
        for j in range(-k, k + 1, 2):
            for m in range(-(5 - k), 5 - k + 1, 2):
                if j != 0:
                    t = F(-m, j)
                    if 0 <= t <= 1:
                        bps.add(t)
        for t in bps:
            phi = [t] * k + [F(1)] * (5 - k)
            if eabs(phi) > F(15, 8) - c * (1 - t):
                ok = False
    return ok


def check_a():
    record("(a) F_k(t) <= 3/2 + 3t/8 on [0,1], k=1..5 (all breakpoints)", dirloss_ok(F(3, 8)))
    # F_1 is exactly 3/2 + 3t/8 (tightness of the lemma on cube edges)
    pts = [F(0), F(1, 7), F(1, 3), F(1, 2), F(5, 6), F(1)]
    record("(a) F_1(t) = 3/2 + 3t/8 exactly",
           all(eabs([t, 1, 1, 1, 1]) == F(3, 2) + F(3, 8) * t for t in pts))
    record("(a) E|S_5| = 15/8, E|S_4| = E|S_3| = 3/2",
           eabs([1] * 5) == F(15, 8) and eabs([1, 1, 1, 1, 0]) == F(3, 2)
           and eabs([1, 1, 1, 0, 0]) == F(3, 2))
    ok = True
    for _ in range(3000):
        phi = [F(random.randint(-12, 12), random.randint(1, 6)) for _ in range(5)]
        if ninf(phi) == 0:
            continue
        mn = min(abs(x) for x in phi)
        if eabs(phi) > F(15, 8) * ninf(phi) - F(3, 8) * (ninf(phi) - mn):
            ok = False
    record("(a) random rational phi satisfy the lemma (3000 samples)", ok)


# ---------------------------------------------------------------- (b)
def xset(s, t):
    return [e for e in EPS if dot(s, e) > 0 > dot(t, e)]


def const_coord(X):
    return any(len({e[i] for e in X}) == 1 for i in range(5))


def hamming_ok(limit):
    ok = True
    for s in EPS:
        for t in EPS:
            h = ham(s, t)
            X = xset(s, t)
            if h == 0:
                ok &= len(X) == 0
            else:
                ok &= len(X) > 0 and (const_coord(X) == (h <= limit))
    return ok


def pair_bounds(s, t):
    """Return (lower, upper) for min_{|D|_1<=1} (1/16) sum_{eps in X} max(0, 1+<eps,D>).
    lower = (|X| - |sum_X eps|_inf)/16 is valid for every D; upper = best D = +-e_j."""
    X = xset(s, t)
    if not X:
        return F(0), F(0)
    tot = [sum(e[i] for e in X) for i in range(5)]
    lower = F(len(X) - max(abs(v) for v in tot), 16)
    best = None
    for j in range(5):
        for sg in (1, -1):
            D = [0] * 5
            D[j] = sg
            val = F(sum(max(0, 1 + dot(e, D)) for e in X), 16)
            best = val if best is None else min(best, val)
    return lower, best


C_H = {0: F(0), 1: F(0), 2: F(0), 3: F(1, 4), 4: F(1, 4), 5: F(5, 8)}


def check_b():
    record("(b) X(s,s') lies in a subcube  <=>  1 <= Ham(s,s') <= 2 (all 32x32 pairs)",
           hamming_ok(2))
    ok = True
    table = {}
    for s in EPS:
        for t in EPS:
            lo, up = pair_bounds(s, t)
            h = ham(s, t)
            table[h] = (lo, up)
            ok &= (lo == up == C_H[h])
    record("(b) pair constants c_h = 0,0,0,1/4,1/4,5/8 (h=0..5), lower = upper", ok)
    print("     c_h:", {h: str(v[0]) for h, v in sorted(table.items())})
    # sanity check of the per-eps reduction on a grid (step 1/8, D with denominator 8)
    ok = True
    grid = [F(i, 8) for i in range(-8, 9)]
    for _ in range(40):
        raw = [random.randint(-8, 8) for _ in range(5)]
        while n1(raw) > 8:
            raw[random.randrange(5)] //= 2
        D = [F(x, 8) for x in raw]
        e = random.choice(EPS)
        for m, m2 in ((1, -1), (-1, 1), (1, 1), (-1, -1)):
            best = None
            for r in grid:
                for r2 in grid:
                    if abs(r - r2 + dot(e, D)) <= 1:
                        cost = (1 - m * r) + (1 - m2 * r2)
                        best = cost if best is None else min(best, cost)
            if m == m2:
                claim = F(0)
            elif m == 1:
                claim = max(F(0), 1 + dot(e, D))
            else:
                claim = max(F(0), 1 - dot(e, D))
            ok &= best == claim
    record("(b) per-eps closed form of the pair cost matches a grid search", ok)


# ---------------------------------------------------------------- (c)
def max_cliques(adj, nodes):
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(R)
            return
        for v in list(P):
            bk(R | {v}, P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}

    bk(frozenset(), frozenset(nodes), frozenset())
    return out


def check_c():
    record("(c) <s,s'> = 5 - 2 Ham(s,s'), so Ham<=2 gives <s,s'> >= 1",
           all(dot(s, t) == 5 - 2 * ham(s, t) for s in EPS for t in EPS))
    adj = {i: frozenset(j for j in range(32) if j != i and ham(EPS[i], EPS[j]) <= 2)
           for i in range(32)}
    cl = max_cliques(adj, range(32))
    ok = True
    for c in cl:
        w = [sum(EPS[i][k] for i in c) for k in range(5)]
        ok &= min(dot(w, EPS[i]) for i in c) > 0
    record("(c) every maximal compatible family has a strictly separating w (%d families)" % len(cl), ok)
    ok = True
    for _ in range(500):
        c = random.choice(cl)
        fam = [EPS[i] for i in c if random.random() < 0.7] or [EPS[next(iter(c))]]
        m = [F(random.randint(1, 20), random.randint(1, 5)) for _ in fam]
        tot = [sum(mi * s[k] for mi, s in zip(m, fam)) for k in range(5)]
        ok &= dot(tot, tot) >= sum(m) ** 2 + 4 * sum(x * x for x in m) > 0
    record("(c) |sum m_j s_j|_2^2 >= (sum m_j)^2 + 4 sum m_j^2 on 500 random families", ok)


# ---------------------------------------------------------------- (d)
HAD = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]


def hadamard(psi_div):
    w = [[F(h[0], 4), F(h[1], 4), F(h[2], 4), F(h[3], 4), F(0)] for h in HAD]
    a = [[F(0), F(h[1], 4), F(h[2], 4), F(h[3], 4), F(0)] for h in HAD]
    diam_ok = all(n1([p - q for p, q in zip(w[x], w[y])]) <= 1
                  for x in range(4) for y in range(4))
    sum_ok = all(sum(a[x][k] for x in range(4)) == 0 for k in range(5))
    A = sum(ninf(v) for v in a)
    dual = sum(dot(a[x], w[x]) for x in range(4))
    psi = {(x, y): [(p - q) / psi_div for p, q in zip(a[x], a[y])]
           for x in range(4) for y in range(4) if x != y}
    rows_ok = all(all(sum(psi[(x, y)][k] for y in range(4) if y != x) == a[x][k]
                      for k in range(5)) for x in range(4))
    primal = sum(ninf(psi[(x, y)]) for x in range(4) for y in range(4) if x < y)
    return diam_ok, sum_ok, A, dual, rows_ok, primal


def check_d():
    diam_ok, sum_ok, A, dual, rows_ok, primal = hadamard(4)
    ok = diam_ok and sum_ok and rows_ok and A == 1 and dual == primal == F(3, 4)
    record("(d) Hadamard star: A = 1, dual = primal = T(a) = 3/4, so T/(A-T) = 3", ok)
    C = dual / (A - dual)
    record("(d) one-step elimination with f = 0 needs C >= 3 for this star",
           C == 3 and (1 + F(29, 10)) * dual > F(29, 10) * A)


# ---------------------------------------------------------------- (e)
def lex_extension_maxdefect(c, Q, L):
    W = list(itertools.product(range(Q), repeat=L))

    def g(w, v):
        for i in range(L):
            if w[i] != v[i]:
                return c[(w[i], v[i])]
        raise ValueError

    md = F(0)
    for w, v, z in itertools.permutations(W, 3):
        dfc = [p + q - r for p, q, r in zip(g(w, v), g(v, z), g(w, z))]
        md = max(md, n1(dfc))
    mg = max(n1(g(w, v)) for w, v in itertools.permutations(W, 2))
    line_ok = True
    for w in W:
        for i in range(L):
            for a_, b_ in itertools.permutations(range(Q), 2):
                x = list(w); x[i] = a_
                y = list(w); y[i] = b_
                line_ok &= g(tuple(x), tuple(y)) == c[(a_, b_)]
    return md, mg, line_ok


def make_c(Q, ball):
    c = {}
    if ball:
        for a_ in range(Q):
            for b_ in range(a_ + 1, Q):
                v = [F(random.randint(-9, 9)) for _ in range(5)]
                c[(a_, b_)] = v
                c[(b_, a_)] = [-x for x in v]
    else:  # large coboundary plus a small perturbation: S-defects small, |c| large
        u = {a_: [F(random.randint(-30, 30)) for _ in range(5)] for a_ in range(Q)}
        for a_ in range(Q):
            for b_ in range(a_ + 1, Q):
                v = [u[a_][k] - u[b_][k] + random.randint(-2, 2) for k in range(5)]
                c[(a_, b_)] = v
                c[(b_, a_)] = [-x for x in v]
    tri = max(n1([p + q - r for p, q, r in zip(c[(a_, b_)], c[(b_, d_)], c[(a_, d_)])])
              for a_, b_, d_ in itertools.permutations(range(Q), 3))
    scale = max(tri, max(n1(v) for v in c.values())) if ball else tri
    return {k: [x / scale for x in v] for k, v in c.items()}


def check_e():
    c = make_c(3, True)
    md, mg, line_ok = lex_extension_maxdefect(c, 3, 3)
    record("(e) lexicographic extension (Q=3, L=3): all triangle defects <= 1, |g| <= 1, lines = c",
           md <= 1 and mg <= 1 and line_ok)
    print("     max defect", md, " max |g|", mg)
    return md


# ---------------------------------------------------------------- (f)
def two_tree_max_residual(n, use_midpoint=True):
    """Random 2-tree with admissible l1^5 gains; midpoint insertion; exact residuals."""
    def rnd_ball():
        v = [F(random.randint(-6, 6), 6) for _ in range(5)]
        s = n1(v)
        return v if s <= 1 else [x / s for x in v]
    g = {}

    def setg(x, y, v):
        g[(x, y)] = v
        g[(y, x)] = [-t for t in v]
    edges = [(0, 1)]
    setg(0, 1, [F(random.randint(-9, 9), 3) for _ in range(5)])
    parents = {}
    for v in range(2, n):
        x, y = random.choice(edges)
        gx = [F(random.randint(-9, 9), 3) for _ in range(5)]
        dl = rnd_ball()
        setg(v, x, gx)
        setg(v, y, [p + q - r for p, q, r in zip(gx, g[(x, y)], dl)])  # defect = dl
        parents[v] = (x, y)
        edges += [(v, x), (v, y)]
    u = {0: [F(0)] * 5}
    u[1] = [p + q for p, q in zip(g[(0, 1)], u[0])]
    for v in range(2, n):
        x, y = parents[v]
        px = [p - q for p, q in zip(u[x], g[(v, x)])]
        py = [p - q for p, q in zip(u[y], g[(v, y)])]
        u[v] = [(p + q) / 2 for p, q in zip(px, py)] if use_midpoint else px
    return max(n1([p + q - r for p, q, r in zip(g[(x, y)], u[x], u[y])]) for x, y in edges)


def check_f():
    vals = [two_tree_max_residual(25) for _ in range(20)]
    record("(f) clique number 3 (random 2-trees, l1^5): midpoint insertion residual <= 1",
           max(vals) <= 1)


# ---------------------------------------------------------------- (g) controls
def controls():
    print("controls (each must be detected):")
    det = []
    det.append(("loss constant 1/2 instead of 3/8", not dirloss_ok(F(1, 2))))
    det.append(("subcube criterion Ham<=3 instead of Ham<=2", not hamming_ok(3)))
    s, t = EPS[0], tuple(-1 if i < 3 else 1 for i in range(5))
    lo, up = pair_bounds(s, t)
    det.append(("pair constant c_3 = 1/2 claimed", not (lo == up == F(1, 2))))
    m = F(3)
    sv = EPS[5]
    det.append(("quadratic inequality with 5 instead of 4",
                not (dot([m * x for x in sv], [m * x for x in sv]) >= m * m + 5 * m * m)))
    diam_ok, sum_ok, A, dual, rows_ok, primal = hadamard(3)
    det.append(("Hadamard filling with psi = (a_x-a_y)/3", not rows_ok))
    c_bad = make_c(3, False)
    md, mg, _ = lex_extension_maxdefect(c_bad, 3, 2)
    det.append(("lexicographic extension without |c| <= 1", md > 1))
    vals = [two_tree_max_residual(25, use_midpoint=False) for _ in range(5)]
    det.append(("2-tree insertion without midpoint", max(vals) > 1))
    for name, d in det:
        print(("  detected " if d else "  NOT DETECTED ") + name)
    record("(g) all %d broken controls detected" % len(det), all(d for _, d in det))


def main():
    check_a()
    check_b()
    check_c()
    check_d()
    check_e()
    check_f()
    controls()
    ok = all(o for _, o in RESULTS)
    print("%d checks, %d passed" % (len(RESULTS), sum(o for _, o in RESULTS)))
    if "--tamper" in sys.argv:
        # self-test of the final verdict: pretend the pair constant c_3 were 1/2
        C_H[3] = F(1, 2)
        RESULTS.clear()
        check_b()
        ok = all(o for _, o in RESULTS)
    print("RESULT: as stated" if ok else "RESULT: FAILED")


if __name__ == "__main__":
    main()
