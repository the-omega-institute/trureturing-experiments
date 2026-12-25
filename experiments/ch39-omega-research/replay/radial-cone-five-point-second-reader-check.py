#!/usr/bin/env python3
"""Second-reader check of radial-cone-five-point-witness.md, written from the definitions.

Twelve rays in three cosets of four.  An edge carries weights (x, y, z) for the relations same ray,
different coset, same coset other ray.  The three terminal edges are fitted to the pair tables
P(same ray) = 23/200 and P(same coset, other ray) = 9/40 by a damped Newton iteration in 70-digit
decimals; hidden sums are exact fractions.  The script recomputes the triangle value, the two
five-vertex witnesses, a control without the hidden edge, and the two fan graphs, and compares the
readings with the bounds stated in the note.  It then checks the mixture with q = 7/240 exactly, and
compares the coset form of the lower-end inequality used by radial-cone-lower-end-inequality-check.c
with a direct sum over all ray labelings on random multigraphs.  Uses none of the certificate's code.
Standard library only.  Ends with RESULT: as stated (exit 0) or RESULT: FAILED (exit 1).

    python3 radial-cone-five-point-second-reader-check.py
"""
import itertools, sys
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
getcontext().prec = 70
R = range(12)
def rel(a, b):
    return 0 if a == b else (2 if a // 4 == b // 4 else 1)
reps = {}; cnt = {}
for t in itertools.product(R, repeat=3):
    k = (rel(t[0], t[1]), rel(t[0], t[2]), rel(t[1], t[2]))
    reps.setdefault(k, t); cnt[k] = cnt.get(k, 0) + 1
KS = sorted(reps)
assert len(KS) == 12 and sum(cnt.values()) == 1728

def hidden_brute(edges, m):
    """edges: list of (u, v, (x,y,z)); vertices 0,1,2 terminals, 3.. hidden."""
    W = {}
    for k in KS:
        t = reps[k]; s = F(0)
        for h in itertools.product(R, repeat=m):
            lab = t + h; w = F(1)
            for (u, v, wt) in edges:
                w *= wt[rel(lab[u], lab[v])]
                if w == 0: break
            s += w
        W[k] = s
    return W

def hidden_fan(path, arms):
    """A - h1 - ... - hm - B along path edges (m+1 of them); arms[i] joins h_{i+1} to C."""
    m = len(arms); assert len(path) == m + 1
    W = {}
    for k in KS:
        tA, tB, tC = reps[k]
        v = [path[0][rel(tA, h)] * arms[0][rel(tC, h)] for h in R]
        for i in range(1, m):
            v = [sum(v[g] * path[i][rel(g, h)] for g in R) * arms[i][rel(tC, h)] for h in R]
        W[k] = sum(v[h] * path[m][rel(h, tB)] for h in R)
    return W

def law(W, th):
    # th = [X_AB, Z_AB, X_AC, Z_AC, X_BC, Z_BC]
    num = {}
    for k in KS:
        w = D(cnt[k]) * W[k]
        for p in range(3):
            if k[p] == 0: w *= th[2 * p]
            elif k[p] == 2: w *= th[2 * p + 1]
        num[k] = w
    Zs = sum(num.values())
    return {k: num[k] / Zs for k in KS}

def resid(W, th):
    p = law(W, th); out = []
    for pr in range(3):
        out.append(sum(p[k] for k in KS if k[pr] == 0) - D(23) / D(200))
        out.append(sum(p[k] for k in KS if k[pr] == 2) - D(9) / D(40))
    return out

def solve(A, b):
    n = len(b); M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c])); M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * bb for a, bb in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]

def fit(Wf, th0):
    W = {k: D(Wf[k].numerator) / D(Wf[k].denominator) for k in KS}
    th = [D(str(x)) for x in th0]; h = D(10) ** -30
    for it in range(200):
        r = resid(W, th); nr = max(abs(x) for x in r)
        if nr < D(10) ** -55: break
        J = [[None] * 6 for _ in range(6)]
        for j in range(6):
            tp = th[:]; tp[j] += h; rp = resid(W, tp)
            for i in range(6): J[i][j] = (rp[i] - r[i]) / h
        d = solve(J, [-x for x in r])
        lam = D(1)
        while True:
            tn = [a + lam * b for a, b in zip(th, d)]
            if all(x > 0 for x in tn) and max(abs(x) for x in resid(W, tn)) < nr: break
            lam /= 2
            if lam < D(10) ** -20: raise SystemExit("line search failed")
        th = tn
    return th, law(W, th)[(2, 2, 2)], max(abs(x) for x in resid(W, th)), it

ONE = (F(1), F(1), F(1))
def cone(w):
    x, y, z = w
    return x >= y >= z >= 0 and x + z >= 2 * y

OK = True
def check(name, cond, detail=""):
    global OK
    OK = OK and bool(cond)
    print("%-62s %s  %s" % (name, "ok" if cond else "FAIL", detail))

Wtri = {k: F(1) for k in KS}
th, qtri, rs, it = fit(Wtri, [1.37, 0.91] * 3)
check("triangle value inside the bracket of the appendix",
      D("0.030791813311668") < qtri < D("0.030791813311670") and rs < D(10) ** -50,
      "q_tri = %s, X = %s, Z = %s" % (str(qtri)[:22], str(th[0])[:14], str(th[1])[:14]))

LAWS = {}
def report(name, W, th0, gap_lo, gap_hi, slack_lo):
    """fit, then check gap_lo < q_tri - q < gap_hi and cone slack > slack_lo"""
    pos = all(W[k] > 0 for k in KS)
    th, q, rs, it = fit(W, th0)
    X = th[0::2]; Z = th[1::2]
    slack = min(min(x - 1 for x in X), min(1 - z for z in Z), min(x + z - 2 for x, z in zip(X, Z)))
    gap = qtri - q
    LAWS[name] = law({k: D(W[k].numerator) / D(W[k].denominator) for k in KS}, th)
    check("%s: fit, cone and reading" % name,
          pos and rs < D(10) ** -50 and D(gap_lo) < gap < D(gap_hi) and slack > D(slack_lo),
          "q_tri - q = %.7e, cone slack %.3e, AB=(%s,1,%s) AC=(%s,1,%s) BC=(%s,1,%s)"
          % ((gap, slack) + tuple(str(v)[:12] for v in th)))

A, B, C, h1, h2 = 0, 1, 2, 3, 4
for name, hard in (("W0", (F(10), F(1), F(0))), ("W1", (F(10), F(1), F(1, 100)))):
    eq = (F(3, 2), F(1), F(1)); hh = (F(9, 5), F(1), F(1))
    edges = [(C, h1, hard), (C, h2, hard), (B, h1, eq), (A, h2, eq), (h1, h2, hh)]
    assert all(cone(e[2]) for e in edges)
    report(name, hidden_brute(edges, 2), [1.37, 0.91, 1.07, 0.93, 1.07, 0.93],
           "4.77e-7" if name == "W0" else "4.26e-7", "5e-7", "2e-3")

# degenerate control: drop the h1-h2 edge -> must give q_tri again
edges = [(C, h1, (F(10), F(1), F(0))), (C, h2, (F(10), F(1), F(0))), (B, h1, (F(3, 2), F(1), F(1))), (A, h2, (F(3, 2), F(1), F(1)))]
report("control without the edge h1h2 (reading must be q_tri)", hidden_brute(edges, 2),
       [1.37, 0.91, 1.07, 0.93, 1.07, 0.93], "-1e-40", "1e-40", "4e-2")

def e(x): return (F(x), F(1), F(1))
F3p = [e("2267/1000"), e("2753/1000"), e("2753/1000"), e("2267/1000")]
F3a = [(F(1551, 500), F(1), F(0)), e("1961/250"), (F(1551, 500), F(1), F(0))]
assert all(cone(w) for w in F3p + F3a)
W3 = hidden_fan(F3p, F3a)
# cross-check the transfer computation against brute force on 12^3 hidden labelings
edges3 = [(A, 3, F3p[0]), (3, 4, F3p[1]), (4, 5, F3p[2]), (5, B, F3p[3]), (C, 3, F3a[0]), (C, 4, F3a[1]), (C, 5, F3a[2])]
check("F3: transfer computation equals the sum over 12^3 hidden labelings", hidden_brute(edges3, 3) == W3)
report("F3", W3, [1.37, 0.91, 1.0005, 0.9998, 1.0005, 0.9998], "1.99e-6", "2.1e-6", "2e-4")
F6p = [e("2267/1000"), e("2451/250"), e("2719/250"), e("5439/500"), e("2719/250"), e("2451/250"), e("2267/1000")]
F6a = [(F(2), F(1), F(0))] + [e("443/200")] * 4 + [(F(2), F(1), F(0))]
assert all(cone(w) for w in F6p + F6a)
report("F6", hidden_fan(F6p, F6a), [1.37, 0.91, 1.0005, 0.9998, 1.0005, 0.9998], "3.50e-6", "3.6e-6", "2e-4")

# ---------------------------------------------------------------- lower end: mixture and inequality
def group(k):
    z, tw = k.count(0), k.count(2)
    if k == (0, 0, 0): return "E"
    if k == (2, 2, 2): return "O"
    if z == 1 and tw == 2: return "F"
    if z == 1: return "G"
    if tw == 1: return "H"
    return "J"
COEF = {"E": 1, "F": -3, "G": 1, "O": 7, "H": -1, "J": 1}
def lhs(mass):
    return sum(COEF[group(k)] * mass[k] for k in mass)

def one_edge_law(w, pair):
    m = {k: F(cnt[k]) * w[k[pair]] for k in KS}
    s = sum(m.values())
    return {k: v / s for k, v in m.items()}
U = one_edge_law(ONE, 0)
Mx = {k: sum(one_edge_law((F(1), F(0), F(0)), p)[k] for p in range(3)) / 3 for k in KS}
Hx = {k: sum(one_edge_law((F(2), F(1), F(0)), p)[k] for p in range(3)) / 3 for k in KS}
mix = {k: F(7, 10) * U[k] + F(3, 40) * Mx[k] + F(9, 40) * Hx[k] for k in KS}
tables = all(sum(mix[k] for k in KS if k[p] == 0) == F(23, 200) and
             sum(mix[k] for k in KS if k[p] == 2) == F(9, 40) for p in range(3))
check("mixture 7/10 U + 3/40 M + 9/40 H meets the three tables, q = 7/240",
      tables and mix[(2, 2, 2)] == F(7, 240) and sum(mix.values()) == 1)
check("the linear form vanishes on U, M, H", lhs(U) == 0 and lhs(Mx) == 0 and lhs(Hx) == 0)
dev = max(abs(lhs(LAWS[n]) - (12 * LAWS[n][(2, 2, 2)] - D(7) / D(20))) for n in ("W0", "W1", "F3", "F6"))
check("under the tables the linear form equals 12 q - 7/20 (fitted laws)", dev < D(10) ** -50, "max deviation %.1e" % dev)

import random
def direct_form(n, mult):
    """sum over all 12^n ray labelings of a (2,1,0)-multigraph; returns (linear form, partition sum)"""
    edges = [(u, v, m) for (u, v), m in mult.items() if m]
    mass = {}
    for lab in itertools.product(R, repeat=n):
        w = 1
        for u, v, m in edges:
            r = rel(lab[u], lab[v])
            if r == 2: w = 0; break
            if r == 0: w <<= m
        if w:
            k = (rel(lab[0], lab[1]), rel(lab[0], lab[2]), rel(lab[1], lab[2]))
            mass[k] = mass.get(k, 0) + w
    return lhs(mass), sum(mass.values())

def coset_form(n, mult):
    """the same two numbers from coset colourings: 4^(components) * 2^(monochromatic edges)"""
    edges = [(u, v, m) for (u, v), m in mult.items() if m]
    tot = F(0); Zs = 0
    for c in itertools.product(range(3), repeat=n):
        par = list(range(n)); mono = 0
        def find(a):
            while par[a] != a: a = par[a]
            return a
        for u, v, m in edges:
            if c[u] == c[v]:
                mono += m; a, b = find(u), find(v)
                if a != b: par[a] = b
        comp = sum(1 for i in range(n) if find(i) == i)
        w = 4 ** comp * 2 ** mono
        r = [find(i) for i in range(3)]
        sab, sac, sbc = c[0] == c[1], c[0] == c[2], c[1] == c[2]
        if sab and sac:
            d = len(set(r)); g = F(-2) if d == 2 else F(1)
        elif sab: g = F(1) if r[0] == r[1] else F(-1, 2)
        elif sac: g = F(1) if r[0] == r[2] else F(-1, 2)
        elif sbc: g = F(1) if r[1] == r[2] else F(-1, 2)
        else: g = F(1)
        tot += w * g; Zs += w
    return tot, Zs

rng = random.Random(151)
same = True; nonneg = True; tested = 0
pairs4 = list(itertools.combinations(range(4), 2)); pairs5 = list(itertools.combinations(range(5), 2))
cases = [(4, dict(zip(pairs4, bits))) for bits in itertools.product((0, 1), repeat=6)]
cases += [(4, {p: rng.choice((0, 0, 1, 2, 3)) for p in pairs4}) for _ in range(40)]
cases += [(5, {p: rng.choice((0, 0, 1, 2, 3)) for p in pairs5}) for _ in range(10)]
for n, mult in cases:
    a = direct_form(n, mult); b = coset_form(n, mult)
    same = same and a[0] == b[0] and a[1] == b[1]
    nonneg = nonneg and a[0] >= 0
    tested += 1
check("coset form of the inequality equals the direct sum over ray labelings", same, "%d multigraphs" % tested)
check("the inequality holds on these multigraphs", nonneg)
print("RESULT: as stated" if OK else "RESULT: FAILED")
sys.exit(0 if OK else 1)
