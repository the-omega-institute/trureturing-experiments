#!/usr/bin/env python3
"""Exact check of the multi-rate strand templates of chordal-strand-lower-bound.md (d=5 and d=6).

For each configuration and each T in its list the program builds the explicit graph G_T and checks
  * the vertex order is a perfect elimination order, so G_T is chordal;
  * every triangle of G_T (enumerated from the adjacency alone) has defect of l_1 norm <= 1;
  * the flow is a closed circulation (zero divergence at every vertex);
  * N = sum_e <phi_e, g_e> and M = sum_e ||phi_e||_inf have the stated closed forms;
  * the triangle defects of every period coincide with those of the first period (periodicity).
Weak duality (Lemma 1 of the note) gives kappa(l_1^d) >= N/M for every T, hence kappa(l_1^5) >= 35/23 and
kappa(l_1^6) >= 23/15. Standard library only; exact rational arithmetic.
Each check prints one line; the last line is 'RESULT: as stated' or 'RESULT: FAILED' (exit code 1).
"""
import itertools, sys
from fractions import Fraction as Fr

ok_all = True
def report(name, ok, detail=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(("PASS " if ok else "FAIL ") + name + ((": " + detail) if detail else ""))

def l1(v): return sum(abs(t) for t in v)
def linf(v): return max(abs(t) for t in v)
def add(u, v): return tuple(a + b for a, b in zip(u, v))
def sub(u, v): return tuple(a - b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)
def dot(u, v): return sum(a * b for a, b in zip(u, v))

CONFIGS = [
    dict(name="d=5", D=5, VAL=35, COST=23,
         X=[(0, 0, 0, 0, 0), (2, -1, 1, 0, 1), (0, -1, 1, -2, 0), (0, 0, 1, -2, 1), (0, -1, 0, -2, 1), (2, 0, 0, -2, 0)],
         R=[2, 3, 2, 2, 2, 2],
         F=[(2, -2, 2, -2, 2), (-3, 3, -3, -3, -3), (1, 1, -1, 1, 1), (1, -1, -1, 1, -1), (1, 1, 1, 1, -1), (-2, -2, 2, 2, 2)],
         SCHED=[1, 0, 2, 3, 4, 5, 1, 0, 2, 3, 4, 5, 1],
         C0={}, TS=[1, 2, 13, 55, 120], BEAT=55),
    dict(name="d=6", D=6, VAL=115, COST=75,
         X=[(0, 0, 0, 0, 0, 0), (1, -3, -2, 0, 1, 0), (0, -3, 0, -2, 0, 3), (1, 1, -2, 0, 0, 3), (0, 1, -2, 0, 1, 3), (1, 1, 0, -2, 1, 0), (0, 0, -2, -2, 0, 0)],
         R=[3, 4, 5, 4, 4, 4, 3],
         F=[(1, -1, -1, -1, 1, 1), (-4, 4, 4, -4, -4, 4), (5, 5, -5, 5, 5, -5), (-2, -2, 2, -2, 2, -2), (2, -2, 2, -2, -2, -2), (-3, -3, -3, 3, -3, 3), (1, -1, 1, 1, 1, 1)],
         SCHED=[5, 1, 6, 0, 2, 3, 4, 5, 1, 2, 3, 4, 6, 0, 5, 2, 1, 3, 4, 2, 5, 6, 0, 1, 3, 4, 2],
         C0={(0, 1): "-1/24 1/12 0 0 0 -1/24", (0, 2): "0 0 -1/12 0 0 0", (0, 3): "0 -1/8 -1/12 -1/24 0 0",
             (0, 4): "0 0 -1/12 -1/24 0 0", (0, 5): "-1/12 0 0 1/24 -1/24 -1/12", (0, 6): "0 1/24 1/24 1/24 0 -1/8",
             (1, 2): "0 1/8 1/24 0 -1/24 0", (1, 3): "-1/24 0 0 -1/24 0 -1/24", (1, 4): "-1/24 1/24 0 -1/24 -1/24 -1/24",
             (1, 5): "0 -1/4 -1/24 1/24 0 -1/24", (1, 6): "1/24 -1/8 0 1/12 1/24 1/24", (2, 3): "1/24 0 -1/24 1/12 0 0",
             (2, 4): "0 1/12 -1/8 1/8 0 0", (2, 5): "0 -1/8 1/12 -1/8 1/24 1/12", (2, 6): "0 -1/24 0 0 0 0",
             (3, 4): "0 0 0 0 1/24 0", (3, 5): "1/24 1/8 -1/24 0 0 1/24", (3, 6): "0 1/12 0 0 0 0",
             (4, 5): "0 1/8 0 -1/24 1/24 0", (5, 6): "1/8 -1/24 1/8 1/8 1/12 1/8"},
         TS=[1, 2, 22, 60], BEAT=22),
]

def check_config(cf):
    D, X, R, F, SCHED = cf["D"], cf["X"], cf["R"], cf["F"], cf["SCHED"]
    m = len(X); nm = cf["name"]; ZERO = tuple(Fr(0) for _ in range(D))
    C0 = {}
    for a, b in itertools.combinations(range(m), 2):
        v = tuple(Fr(t) for t in cf["C0"].get((a, b), " ".join(["0"] * D)).split())
        C0[(a, b)] = v; C0[(b, a)] = neg(v)
    report(nm + ": schedule has r_a events of strand a per period", all(SCHED.count(a) == R[a] for a in range(m)))
    report(nm + ": flows sum to zero", all(sum(F[a][i] for a in range(m)) == 0 for i in range(D)))
    report(nm + ": balls pairwise intersect, |x_a-x_b|_1 <= r_a+r_b",
           all(l1(sub(X[a], X[b])) <= R[a] + R[b] for a, b in itertools.combinations(range(m), 2)))
    val = -sum(dot(F[a], X[a]) for a in range(m)); cost = sum(R[a] * linf(F[a]) for a in range(m))
    report(nm + ": -sum<F_a,x_a> = %d and sum r_a|F_a|_inf = %d" % (cf["VAL"], cf["COST"]),
           val == cf["VAL"] and cost == cf["COST"], "ratio %s" % Fr(val, cost))
    report(nm + ": initial state has |C0_ab|_1 <= 1", all(l1(v) <= 1 for v in C0.values()))
    U = {(a, b): tuple(Fr(X[b][i] - X[a][i], R[a] + R[b]) for i in range(D)) for a in range(m) for b in range(m) if a != b}
    cN = sum(dot(F[a], C0[(0, a)]) for a in range(1, m))
    M0 = sum(linf(F[a]) for a in range(1, m)) + sum(linf(F[a]) for a in range(m))

    def build(T):
        adj, g, phi, period = {}, {}, {}, {}
        def add_vertex(v, per, strand, pos): adj[v] = set(); period[v] = (per, strand, pos)
        def add_edge(x, y, gxy):
            if x > y: x, y, gxy = y, x, neg(gxy)
            adj[x].add(y); adj[y].add(x); g[(x, y)] = gxy
        def add_flow(x, y, vec):
            vec = tuple(Fr(t) for t in vec)
            if x > y: x, y, vec = y, x, neg(vec)
            phi[(x, y)] = add(phi.get((x, y), ZERO), vec)
        for v in range(m): add_vertex(v, -1, v, -1)
        for a, b in itertools.combinations(range(m), 2): add_edge(a, b, C0[(a, b)])
        for a in range(1, m): add_flow(0, a, F[a])
        tops = list(range(m)); nxt = m
        G = dict(C0)                                    # G[(a,b)] = g(top_a, top_b)
        for t in range(T):
            for k, a in enumerate(SCHED):
                w = nxt; nxt += 1; add_vertex(w, t, a, k)
                add_edge(tops[a], w, ZERO); add_flow(tops[a], w, F[a])    # strand edge: zero gain, flow F_a
                for b in range(m):
                    if b == a: continue
                    new = add(G[(a, b)], U[(a, b)])     # every event of a or b moves G_ab by u_ab
                    add_edge(w, tops[b], new); G[(a, b)] = new; G[(b, a)] = neg(new)
                tops[a] = w
        end = nxt; add_vertex(end, T, -1, -1)
        for a in range(m):
            add_edge(tops[a], end, tuple(Fr(-T * t) for t in X[a]))       # g(top_a, end) = -T x_a
            add_flow(tops[a], end, F[a])
        return adj, g, phi, period

    def gain(g, x, y): return g[(x, y)] if x < y else neg(g[(y, x)])
    for T in cf["TS"]:
        adj, g, phi, period = build(T)
        peo = all(y in adj[x] for v in adj for x, y in itertools.combinations(sorted(u for u in adj[v] if u < v), 2))
        worst = Fr(0); ntri = 0; per_defects = {}
        for x in adj:
            for y in adj[x]:
                if y <= x: continue
                for z in adj[x] & adj[y]:
                    if z <= y: continue
                    ntri += 1
                    dvec = sub(add(gain(g, x, y), gain(g, y, z)), gain(g, x, z))
                    worst = max(worst, l1(dvec))
                    tz, az, kz = period[z]
                    if 0 <= tz < T:   # key: position in the period and the strands of the two older vertices
                        key = (kz, frozenset((period[x][1], period[y][1])))
                        per_defects.setdefault(tz, {})[key] = min(dvec, neg(dvec))   # defect up to orientation
        periodic = all(per_defects.get(t) == per_defects.get(0) for t in range(T))
        div_ok = True
        for v in adj:
            s = ZERO
            for u in adj[v]:
                e = (min(u, v), max(u, v))
                if e in phi: s = add(s, phi[e] if u < v else neg(phi[e]))
            if s != ZERO: div_ok = False
        N = sum(dot(phi[e], g[e]) for e in phi); Mass = sum(linf(phi[e]) for e in phi); q = Fr(N) / Mass
        report(nm + " T=%d: perfect elimination order, %d vertices" % (T, len(adj)), peo)
        report(nm + " T=%d: all %d triangle defects have l_1 norm <= 1" % (T, ntri), worst <= 1, "max %s" % worst)
        report(nm + " T=%d: defects of every period equal those of period 0" % T, periodic)
        report(nm + " T=%d: flow is a closed circulation" % T, div_ok)
        report(nm + " T=%d: N = %d T + %s and M = %d T + %s" % (T, cf["VAL"], cN, cf["COST"], M0),
               N == cf["VAL"] * T + cN and Mass == cf["COST"] * T + M0, "N/M = %s ~ %.6f" % (q, float(q)))
        if T == cf["BEAT"]:
            report(nm + " T=%d: N/M > 3/2" % T, q > Fr(3, 2), str(q))
    # closed form: N/M = (VAL T + cN)/(COST T + M0) increases to VAL/COST when cN*COST < VAL*M0
    report(nm + ": (VAL T + cN)/(COST T + M0) increases with T to %s" % Fr(cf["VAL"], cf["COST"]),
           cN * cf["COST"] < cf["VAL"] * M0, "cN=%s M0=%s" % (cN, M0))

for cf in CONFIGS:
    check_config(cf)
print("RESULT: as stated" if ok_all else "RESULT: FAILED")
sys.exit(0 if ok_all else 1)
