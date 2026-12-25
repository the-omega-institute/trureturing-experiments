#!/usr/bin/env python3
"""Second-reader check of the multi-rate strand lower bounds
    kappa(l_1^5) >= 35/23  and  kappa(l_1^6) >= 23/15,
written from the statement of the construction alone.  Exact rational arithmetic for the
graphs; one floating-point linear programme per small graph as an end-to-end control.
Run: python3 -I chordal-strand-lower-bound-second-reader.py   (standard library, numpy and scipy)
Last line: 'RESULT: all as stated' (exit 0) or 'RESULT: FAILED' (exit 1)."""
import itertools, sys
from fractions import Fraction as Q

D5 = dict(d=5,
    x=[(0,0,0,0,0),(2,-1,1,0,1),(0,-1,1,-2,0),(0,0,1,-2,1),(0,-1,0,-2,1),(2,0,0,-2,0)],
    r=[2,3,2,2,2,2],
    F=[(2,-2,2,-2,2),(-3,3,-3,-3,-3),(1,1,-1,1,1),(1,-1,-1,1,-1),(1,1,1,1,-1),(-2,-2,2,2,2)],
    order=[1,0,2,3,4,5,1,0,2,3,4,5,1], start={}, val=35, cost=23, n0=0, m0=18)
D6 = dict(d=6,
    x=[(0,0,0,0,0,0),(1,-3,-2,0,1,0),(0,-3,0,-2,0,3),(1,1,-2,0,0,3),(0,1,-2,0,1,3),(1,1,0,-2,1,0),(0,0,-2,-2,0,0)],
    r=[3,4,5,4,4,4,3],
    F=[(1,-1,-1,-1,1,1),(-4,4,4,-4,-4,4),(5,5,-5,5,5,-5),(-2,-2,2,-2,2,-2),(2,-2,2,-2,-2,-2),(-3,-3,-3,3,-3,3),(1,-1,1,1,1,1)],
    order=[5,1,6,0,2,3,4,5,1,2,3,4,6,0,5,2,1,3,4,2,5,6,0,1,3,4,2],
    start={(0,1):"-1/24 1/12 0 0 0 -1/24",(0,2):"0 0 -1/12 0 0 0",(0,3):"0 -1/8 -1/12 -1/24 0 0",
           (0,4):"0 0 -1/12 -1/24 0 0",(0,5):"-1/12 0 0 1/24 -1/24 -1/12",(0,6):"0 1/24 1/24 1/24 0 -1/8",
           (1,2):"0 1/8 1/24 0 -1/24 0",(1,3):"-1/24 0 0 -1/24 0 -1/24",(1,4):"-1/24 1/24 0 -1/24 -1/24 -1/24",
           (1,5):"0 -1/4 -1/24 1/24 0 -1/24",(1,6):"1/24 -1/8 0 1/12 1/24 1/24",(2,3):"1/24 0 -1/24 1/12 0 0",
           (2,4):"0 1/12 -1/8 1/8 0 0",(2,5):"0 -1/8 1/12 -1/8 1/24 1/12",(2,6):"0 -1/24 0 0 0 0",
           (3,4):"0 0 0 0 1/24 0",(3,5):"1/24 1/8 -1/24 0 0 1/24",(3,6):"0 1/12 0 0 0 0",
           (4,5):"0 1/8 0 -1/24 1/24 0",(5,6):"1/8 -1/24 1/8 1/8 1/12 1/8"},
    val=115, cost=75, n0=1, m0=35)

bad = []
def say(k, text, ok):
    print(("%d %s" % (k, text)) + ("" if ok else "   <-- FAILED"))
    if not ok: bad.append(k)
vadd = lambda u, v: tuple(a + b for a, b in zip(u, v))
vsub = lambda u, v: tuple(a - b for a, b in zip(u, v))
vneg = lambda u: tuple(-a for a in u)
n1 = lambda u: sum(abs(a) for a in u)
ninf = lambda u: max(abs(a) for a in u)
ip = lambda u, v: sum(a * b for a, b in zip(u, v))

def make(cfg, T):
    """Return (number of vertices, gain on ordered pairs, flow on ordered pairs)."""
    d, x, r, F = cfg["d"], cfg["x"], cfg["r"], cfg["F"]
    m = len(x); zero = tuple(Q(0) for _ in range(d))
    gain, flow = {}, {}
    def put(p, q, v):
        gain[(p, q)] = tuple(Q(t) for t in v); gain[(q, p)] = vneg(gain[(p, q)])
    for a in range(m):
        for b in range(a + 1, m):
            s = cfg["start"].get((a, b))
            put(a, b, [Q(t) for t in s.split()] if s else zero)
    for a in range(1, m): flow[(0, a)] = tuple(Q(t) for t in F[a])
    tip = list(range(m)); nv = m
    for _ in range(T):
        for a in cfg["order"]:
            w = nv; nv += 1
            old = tip[a]
            for b in range(m):
                if b == a: continue
                step = tuple(Q(x[b][i] - x[a][i], r[a] + r[b]) for i in range(d))
                put(w, tip[b], vadd(gain[(old, tip[b])], step))      # g(w, t_b) = g(t_a, t_b) + u_ab
            put(old, w, zero)                                          # strand edge
            flow[(old, w)] = tuple(Q(t) for t in F[a])
            tip[a] = w
    z = nv; nv += 1
    for a in range(m):
        put(tip[a], z, tuple(Q(-T * t) for t in x[a]))
        flow[(tip[a], z)] = tuple(Q(t) for t in F[a])
    return nv, gain, flow

def chordal(nv, gain):
    """Maximum cardinality search, then test that the reverse order is a perfect elimination order."""
    nb = [set() for _ in range(nv)]
    for (p, q) in gain: nb[p].add(q)
    weight = [0] * nv; seen = [False] * nv; order = []
    for _ in range(nv):
        v = max((u for u in range(nv) if not seen[u]), key=lambda u: weight[u])
        seen[v] = True; order.append(v)
        for u in nb[v]:
            if not seen[u]: weight[u] += 1
    pos = {v: i for i, v in enumerate(order)}
    for v in order:
        earlier = [u for u in nb[v] if pos[u] < pos[v]]
        if earlier:
            p = max(earlier, key=lambda u: pos[u])
            if any(u != p and u not in nb[p] for u in earlier): return False
    return True

def triangles(nv, gain, brute):
    nb = [set() for _ in range(nv)]
    for (p, q) in gain: nb[p].add(q)
    worst = Q(0); count = 0
    if brute:
        it = (t for t in itertools.combinations(range(nv), 3) if t[1] in nb[t[0]] and t[2] in nb[t[0]] and t[2] in nb[t[1]])
    else:
        it = ((p, q, s) for p in range(nv) for q in nb[p] if q > p for s in (nb[p] & nb[q]) if s > q)
    for p, q, s in it:
        count += 1
        worst = max(worst, n1(vsub(vadd(gain[(p, q)], gain[(q, s)]), gain[(p, s)])))
    return count, worst

def circulation(nv, cfg, flow, gain):
    d = cfg["d"]; div = [tuple(Q(0) for _ in range(d)) for _ in range(nv)]
    for (p, q), v in flow.items():
        div[p] = vadd(div[p], v); div[q] = vsub(div[q], v)
    closed = all(all(t == 0 for t in v) for v in div)
    N = sum(ip(v, gain[e]) for e, v in flow.items()); M = sum(ninf(v) for v in flow.values())
    return closed, N, M

def lp_value(nv, cfg, gain):
    """min C such that some potential has l_1 residual <= C on every edge (floating point)."""
    import numpy as np
    from scipy.optimize import linprog
    d = cfg["d"]; edges = [e for e in gain if e[0] < e[1]]
    nu = nv * d; ns = len(edges) * d; nvar = nu + ns + 1
    rows, rhs = [], []
    for k, (p, q) in enumerate(edges):
        g = gain[(p, q)]
        for i in range(d):
            for sg in (1, -1):                      # sg*(g_i + u_p,i - u_q,i) <= s_k,i
                row = np.zeros(nvar); row[p * d + i] = sg; row[q * d + i] = -sg; row[nu + k * d + i] = -1
                rows.append(row); rhs.append(-sg * float(g[i]))
        row = np.zeros(nvar); row[nu + k * d: nu + k * d + d] = 1; row[-1] = -1
        rows.append(row); rhs.append(0.0)
    c = np.zeros(nvar); c[-1] = 1
    res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(None, None)] * nu + [(0, None)] * (ns + 1), method="highs")
    return res.fun if res.status == 0 else None

k = 0
for cfg, Ts, beat in ((D5, (1, 2, 3, 55, 77), 55), (D6, (1, 2, 22, 31), 22)):
    d, x, r, F = cfg["d"], cfg["x"], cfg["r"], cfg["F"]; m = len(x); name = "d=%d" % d
    k += 1
    data_ok = (all(sum(F[a][i] for a in range(m)) == 0 for i in range(d))
               and all(n1(vsub(x[a], x[b])) <= r[a] + r[b] for a in range(m) for b in range(a))
               and -sum(ip(F[a], x[a]) for a in range(m)) == cfg["val"]
               and sum(r[a] * ninf(F[a]) for a in range(m)) == cfg["cost"]
               and all(cfg["order"].count(a) == r[a] for a in range(m)))
    say(k, "%s data: flows sum to zero, balls pairwise intersect, value %d, cost %d, r_a events per period" % (name, cfg["val"], cfg["cost"]), data_ok)
    for T in Ts:
        nv, gain, flow = make(cfg, T)
        cnt, worst = triangles(nv, gain, brute=(T <= 2))
        closed, N, M = circulation(nv, cfg, flow, gain)
        k += 1
        say(k, "%s T=%d: %d vertices, chordal, %d triangles with largest defect %s, closed flow, N=%s, M=%s, N/M=%s"
            % (name, T, nv, cnt, worst, N, M, Q(N, M)),
            chordal(nv, gain) and worst <= 1 and closed and N == cfg["val"] * T + cfg["n0"] and M == cfg["cost"] * T + cfg["m0"])
        if T == beat:
            k += 1; say(k, "%s T=%d: N/M = %s exceeds 3/2" % (name, T, Q(N, M)), Q(N, M) > Q(3, 2))
        if T <= (3 if d == 5 else 1):
            v = lp_value(nv, cfg, gain); k += 1
            say(k, "%s T=%d: best potential found by linear programming has largest residual %.6f >= N/M = %.6f"
                % (name, T, v, float(Q(N, M))), v is not None and v >= float(Q(N, M)) - 1e-7)
# both limits and the comparison with the table value 3/2
k += 1; say(k, "limits 35/23 and 23/15 exceed 3/2 and stay below 15/8", Q(3, 2) < Q(35, 23) < Q(23, 15) < Q(15, 8))
print("RESULT: all as stated" if not bad else "RESULT: FAILED")
sys.exit(0 if not bad else 1)
