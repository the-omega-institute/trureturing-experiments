#!/usr/bin/env python3
"""Second reader, part 9 (floating point): the graphs of class H that approach q_s, without leaf arms (Proposition 13 of the four-switch note).

Graph: hidden h_a,h_b,h_c, terminals a,b,c, edges h_t t = (2,1,0); one clique joined to h_a,h_b,h_c; for every terminal t one clique joined to
t and the two h_s, s != t.  Clique edges (1+b,1,1), other edges (1+g,1,1).  So every terminal meets exactly one edge with y>z, everything else is (x,y,y).
The sum over a clique of n vertices is n! [tau^n] prod over the 12 rays of A_m(tau), A_m = sum (1+b)^(N(N-1)/2) (1+g)^(m N) tau^N/N!.
For given (n, g) the two clique weights b_S, b_P are solved from Lambda = 1/25, M = 1/100; the reading is then compared with q_s.
The factors are checked against a direct sum over the rays of the clique for n = 1,2,3, the reading of the limit law against its closed form.
Everything is double precision in the log domain: evidence, not a proof.
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, math, sys, time
import numpy as np
OK = True; T0 = time.time()
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
def conv(a, b):
    n = len(a); out = np.empty(n)
    for k in range(n):
        s = a[:k + 1] + b[k::-1]; m = s.max(); out[k] = m + math.log(np.exp(s - m).sum())
    return out
def last(a, b): s = a + b[::-1]; m = s.max(); return m + math.log(np.exp(s - m).sum())
LG = np.array([math.lgamma(k + 1) for k in range(20001)])
def factors(n, b, g):
    """F_2/F_1 and F_3/F_1: two, three of the outer points on one ray, against none"""
    N = np.arange(n + 1.0); base = N * (N - 1) / 2 * math.log1p(b) - LG[:n + 1]; A = [base + m * math.log1p(g) * N for m in range(4)]
    z2 = conv(A[0], A[0]); z4 = conv(z2, z2); z8 = conv(z4, z4); z9 = conv(z8, A[0]); z10 = conv(z8, z2); z11 = conv(z10, A[0])
    o2 = conv(A[1], A[1]); o3 = conv(o2, A[1]); t = conv(A[2], A[1]); l1 = last(o3, z9)
    return math.exp(last(t, z10) - l1), math.exp(last(A[3], z11) - l1)
def direct(n, b, g):
    out = []
    for ext in ((0, 1, 2), (0, 0, 1), (0, 0, 0)):
        s = 0.
        for c in itertools.product(range(12), repeat=n):
            w = 1.
            for i in range(n):
                for j in range(i): w *= 1 + b if c[i] == c[j] else 1
                for e in ext: w *= 1 + g if c[i] == e else 1
            s += w
        out.append(s)
    return out[1] / out[0], out[2] / out[0]
check('clique factors: generating function against direct sums over rays', max(abs(x / y - 1) for n in (1, 2, 3) for b, g in ((.3, .7), (2., 5.)) for x, y in zip(factors(n, b, g), direct(n, b, g))) < 1e-12)
co = np.arange(12) // 4; K = np.where(co[:, None] == co[None, :], 0., 1.); np.fill_diagonal(K, 2.)
idx = np.ix_(*[range(12)] * 5)                                                              # h_a = 0 fixed; h_b, h_c, a, b, c
hb, hc, ta, tb, tc = idx; HA = np.zeros((1,) * 5, dtype=int)
W0 = K[HA, ta] * K[hb, tb] * K[hc, tc]
eq = lambda x, y: np.broadcast_to(x == y, (12,) * 5)
def pat(x, y, z): e = eq(x, y).astype(int) + eq(x, z) + eq(y, z); return np.where(e == 3, 2, e)     # 0 none, 1 two equal, 2 all equal
PS = pat(HA, hb, hc); PP = [pat(ta, hb, hc), pat(tb, HA, hc), pat(tc, HA, hb)]
cl = lambda x: x // 4
rel = lambda x, y: np.broadcast_to(np.where(x == y, 0, np.where(cl(x) == cl(y), 2, 1)), (12,) * 5)
RL = [rel(ta, tb), rel(ta, tc), rel(tb, tc)]
def tables(fs, fp):
    S = np.array([1., fs[0], fs[1]]); P = np.array([1., fp[0], fp[1]]); W = W0 * S[PS] * P[PP[0]] * P[PP[1]] * P[PP[2]]; Z = W.sum()
    s0 = [W[r == 0].sum() / Z for r in RL]; s2 = [W[r == 2].sum() / Z for r in RL]; q = W[(RL[0] == 2) & (RL[1] == 2) & (RL[2] == 2)].sum() / Z
    return [a - b / 3 for a, b in zip(s0, s2)], [(3 * (a + b) - 1) / 2 for a, b in zip(s0, s2)], q
ps = max(np.roots([288, -2255, 7625, -2250]), key=lambda z: -abs(z.imag)).real; ss = (2250 - 100 * ps) / (ps * (3 * ps + 5) * (ps + 5)) - 1
QS = 91932 / 554415625 * ps ** 2 - 141839 / 106447800 * ps + 14457173 / 354826000
L, M, q = tables((1, 1 + ss), (1, 1 + ps)); check('limit law: tables 1/25, 1/100 and reading q_s', max(abs(x - .04) for x in L) < 1e-12 and max(abs(x - .01) for x in M) < 1e-12 and abs(q - QS) < 1e-13, 'p=%.12f s=%.8f q=%.16f' % (ps, ss, q))
rows = []
for nS, nP, bS, gS, bP, gP in ((250, 750, .0205, .0405, .0070, .0076), (500, 1500, .0103981269815253, .02224378, .0035063432469664, .00420883), (1000, 3000, .0052309209317068, .01207229, .0017553125610937, .00233606), (2000, 6000, .0026249681494727, .00652117, .0008783524821047, .00125078)):
    f = lambda u: (lambda t: np.array([t[0][0] * 25 - 1, t[1][0] * 100 - 1, t[2]]))(tables(factors(nS, u[0], gS), factors(nP, u[1], gP)))
    u = np.array([bS, bP]); h = np.array([bS, bP]) * 1e-6
    for it in range(40):
        y = f(u)
        if abs(y[:2]).max() < 1e-11: break
        J = np.column_stack([(f(u + h * np.eye(2)[k]) - y)[:2] / h[k] for k in range(2)]); d = np.linalg.solve(J, y[:2]); d *= min(1, .003 / max(abs(d / u))); u = u - d
    L, M, q = tables(factors(nS, u[0], gS), factors(nP, u[1], gP)); rows.append((nS, q, max(abs(x - .04) for x in L), max(abs(x - .01) for x in M)))
    print('       n_S=%d n_P=%d (%d vertices): b_S=%.16g b_P=%.16g  tables off by %.0e, %.0e   q=%.10f   q_s-q=%.3e   q-129/3200=%+.2e   %.0f s' % (nS, nP, 6 + nS + 3 * nP, u[0], u[1], rows[-1][2], rows[-1][3], q, QS - q, q - 129 / 3200, time.time() - T0), flush=True)
check('the three tables are met without leaf arms', all(r[2] < 1e-11 and r[3] < 1e-11 for r in rows))
check('all readings are below q_s and increase towards it', all(r[1] < QS for r in rows) and all(a[1] < b[1] for a, b in zip(rows, rows[1:])) and QS - rows[-1][1] < 2e-5)
g = [QS - r[1] for r in rows]; print('       gaps', ' '.join('%.2e' % x for x in g), ' ratios', ' '.join('%.2f' % (a / b) for a, b in zip(g, g[1:])))
print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
