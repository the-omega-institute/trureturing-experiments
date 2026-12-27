"""Looking for counterexamples: the twelve quartic equations (necessary for a law, for h = sigma g) over F_p, ALL rays with |g|^2 != 0.
A point of the solvable locus defined over a number field K shows up over F_p for every prime p with a place of degree one in K, so extra algebraic points would appear for many p.
usage: python3 r2_fp_census.py p1 p2 ..."""
import sys, time
import numpy as np
from quart190 import *
def rays(p):
    r = np.arange(p, dtype=np.int64); L = [np.array([[0, 0, 0, 1]]), np.stack([0*r, 0*r, 0*r + 1, r], 1)]
    x, y = np.meshgrid(r, r, indexing='ij'); L.append(np.stack([0*x, 0*x + 1, x, y], -1).reshape(-1, 4))
    yield np.concatenate(L)
    for z in range(p): yield np.stack([0*x + 1, 0*x + z, x, y], -1).reshape(-1, 4)
def solvable_mask(g, p):
    g = g % p; n = (g*g).sum(1) % p; keep = n != 0; g = g[keep]; n = n[keep]; a, b, c, d = g.T
    M = [[(a*a + b*b - c*c - d*d) % p, 2*(b*c - a*d) % p, 2*(b*d + a*c) % p], [2*(b*c + a*d) % p, (a*a - b*b + c*c - d*d) % p, 2*(c*d - a*b) % p], [2*(b*d - a*c) % p, 2*(c*d + a*b) % p, (a*a - b*b - c*c + d*d) % p]]
    T = table(M, n); m = len(n); A = np.zeros((m, 12, 9), dtype=np.int64)
    for i, k in enumerate(QORDER):
        for cn, v in T[k].items(): A[:, i, QCOL.index(cn)] = v % p
        A[:, i, 8] = QRHS[k]*n % p*n % p
    inv = np.array([pow(int(x), -1, p) if x else 0 for x in range(p)], dtype=np.int64); rk = np.zeros(m, dtype=np.int64); idx = np.arange(m); bad = np.zeros(m, dtype=bool); rows = np.arange(12)
    for j in range(9):
        nz = (A[:, :, j] != 0) & (rows[None, :] >= rk[:, None]); has = nz.any(1)
        if j == 8: bad = has; break
        h = idx[has]
        if not len(h): continue
        pv = nz[has].argmax(1); k = rk[has]; tmp = A[h, pv].copy(); A[h, pv] = A[h, k]; tmp = tmp*inv[tmp[:, j]][:, None] % p; A[h, k] = tmp
        f = A[h][:, :, j].copy(); f[np.arange(len(h)), k] = 0; A[h] = (A[h] - f[:, :, None]*tmp[:, None, :]) % p; rk[has] += 1
    return g, ~bad, rk
if __name__ == '__main__':
    ps = [int(x) for x in sys.argv[1:]] or [7, 11, 13, 17, 19, 23]; allok = True
    for p in ps:
        t0 = time.time(); sol = []; tot = 0; low = {}
        for g in rays(p):
            q, s, rk = solvable_mask(g, p); tot += len(q); sol += [tuple(int(v) for v in x) for x in q[s]]
            for r0, c0 in zip(*np.unique(rk, return_counts=True)): low[int(r0)] = low.get(int(r0), 0) + int(c0)
        def npr(v): s0 = next(x for x in v if x % p); i0 = pow(s0 % p, -1, p); return tuple(x*i0 % p for x in v)
        want = {npr(mul(E, x)) for x in U}; got = {npr(v) for v in sol}; ok = got == want; allok &= ok
        print('F_%d: %d rays with N != 0, solvable %d, equal to e U: %s; extra %s; ranks of A %s   [%.1fs]' % (p, tot, len(got), ok, sorted(got - want)[:6], low, time.time() - t0)); sys.stdout.flush()
    print('RESULT: as stated' if allok else 'RESULT: FAILED')
