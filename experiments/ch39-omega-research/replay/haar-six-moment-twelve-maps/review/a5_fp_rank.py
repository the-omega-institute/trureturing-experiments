"""Rank D(g, sigma g) at ALL rays of P^3(F_p) with N != 0, compared with the strata of theorem A.
D is built from the 27 numbers L_q(Z) (formulas of the archived note, typed in q190.five), nothing of the reviewed rows or certificates is used.
An algebraic (irrational) exceptional point would be visible for every p with a place of degree one in its field.
usage: python3 a5_fp_rank.py p1 p2 ..."""
import sys, time
import numpy as np
from q190 import UP1, UP2, OFF
from r2_fp_census import rays
def mats(g, p):
    a, b, c, d = g.T
    return [[(a*a + b*b - c*c - d*d) % p, 2*(b*c - a*d) % p, 2*(b*d + a*c) % p], [2*(b*c + a*d) % p, (a*a - b*b + c*c - d*d) % p, 2*(c*d - a*b) % p], [2*(b*d - a*c) % p, 2*(c*d + a*b) % p, (a*a - b*b - c*c + d*d) % p]]
def five_mod(R, n, p):
    n2 = n*n % p; s = [[x*x % p for x in r] for r in R]; L2, L3, L4, B, C = ([[None]*3 for _ in range(3)] for _ in range(5))
    for i in range(3):
        i1, i2 = UP1[i], UP2[i]
        for q in range(3):
            q1, q2 = UP1[q], UP2[q]; u = R[i][q]
            L2[i][q] = 8*n*(R[i1][q2]*R[i2][q1] % p) % p
            L3[i][q] = 2*(u*(s[i1][q1] - s[i2][q1] - s[i1][q2] + s[i2][q2]) + 2*R[i][q1]*((R[i1][q]*R[i1][q1] - R[i2][q]*R[i2][q1]) % p) - 2*R[i][q2]*((R[i1][q]*R[i1][q2] - R[i2][q]*R[i2][q2]) % p) - 2*n2*u) % p
            L4[i][q] = 10*(u*s[i][q] - n2*u) % p
            B[i][q] = 4*u*(s[i1][q] - s[i2][q]) % p; C[i][q] = 4*u*(s[i][q1] - s[i][q2]) % p
    return L2, L3, L4, B, C
def Lcols(F5, Zs, p, m):
    """27 x len(Zs) x m"""
    out = np.zeros((27, len(Zs), m), dtype=np.int64)
    for z, Z in enumerate(Zs):                                      # Z = list of (p,l,coef)
        def times(L):
            W = [[np.zeros(m, dtype=np.int64) for _ in range(3)] for _ in range(3)]
            for q, l, v in Z:
                for i in range(3): W[i][l] = W[i][l] + v*L[i][q]
            return W
        r = 0
        for L in F5[:3]:
            W = times(L)
            for i in range(3):
                for j in range(i, 3): out[r, z] = (W[i][j] + W[j][i]) % p; r += 1
        W, Y = times(F5[3]), times(F5[4])
        for i in range(3):
            for j in range(3): out[r, z] = (W[i][j] + Y[j][i]) % p; r += 1
    return out
def rank_mod(A, p):
    """A: m x r x c, destroys A"""
    m, nr, nc = A.shape; inv = np.array([pow(int(x), -1, p) if x else 0 for x in range(p)], dtype=np.int64); rk = np.zeros(m, dtype=np.int64); idx = np.arange(m); rows = np.arange(nr)
    for j in range(nc):
        nz = (A[:, :, j] != 0) & (rows[None, :] >= rk[:, None]); h = idx[nz.any(1)]
        if not len(h): continue
        pv = nz[h].argmax(1); k = rk[h]; tmp = A[h, pv].copy(); A[h, pv] = A[h, k]; tmp = tmp*inv[tmp[:, j]][:, None] % p; A[h, k] = tmp
        f = A[h][:, :, j].copy(); f[np.arange(len(h)), k] = 0; A[h] = (A[h] - f[:, :, None]*tmp[:, None, :]) % p; rk[h] += 1
    return rk
def qm(x, y, p):
    a, b, c, d = x; e, f, g, h = y; return ((a*e - b*f - c*g - d*h) % p, (a*f + b*e + c*h - d*g) % p, (a*g - b*h + c*e + d*f) % p, (a*h + b*g - c*f + d*e) % p)
UN = [[(q, l, 1)] for q, l in OFF]; IDZ = [[(0, 0, 1), (1, 1, 1), (2, 2, 1)]]
def run(p, second):
    t0 = time.time(); tot = 0; diff = []; low = 0; hist = {}
    for g in rays(p):
        g = g % p; n = (g*g).sum(1) % p; g = g[n != 0]; n = n[n != 0]; m = len(n); a, b, c, d = g.T
        h = np.stack([a, c, b, -d % p], 1)
        if second: h = np.stack([d, b, -c % p, a], 1)                # sigma(g) k = (d, b, -c, a)
        q = np.stack(qm((a, b, c, d), (h[:, 0], -h[:, 1] % p, -h[:, 2] % p, -h[:, 3] % p), p), 1); nq = (q*q).sum(1) % p
        A = np.concatenate([Lcols(five_mod(mats(g, p), n, p), UN, p, m), Lcols(five_mod(mats(h, p), (h*h).sum(1) % p, p), UN, p, m), Lcols(five_mod(mats(q, p), nq, p), IDZ, p, m)], 1).transpose(2, 0, 1).copy()
        rk = rank_mod(A, p); z = lambda *e: np.logical_and.reduce([x % p == 0 for x in e])
        pl = z(a - b) | z(a + b) | z(a - c) | z(a + c) | z(b - d) | z(b + d) | z(c - d) | z(c + d); l6 = z(b, c) | z(a, d) | z(b - c, d) | z(a, b + c) | z(c, d - a) | z(b, d + a)
        if second: ex = pl | l6 | z(d, b + c) | z(a, b - c) | (z(c, d + a, b*b - 4*a*a) | z(b, d - a, c*c - 4*a*a))
        else: ex = pl | l6 | z(c, d + a) | z(b, d - a) | (z(a, b - c, d*d - 4*b*b) | z(d, b + c, a*a - 4*b*b))
        bad = (rk < 13) != ex; tot += m; low += int((rk < 13).sum()); diff += [tuple(int(v) for v in x) for x in g[bad]]
        for r0, c0 in zip(*np.unique(rk, return_counts=True)): hist[int(r0)] = hist.get(int(r0), 0) + int(c0)
    sq = pow(2*pow(3, -1, p), (p - 1)//2, p) == 1
    print('F_%d%s (2/3 is %sa square): %d rays, rank < 13 at %d, differences from the statement %d %s, ranks %s   [%.1fs]' % (p, ' second type' if second else '', '' if sq else 'not ', tot, low, len(diff), diff[:4], hist, time.time() - t0)); sys.stdout.flush(); return not diff
if __name__ == '__main__':
    ok = True
    for x in sys.argv[1:]: ok &= run(int(x.rstrip('s')), x.endswith('s'))
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
