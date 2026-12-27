#!/usr/bin/env python3
"""Floating-point search: inequality (M) of Theorem 2 for C outside both proven classes (three bits, middle range; section 11 item 2 of the note).
(M) for all Y at fixed symmetric A  <=>  e_1 <= 1, e_1 >= e_2 >= ... the eigenvalues of  Omega -> sqrt(C) o L_W(sqrt(C) o Omega),  W = 2A - C o A^2.
Plain maximisation of e_1 gets stuck on the large set where e_1 = 1 (every closed frame, every direct sum).  So I push the NEXT eigenvalue up while
keeping e_1..e_r near 1:  maximise e_{r+1} - kappa*sum_{i<=r}|e_i-1|,  r = 0,1,2,3, and record the largest e_1 met on the way.
Controls: matrices for which (M) is known to fail (3 and 7 other slots of the note) must give e_1 > 1."""
import numpy as np, sys, time
from scipy.optimize import minimize
def bits(c): return np.array([[(c[0] if (i ^ j) & 1 else 1)*(c[1] if (i ^ j) & 2 else 1)*(c[2] if (i ^ j) & 4 else 1) for j in range(8)] for i in range(8)], float)
def clump(m, c, g):
    C = np.full((m+1, m+1), float(c)); C[0, :] = C[:, 0] = g; np.fill_diagonal(C, 1); return C
def setup(C):
    n = len(C); B = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n)); E[i, j] = E[j, i] = 1/np.sqrt(2) if i != j else 1; B.append(E)
    B = np.stack(B); Y = np.sqrt(C)*B; T = np.einsum('aij,bjk->abik', Y, Y); T = (T+np.transpose(T, (1, 0, 2, 3)))/2; return B, Y, (T+np.transpose(T, (0, 1, 3, 2)))/2
def fun(x, C, B, Y, T, r, kap):
    n = len(C); A = np.tensordot(x, B, 1); W = 2*A-C*(A@A); L = np.tensordot(T, W, 2); w, V = np.linalg.eigh(L); w = w[::-1]; V = V[:, ::-1]
    co = np.zeros(len(x)); co[r] = 1
    for i in range(r): co[i] = -kap*np.sign(w[i]-1)
    G = np.zeros((n, n))
    for i in range(r+1):
        Yi = np.tensordot(V[:, i], Y, 1); Y2 = Yi@Yi; K = C*Y2; G += co[i]*(2*Y2-(A@K+K@A))
    f = w[r]-kap*np.abs(w[:r]-1).sum(); fun.best = max(fun.best, (w[0], tuple(x))); return -f, -np.array([np.sum(G*b) for b in B])
def run(name, C, tmax, seed):
    rng = np.random.default_rng(seed); n = len(C); B, Y, T = setup(C); fun.best = (-9, ()); t0 = time.time(); cnt = 0; top = {0: -9, 1: -9, 2: -9, 3: -9}
    while time.time()-t0 < tmax:
        r = rng.integers(0, 4); k = rng.integers(1, 4); lab = rng.integers(0, k+1, n); A = np.zeros((n, n))
        for b in range(1, k+1):
            I = np.where(lab == b)[0]
            if len(I) == 0: continue
            v = np.abs(rng.standard_normal((len(I), rng.integers(1, len(I)+1)))); S = v@v.T; A[np.ix_(I, I)] = S/np.linalg.eigvalsh(S)[-1]*rng.uniform(.7, 1.3)
        A += rng.standard_normal((n, n))*10**rng.uniform(-6, -.5); A = (A+A.T)/2
        x = np.array([np.sum(A*b) for b in B]); res = minimize(fun, x, args=(C, B, Y, T, r, rng.choice([.5, 1, 3])), jac=True, method='L-BFGS-B', options=dict(maxiter=300)); cnt += 1; top[int(r)] = max(top[int(r)], -res.fun)
    e = fun.best[0]; print(f"{name}: {cnt} starts, largest e_1 met {e:.12f} -> (M) {'FAILS' if e > 1+1e-9 else 'no violation found'}; best objective for r=0..3: {[round(top[i], 6) for i in range(4)]}", flush=True)
if __name__ == '__main__':
    part = int(sys.argv[1]); jobs = [("control 3 other slots (pair 41/50, 9539/10000)", clump(2, .82, .9539)), ("control 7 other slots (six 1/2, 7637/10000)", clump(6, .5, .7637)), ("control 11 other slots (ten 3/7, 16/23)", clump(10, 3/7, 16/23)),
        ("bits .2 .2 .2", bits((.2, .2, .2))), ("bits .3 .3 .3", bits((.3, .3, .3))), ("bits .4 .4 .4", bits((.4, .4, .4))), ("bits .5 .5 .5", bits((.5, .5, .5))), ("bits .3 .3 .9", bits((.3, .3, .9))), ("bits .1 .3 .6", bits((.1, .3, .6))), ("bits 1 .3 .3", bits((1, .3, .3))), ("bits .2 .5 .5", bits((.2, .5, .5))), ("bits .15 .4 .95", bits((.15, .4, .95)))]
    for i, (nm, C) in enumerate(jobs):
        if i % 3 == part: run(nm, C, 130, 7*i+1)
