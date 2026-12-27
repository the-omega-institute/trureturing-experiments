"""Independent check of the residue tables of congruence.rs for p = 7 and p = 11, and of the lemma that uses them.
Nothing is shared with the Rust program: the ranks are computed here by a vectorised elimination modulo p on the full 50 x 36 matrices (35 formal address columns and 192 x the Haar vector).
 1. p = 7: all unordered triples of classes, all 16 choices of K-representatives;  p = 11: first label in a representative of each orbit of the octahedral group.
    Expected numbers of ordered triples of distinct classes (times 16) with independent columns: 29568 and 38477928.
 2. rational triples with denominators prime to p whose residues are independent have no law over Q (exact rational ranks), and a triple with a law is never independent.
 3. control: with the Haar column replaced by the column of an old address nothing is independent.     Reads no file, writes no file.     About seven minutes."""
import itertools, random, sys, time
from fractions import Fraction as Fr
from math import isqrt
import numpy as np
from quat import *

OK = True
def report(name, cond, extra=''):
    global OK
    OK = OK and bool(cond); print(('ok   ' if cond else 'FAIL ') + name, extra, flush=True)
HAAR = [int(192*moment(m)) for m in MON]; TCL = sorted({key(t) for t in T}); K4 = np.array(E, dtype=np.int64)
def qmul(p, a, b):
    """products of arrays (..., 4)"""
    w, x, y, z = [a[..., i] for i in range(4)]; e, f, g, h = [b[..., i] for i in range(4)]
    return np.stack([w*e-x*f-y*g-z*h, w*f+x*e+y*h-z*g, w*g-x*h+y*e+z*f, w*h+x*g-y*f+z*e], -1) % p
def qconj(p, a): return a*np.array([1, -1, -1, -1]) % p
def monos(p, q):
    """the 50 sextic monomials modulo p, array (..., 50)"""
    pw = [np.ones(q.shape, dtype=np.int64)]
    for _ in range(6): pw.append(pw[-1]*q % p)
    return np.stack([pw[m[0]][..., 0]*pw[m[1]][..., 1] % p*(pw[m[2]][..., 2]*pw[m[3]][..., 3] % p) % p for m in MON], -1)
def ranks(p, A):
    """ranks of a batch of matrices (n, rows, 50) modulo p"""
    A = A.astype(np.int32) % p; n, r, c = A.shape; rk = np.zeros(n, dtype=np.int64); inv = np.array([0]+[pow(a, -1, p) for a in range(1, p)], dtype=np.int32); idx = np.arange(n); used = np.zeros((n, r), dtype=bool)
    for col in range(c):
        v = (A[:, :, col] != 0) & ~used; has = v.any(1)
        if not has.any(): continue
        piv = v.argmax(1); s = idx[has]; P = A[s, piv[has]]; P = P*inv[P[:, col]][:, None] % p; f = A[s, :, col].copy(); f[np.arange(len(s)), piv[has]] = 0; f[used[s]] = 0
        A[s, :, col:] = (A[s, :, col:]-f[:, :, None]*P[:, None, col:]) % p; used[s, piv[has]] = True; rk[s] += 1
    return rk
def classes(p):
    """right K-classes of the rays of F_p^4 whose norm is a non-zero square"""
    sq = {x*x % p for x in range(1, p)}; inv = [0]+[pow(a, -1, p) for a in range(1, p)]
    def ray(q): f = inv[next(x for x in q if x)]; return tuple(x*f % p for x in q)
    rays = [q for q in itertools.product(range(p), repeat=4) if any(q) and next(x for x in q if x) == 1 and sum(x*x for x in q) % p in sq]
    cl = lambda q: min(ray(tuple(int(x) % p for x in mul(q, k))) for k in E); C = sorted({cl(q) for q in rays}); assert len(rays) == 4*len(C)
    orb = {}; reps = []
    for q in C:
        if q in orb: continue
        n = 0
        for o in O:
            z = cl(mul(mul(o, q), conj(o)))
            if z not in orb: orb[z] = len(reps); n += 1
        reps.append((q, n))
    return C, orb, reps
def count(p, haar=None, batch=6000):
    """number of ordered triples of distinct classes x 16 with independent columns"""
    C, orb, reps = classes(p); Y = np.array(C, dtype=np.int64); ix = {q: i for i, q in enumerate(C)}; U = qconj(p, np.array(OLD, dtype=np.int64)); LV = monos(p, qmul(p, Y[:, None, :], U[None, :, :])); TV = monos(p, np.array(TCL, dtype=np.int64) % p)
    HV = np.array(HAAR if haar is None else haar, dtype=np.int64) % p; good = 0; tot = 0; ks = list(itertools.product(range(4), repeat=2))
    for oi, (q, size) in enumerate(reps):
        i = ix[q]; L = [j for j in range(len(C)) if orb[C[j]] >= oi and j != i]; prs = [(a, b) for x, a in enumerate(L) for b in L[x+1:]]
        for s in range(0, len(prs), batch//16):
            J = np.array(prs[s:s+batch//16]); n = len(J); a = np.repeat(J[:, 0], 16); b = np.repeat(J[:, 1], 16); k2 = np.tile([k[0] for k in ks], n); k3 = np.tile([k[1] for k in ks], n)
            y1 = np.broadcast_to(Y[i], (16*n, 4)); y2 = qmul(p, Y[a], K4[k2]); y3 = qmul(p, Y[b], K4[k3]); X = [qmul(p, y1, qconj(p, y2)), qmul(p, y1, qconj(p, y3)), qmul(p, y2, qconj(p, y3))]
            M = np.concatenate([np.broadcast_to(TV, (16*n, 8, 50)), np.broadcast_to(LV[i], (16*n, 8, 50)), LV[a], LV[b], np.stack([monos(p, x) for x in X], 1), np.broadcast_to(HV, (16*n, 1, 50))], 1); r = ranks(p, M) == 36
            w = np.array([1+(orb[C[x]] == oi)+(orb[C[y]] == oi) for x, y in zip(a, b)]); 
            for m in (1, 2, 3): good += Fr(size*6*int((r & (w == m)).sum()), m); tot += Fr(size*6*int((w == m).sum()), m)
    return good, tot, len(C), len(reps)
def law(ls):
    s = {key(mul(y, conj(u))) for y in ls for u in OLD} | {key(mul(a, conj(b))) for a, b in itertools.combinations(ls, 2)} | set(TCL); A = [ev(q) for q in sorted(s)]; return rank(A) == rank(A+[HAAR])
def independent(p, ls):
    A = [ev(tuple(x % p for x in q)) for q in TCL]+[ev(tuple(int(x) % p for x in mul(y, conj(u)))) for y in ls for u in OLD]+[ev(tuple(int(x) % p for x in mul(a, conj(b)))) for a, b in itertools.combinations(ls, 2)]+[HAAR]
    return int(ranks(p, np.array([[[x % p for x in r] for r in A]], dtype=np.int64))[0]) == 36
def unit_rays(N):
    out = []
    for n in range(3, N+1, 2):
        for a in range(0, n+1):
            for b in range(-n, n+1):
                for c in range(-n, n+1):
                    r = n*n-a*a-b*b-c*c
                    if r >= 0 and isqrt(r)**2 == r and prim((a, b, c, isqrt(r))) == (a, b, c, isqrt(r)): out.append((a, b, c, isqrt(r)))
    return out
if __name__ == '__main__':
    t0 = time.time()
    g, t, nc, no = count(7); report('p = 7: 42 classes, 5 orbits, 1102080 ordered triples x 16, independent 29568', (nc, no, t, g) == (42, 5, 1102080, 29568), f'got {g} of {t}  [{time.time()-t0:.0f} s]')
    g, t, nc, no = count(7, haar=ev(H)); report('control: Haar column replaced by an old address column: nothing independent', g == 0)
    R = [q for q in unit_rays(25)]; rng = random.Random(5); good = True; num = {p: [0, 0] for p in (7, 11, 13, 17)}
    for _ in range(1500):
        ls = rng.sample(R, 3)
        for p in num:
            if all(norm(q) % p for q in ls):
                num[p][1] += 1
                if independent(p, ls):
                    num[p][0] += 1
                    if num[p][0] <= 40: good &= not law(ls)
    report('random rational triples (odd denominators <= 25): independent modulo p implies no law over Q', good and all(v[0] > 0 for v in num.values()), num)
    I = [(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)]; II = [(4, 3, 0, 0), (12, 0, 5, 0), (15, 0, 0, 8)]
    report('the two known kinds of triples with a signed law are never independent', law(I) and law(II) and not any(independent(p, l) for l in (I, II) for p in (7, 11, 19, 23, 29, 31, 101) if all(norm(q) % p for q in l)))
    g, t, nc, no = count(11); report('p = 11: 165 classes, 12 orbits, 70572480 ordered triples x 16, independent 38477928', (nc, no, t, g) == (165, 12, 70572480, 38477928), f'got {g} of {t}  [{time.time()-t0:.0f} s]')
    print('RESULT: as stated' if OK else 'RESULT: FAILED'); sys.exit(0 if OK else 1)
