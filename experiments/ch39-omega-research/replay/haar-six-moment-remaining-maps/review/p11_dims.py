"""Second reading, side check (irrelevant for the proof): the dimensions quoted in section 11 of the note, recomputed over another prime.
For a representative map and an even degree D: the space of Gamma-invariant families F_g(q) = sum c g^alpha q^beta, |alpha| = D, |beta| = 6,
that vanish at all 46 address classes.  Unknowns: signed orbit sums.  Equations over F_p: each row is a random linear combination of the
values at all 46 address classes for one random g.  The rows form one irreducible family whose span contains every single equation, so
n + 60 random rows reach the full rank (a first version drew single addresses, too few of each class, and gave ranks that were too small).
Also: is the mean C N^k (S1 + 3 S2), C != 0, attained inside this space?
usage: python3 p11_dims.py NAME D [dim|mean]      (dim: only the dimension; mean: only the question about the mean; default both)"""
import sys, time
import numpy as np
from q195 import *

P = 2147483587
name, D = sys.argv[1], int(sys.argv[2])
part = sys.argv[3] if len(sys.argv) > 3 else 'both'
MAPS = {'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'C3': ((1, 1, 1, 1), ONE)}
o, v = MAPS[name]
gam = map_lin(o, v)
Gam = gamma_group(gam)
t0 = time.time()
A = [a for a in product(range(D + 1), repeat=4) if sum(a) == D]
Ai = {a: i for i, a in enumerate(A)}
Bi = {b: i for i, b in enumerate(MONO6)}
idx = np.full(len(A)*84, -1, dtype=np.int64)
sg = np.zeros(len(A)*84, dtype=np.int64)
pullA = [[mono_pull(X, a) for a in A] for X, _ in Gam]
pullB = [[mono_pull(Y, b) for b in MONO6] for _, Y in Gam]
n = 0
seen = np.zeros(len(A)*84, dtype=bool)
for i in range(len(A)):
    for j in range(84):
        k = i*84 + j
        if seen[k]:
            continue
        orb = {}
        good = True
        for t in range(len(Gam)):
            s1, a2 = pullA[t][i]
            s2, b2 = pullB[t][j]
            kk = Ai[a2]*84 + Bi[b2]
            s = s1*s2
            if orb.setdefault(kk, s) != s:
                good = False
        for kk, s in orb.items():
            seen[kk] = True
            if good:
                idx[kk] = n
                sg[kk] = s
        n += good
use = idx >= 0
iu, su = idx[use], sg[use]
print(f'{name}, degree {D}: {n} orbit sums (|Gamma| = {len(Gam)})', flush=True)
rng = np.random.default_rng(195 + D)
EA, EB = np.array(A), np.array(MONO6)
HB = np.array([haar192(b) for b in MONO6], dtype=np.int64)


def powtab(x, d):
    r = [1]
    for _ in range(d):
        r.append(r[-1]*int(x) % P)
    return r


def mon(x, E, d):
    T = np.array([powtab(t, d) for t in x], dtype=np.int64)
    r = T[0][E[:, 0]]*T[1][E[:, 1]] % P
    s = T[2][E[:, 2]]*T[3][E[:, 3]] % P
    return r*s % P


def row(ga, qb):
    w = (ga[:, None]*qb[None, :] % P).reshape(-1)[use]
    r = np.bincount(iu, weights=(w*su).astype(np.float64), minlength=n)      # at most |Gamma| terms below 2^31 each: exact in float64
    return np.mod(r, P).astype(np.int64)


Tl = sorted(Tset)
def addresses(g):
    h = lin_apply(gam, g)
    L = [t for t in Tl]
    for x in (g, h):
        for c in U:
            q = mul(x, conj(c))
            L += [q, conj(q)]
    q = mul(g, conj(h))
    return L + [q, conj(q)]


def rank_flint(M):
    from flint import nmod_mat
    m, nn = M.shape
    return nmod_mat(m, nn, M.reshape(-1).tolist(), P).rank()


def rank(M, piv_out=None):
    M = M.copy()
    r = 0
    m, nn = M.shape
    for j in range(nn):
        piv = np.nonzero(M[r:, j])[0]
        if len(piv) == 0:
            continue
        q = r + piv[0]
        if q != r:
            M[[r, q]] = M[[q, r]]
        M[r, j:] = M[r, j:]*pow(int(M[r, j]), -1, P) % P
        f = M[r + 1:, j]
        nz = np.nonzero(f)[0]
        if len(nz):
            M[r + 1 + nz, j:] = (M[r + 1 + nz, j:] - f[nz][:, None]*M[r, j:][None, :]) % P
        if piv_out is not None:
            piv_out.append(j)
        r += 1
        if r == m:
            break
    return r


rows = []
need = n + 60
while len(rows) < need:
    g = tuple(int(x) for x in rng.integers(1, P, size=4))
    ga = mon(g, EA, D)
    qb = np.zeros(84, dtype=np.int64)
    for q in addresses(g):
        qb = (qb + int(rng.integers(1, P))*mon(tuple(x % P for x in q), EB, 6)) % P
    rows.append(row(ga, qb))
M = np.array(rows[:need])
r = 0
if part != 'mean':
    r = rank_flint(M) if n > 3000 else rank(M)
    print(f'   rank {r}, dimension of the space of vanishing families {n - r}   [{int(time.time() - t0)}s]', flush=True)
if n - r and part != 'dim':
    # mean equations with an extra unknown lambda: mean F_g = lambda N^k (S1 + 3 S2)
    k = (D - 8)//2
    extra = []
    for _ in range(300):
        g = tuple(int(x) for x in rng.integers(1, P, size=4))
        s = 0
        for a in range(4):
            for b in range(a + 1, 4):
                c, d = [x for x in range(4) if x not in (a, b)]
                s += (g[a]*g[b]*(g[a]**2 - g[b]**2))**2 + 3*(g[a]*g[b]*(g[c]**2 - g[d]**2))**2
        extra.append((row(mon(g, EA, D), HB % P), norm(g)**k*s % P))
    base = np.hstack([M, np.zeros((M.shape[0], 1), dtype=np.int64)])
    ex = np.array([np.append(x, (-t) % P) for x, t in extra])
    full = np.vstack([base, ex])
    # columns are eliminated from left to right, the unknown lambda is the last column: one elimination answers both questions
    if n > 3000:
        rf, rn = rank_flint(full), rank_flint(full[:, :n])
    else:
        piv = []
        rf = rank(full, piv)
        rn = sum(1 for j in piv if j < n)
    d1, d0 = n + 1 - rf, n - rn
    print(f'   families with mean lambda N^{k} (S1 + 3 S2): dimension {d1}; with mean zero: {d0}; target attained: {d1 > d0}   [{int(time.time() - t0)}s]')
    att = d1 > d0
else:
    att = None
quoted = {('A1', 8): 0, ('A2', 8): 0, ('B', 8): 0, ('C3', 8): 0, ('A1', 10): 23, ('A2', 10): 19, ('B', 10): 32, ('C3', 10): 37}
good = True
if part != 'mean' and (name, D) in quoted:
    good &= n - r == quoted[name, D]
if att is not None and D == 10:
    good &= att == (name != 'C3')
print('   quoted by the author: dimension', quoted.get((name, D)), '; at degree 10 the target is attained for A1, A2, B and not for C3')
print('RESULT:', 'as stated' if good else 'FAILED')
sys.exit(0 if good else 1)
