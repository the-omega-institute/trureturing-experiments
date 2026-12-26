"""Direct rank count for haar-six-moment-involution-strata.md, from the definition.

The 27 x 13 matrix D(g, h) is built here from the action of rotations on quadratic and cubic harmonic polynomials,
not from closed formulas for its entries.  Two tests:

1. For each prime p in the list, every ray g over F_p with |g|^2 != 0 is visited, for h = i g ibar (kind I) and
   h = i g ibar j (kind II).  The set where rank D(g, h) < 13 is compared with the set predicted by the note:
       (1) a +- b +- c +- d = 0,  (2) at least two zero coordinates,  (3) one zero coordinate, other squares equal.
   Over F_p one more case can occur which has no real points: Delta = 0 although s_00, s_11, s_22 are not all equal.
   Rays of that case are counted separately.  At every ray two more statements of the note are tested: rank D is the
   sum of the ranks of the plus part (17 x 7) and the minus part (10 x 6); off the planes (1) the plus part has
   rank < 7 exactly on (2) and (3), and there its first six columns already have rank < 6.
2. At integer points outside the three sets the exact rank over Q must be 13; at points of the sets it must be < 13.

Test 1 is a consistency check, not a proof.  The proof is in the note; its identities are checked by
haar-six-moment-strata-identities.py.

    python haar-six-moment-strata-direct.py [--primes 19,31,37,43] [--alter omit-lines|omit-points|swap-sign]

--alter damages the prediction or the matrix on purpose; the run must then fail.
Needs numpy and python-flint; about one minute with the default primes."""
import random
import sys
from itertools import product

import numpy as np
from flint import fmpz_mat

ARGS = sys.argv[1:]
ALTER = ARGS[ARGS.index('--alter') + 1] if '--alter' in ARGS else ''
PRIMES = [int(v) for v in (ARGS[ARGS.index('--primes') + 1] if '--primes' in ARGS else '19,31,37,43').split(',')]
if ALTER not in ('', 'omit-lines', 'omit-points', 'swap-sign'):
    raise SystemExit('unknown --alter name')
OFF = [(p, l) for p in range(3) for l in range(3) if p != l]
ROWS = [(i, j) for _ in range(3) for i in range(3) for j in range(i, 3)] + [(i, j) for i in range(3) for j in range(3)]
PLUS = [n for n, (i, j) in enumerate(ROWS) if (i == 0) == (j == 0)]
MINUS = [n for n, (i, j) in enumerate(ROWS) if (i == 0) != (j == 0)]


def qmul(p, r, red):
    return tuple(red(v) for v in (
        p[0]*r[0] - p[1]*r[1] - p[2]*r[2] - p[3]*r[3], p[0]*r[1] + p[1]*r[0] + p[2]*r[3] - p[3]*r[2],
        p[0]*r[2] - p[1]*r[3] + p[2]*r[0] + p[3]*r[1], p[0]*r[3] + p[1]*r[2] - p[2]*r[1] + p[3]*r[0]))


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def sigma(kind, g, red):
    """i g ibar  or  i g ibar j"""
    h = qmul(qmul((0, 1, 0, 0), g, red), (0, -1, 0, 0), red)
    return h if kind == 'I' else qmul(h, (0, 0, 1, 0), red)


def mon(*idx):
    m = [0, 0, 0]
    for i in idx:
        m[i] += 1
    return tuple(m)


def pmul(f, h, red):
    out = {}
    for m1, c1 in f.items():
        for m2, c2 in h.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = red(out.get(m, 0) + c1*c2)
    return out


def lincomb(red, *terms):
    out = {}
    for c, f in terms:
        for m, v in f.items():
            out[m] = red(out.get(m, 0) + c*v)
    return out


def blocks(q, red):
    """The blocks of F -> F(R^T x), R the rotation of q, between the four copies x_i; x_j x_k; f_i = x_i(x_j^2 - x_k^2);
    h_i = 2x_i^3 - 3x_i(x_j^2 + x_k^2).  All blocks are multiplied by 2|q|^6; the block of the first copy is
    subtracted from the other three diagonal blocks.  The two off-diagonal blocks carry the ratio 15 of |h_i|^2 and |f_i|^2."""
    basis = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    cols = [qmul(qmul(q, e, red), conj(q), red)[1:] for e in basis]
    N = red(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3])
    N2 = red(N*N)
    lin = [{mon(i): cols[p][i] for i in range(3)} for p in range(3)]
    out = {n: [[None]*3 for _ in range(3)] for n in ('2', '3', '4', 'B', 'C')}
    for p in range(3):
        a, b, c = lin[p], lin[(p + 1) % 3], lin[(p + 2) % 3]
        quad = pmul(b, c, red)
        bb, cc, aa = pmul(b, b, red), pmul(c, c, red), pmul(a, a, red)
        f = pmul(a, lincomb(red, (1, bb), (-1, cc)), red)
        h = pmul(a, lincomb(red, (2, aa), (-3, bb), (-3, cc)), red)
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            one = red(2*N2*cols[p][i])
            out['2'][i][p] = red(2*N*quad[mon(j, k)] - one)
            out['3'][i][p] = red(f[mon(i, j, j)] - f[mon(i, k, k)] - one)
            out['4'][i][p] = red(h[mon(i, i, i)] - one)
            out['B'][i][p] = red(h[mon(i, j, j)] - h[mon(i, k, k)])
            out['C'][i][p] = red((15 if ALTER != 'swap-sign' else -15)*f[mon(i, i, i)])
    return out


def rows_of(L, zs, red):
    """27 values of Z -> sym(Lambda_m Z) (m = 2, 3, 4) and B Z + (C Z)^T for Z = sum of the unit matrices in zs"""
    out = []
    for m in '234':
        for i in range(3):
            for j in range(i, 3):
                out.append(red(sum((L[m][i][p] if l == j else 0) + (L[m][j][p] if l == i else 0) for p, l in zs)))
    for i in range(3):
        for j in range(3):
            out.append(red(sum((L['B'][i][p] if l == j else 0) + (L['C'][j][p] if l == i else 0) for p, l in zs)))
    return out


def matrix(g, h, red):
    """columns of D(g, h)"""
    Lg, Lh = blocks(g, red), blocks(h, red)
    Lq = blocks(qmul(g, conj(h), red), red)
    return ([rows_of(Lg, [z], red) for z in OFF] + [rows_of(Lh, [z], red) for z in OFF]
            + [rows_of(Lq, [(0, 0), (1, 1), (2, 2)], red)])


def rays(p):
    full = np.arange(p, dtype=np.int64)
    parts = []
    for lead in range(4):
        grids = np.meshgrid(*([full]*(3 - lead)), indexing='ij') if lead < 3 else []
        size = p**(3 - lead)
        cols = [np.zeros(size, np.int64)]*lead + [np.ones(size, np.int64)] + [x.ravel() for x in grids]
        parts.append(np.stack(cols))
    return np.concatenate(parts, axis=1)


def ranks_mod(A, p):
    """ranks of a stack of matrices, A of shape (points, rows, columns)"""
    A = A.copy()
    count, nr, nc = A.shape
    rank = np.zeros(count, np.int64)
    inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)], np.int64)
    idx = np.arange(count)
    rowno = np.arange(nr)
    for c in range(nc):
        usable = (A[:, :, c] != 0) & (rowno[None, :] >= rank[:, None])
        has = usable.any(axis=1)
        piv = usable.argmax(axis=1)
        I = idx[has]
        r, s = rank[has], piv[has]
        tmp = A[I, r].copy()
        A[I, r] = A[I, s]
        A[I, s] = tmp
        A[I, r] = A[I, r]*inv[A[I, r, c]][:, None] % p
        factor = A[I, :, c].copy()
        factor[np.arange(len(I)), r] = 0
        A[I] = (A[I] - factor[:, :, None]*A[I, r][:, None, :]) % p
        rank[has] += 1
    return rank


def predicted(g, red):
    a, b, c, d = g
    plane = np.zeros(np.shape(a), bool)
    for s in product((1, -1), repeat=3):
        plane |= red(a + s[0]*b + s[1]*c + s[2]*d) == 0
    zeros = sum((red(v) == 0).astype(int) for v in g)
    sq = [red(v*v) for v in g]
    equal = np.zeros(np.shape(a), bool)
    for m in range(4):
        rest = [sq[k] for k in range(4) if k != m]
        equal |= (sq[m] == 0) & (rest[0] == rest[1]) & (rest[1] == rest[2]) & (rest[0] != 0)
    lines = zeros >= 2 if ALTER != 'omit-lines' else np.zeros(np.shape(a), bool)
    points = equal if ALTER != 'omit-points' else np.zeros(np.shape(a), bool)
    return plane, lines, points


GOOD = True
for p in PRIMES:
    def red(v, p=p):
        return v % p
    g = rays(p)
    norm = (g*g).sum(axis=0) % p
    g = tuple(g[:, norm != 0])
    plane, lines, points = predicted(g, red)
    a2, b2, c2, d2 = [v*v % p for v in g]
    m0, m1, m2 = (a2 + b2 - c2 - d2) % p, (a2 - b2 + c2 - d2) % p, (a2 - b2 - c2 + d2) % p
    s0, s1, s2 = m0*m0 % p, m1*m1 % p, m2*m2 % p
    unreal = (((s2 - s0)*(s1 - s0) + (s1 - s2)**2) % p == 0) & ~((s0 == s1) & (s1 == s2))
    for kind in ('I', 'II'):
        cols = matrix(g, sigma(kind, g, red), red)
        A = np.stack([np.stack([np.broadcast_to(v, g[0].shape) for v in c]) for c in cols]).transpose(2, 1, 0)

        def ranks(rows, columns):
            part = A[:, rows][:, :, columns]
            return np.concatenate([ranks_mod(part[k:k + 20000], p) for k in range(0, len(part), 20000)])

        whole = ranks(list(range(27)), list(range(13)))
        low = whole < 13
        want = plane | lines | points
        missing = int((want & ~low).sum())
        extra = low & ~want
        other = int((extra & ~unreal).sum())
        ok = missing == 0 and other == 0
        GOOD &= ok
        print(f'{"ok  " if ok else "FAIL"} p = {p}, kind {kind}: {len(low)} rays; rank < 13 on {int(low.sum())}: planes {int(plane.sum())}, '
              f'coordinate lines off the planes {int((lines & ~plane).sum())}, points (3) {int((points & ~plane & ~lines).sum())}, '
              f'unreal case {int((extra & unreal).sum())}, other {other}; predicted but not found {missing}', flush=True)
        plus, first6, minus = ranks(PLUS, [0, 1, 2, 3, 4, 5, 12]), ranks(PLUS, list(range(6))), ranks(MINUS, list(range(6)))
        off = ~plane
        ok = bool((whole == plus + minus).all() and ((plus < 7) == (lines | points))[off].all()
                  and ((first6 < 6) == (lines | points))[off].all() and (minus < 6)[plane].all())
        GOOD &= ok
        print(f'{"ok  " if ok else "FAIL"} p = {p}, kind {kind}: rank D = plus + minus at {int((whole == plus + minus).sum())} rays; off the planes '
              f'{int((lines | points)[off].sum())} rays lie in (2) or (3), the plus part is deficient on {int((plus < 7)[off].sum())} rays, '
              f'its first six columns on {int((first6 < 6)[off].sum())}', flush=True)


def exact_rank(g, kind):
    def red(v):
        return v
    cols = matrix(g, sigma(kind, g, red), red)
    return fmpz_mat([[int(v) for v in c] for c in cols]).rank()


rnd = random.Random(20261224)
general, special = [], []
while len(general) < 200:
    g = tuple(rnd.randint(-30, 30) for _ in range(4))
    if any(g[0] + s[0]*g[1] + s[1]*g[2] + s[2]*g[3] == 0 for s in product((1, -1), repeat=3)) or sum(v == 0 for v in g) >= 2:
        continue
    if 0 in g and len({abs(v) for v in g}) == 2:
        continue
    general.append(g)
general += [(0, 1, 2, 5), (3, 0, 1, 5), (1, 1, 1, 5), (1, 1, 5, 0), (2, 1, 1, 1), (1, 1000, 1, 1), (999, 1000, 1001, 1)]
for s in product((1, -1), repeat=3):
    b, c, d = 2, 3, 7
    special.append((-(s[0]*b + s[1]*c + s[2]*d), b, c, d))
special += [(1, 5, 0, 0), (1, 0, 5, 0), (1, 0, 0, 5), (0, 1, 5, 0), (0, 1, 0, 5), (0, 0, 1, 5), (1, 0, 0, 0),
            (0, 1, 1, 1), (1, 0, -1, 1), (1, 1, 0, -1), (-1, 1, 1, 0)]
for kind in ('I', 'II'):
    r1 = {exact_rank(g, kind) for g in general}
    r2 = sorted({exact_rank(g, kind) for g in special})
    ok = r1 == {13} and max(r2) < 13
    GOOD &= ok
    print(f'{"ok  " if ok else "FAIL"} kind {kind}: exact ranks {sorted(r1)} at {len(general)} integer points outside the sets, {r2} at {len(special)} points of the sets')
print('RESULT: as stated' if GOOD else 'RESULT: FAILED')
sys.exit(0 if GOOD else 1)
