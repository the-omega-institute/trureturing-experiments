"""Zero-coupling shape moments of the periodic 4^4 Regge lattice and the local sampling threshold.

    python3 ch39-regge-zero-coupling-threshold.py
        run every check; one line per check; last line RESULT
    python3 ch39-regge-zero-coupling-threshold.py chain TAG SEED PROFILE SECONDS DIR
        run or resume one block-Gibbs chain (PROFILE: flat, equilateral, positive, negative)
    python3 ch39-regge-zero-coupling-threshold.py summary DIR [BURN]
        pooled moments of the chains found in DIR

Requires NumPy, SciPy, SymPy and python-flint.
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import comb, factorial, pi

import numpy as np
import sympy as sp
from flint import arb, ctx
from scipy import stats

N_EDGES, N_SIMP, K_RADIAL = 3840, 6144, 1920
PAIRS = list(combinations(range(5), 2))
VALENCE = {}
for _i, _j in PAIRS:
    _a, _b, _c = sorted(set(range(5)) - {_i, _j})
    VALENCE[(_i, _j)] = factorial(_b - _a) * factorial(_c - _b) * factorial(5 - _c + _a)

# ---------------------------------------------------------------- triangulation


def build():
    """Ordered four-simplices x, x+e_p1, ..., x+e_p1+...+e_p4 of the periodic 4^4 lattice.
    Edge index (mask-1)*256 + site(start), mask = axes crossed; index 3840 is a zero sentinel."""
    sites = list(product(range(4), repeat=4))
    rank = {s: i for i, s in enumerate(sites)}
    maps = np.full((N_SIMP, 5, 5), N_EDGES, dtype=np.int64)
    verts = np.zeros((N_SIMP, 5), dtype=np.int64)
    c = 0
    for s in sites:
        for steps in permutations(range(4)):
            path = [s]
            for ax in steps:
                nxt = list(path[-1])
                nxt[ax] = (nxt[ax] + 1) % 4
                path.append(tuple(nxt))
            verts[c] = [rank[p] for p in path]
            for i, j in PAIRS:
                mask = sum(1 << k for k in steps[i:j])
                maps[c, i, j] = maps[c, j, i] = (mask - 1) * 256 + rank[path[i]]
            c += 1
    return sites, maps, verts


def edge_classes(sites, maps):
    """Fifteen classes, each containing exactly one edge of every four-simplex.
    Short edges (one axis, or all four): one class per generator.  Long edges: for each of the
    five cyclic generators g, the edges whose cyclic arc contains g, split by the parity of
    psi_g(arc start), psi_g(x) = sum_{i != g} x_i (g < 4), psi_4(x) = sum_i x_i."""
    info = [(m, [k for k in range(4) if m >> k & 1], s) for m in range(1, 16) for s in sites]
    out = [np.array([e for e, (m, J, s) in enumerate(info) if m == 1 << g]) for g in range(4)]
    out.append(np.array([e for e, (m, J, s) in enumerate(info) if m == 15]))
    for g in range(5):
        for col in (0, 1):
            sel = []
            for e, (m, J, s) in enumerate(info):
                if len(J) == 2:
                    pair, start = set(J), s
                elif len(J) == 3:
                    pair = ({0, 1, 2, 3} - set(J)) | {4}
                    start = tuple((s[k] + (k in J)) % 4 for k in range(4))
                else:
                    continue
                if g in pair:
                    psi = sum(start[k] for k in range(4) if k != g) if g < 4 else sum(start)
                    if psi % 2 == col:
                        sel.append(e)
            out.append(np.array(sel))
    classes = []
    for edges in out:
        member = np.zeros(N_EDGES + 1, dtype=bool)
        member[edges] = True
        pos = np.full(N_SIMP, -1)
        cnt = np.zeros(N_SIMP, dtype=int)
        for i, j in PAIRS:
            hit = member[maps[:, i, j]]
            cnt += hit
            pos[hit] = i * 5 + j
        local = np.full(N_EDGES + 1, -1)
        local[edges] = np.arange(len(edges))
        owner = local[maps.reshape(N_SIMP, 25)[np.arange(N_SIMP), pos]]
        deg = N_SIMP // len(edges)
        order = np.argsort(owner, kind='stable')
        classes.append(dict(edges=edges, pos=pos, owner=owner, order=order, deg=deg,
                            i=pos // 5, j=pos % 5, once=bool(np.all(cnt == 1)),
                            grouped=bool(np.all(owner[order].reshape(-1, deg) == np.arange(len(edges))[:, None]))))
    return classes


def initial(sites, profile):
    levels, amp = {'equilateral': ([1, 1, 1, 1], 0.0), 'positive': ([1, 1.3, 1.475, 1.2], .11),
                   'negative': ([1, 1, .3242533, 1], 0.0), 'flat': ([0.8, 1.2, 1.2, 0.8], 0.0)}[profile]
    q = np.zeros(N_EDGES + 1)
    for mask in range(1, 16):
        j = bin(mask).count('1')
        for i, s in enumerate(sites):
            q[256 * (mask - 1) + i] = levels[j - 1] * (1 + amp * (-1) ** sum(s) * (1 + (-1) ** j))
    return q

# ---------------------------------------------------------------- observables


def gram(E):
    return (E[..., 0, 1:, None] + E[..., 0, None, 1:] - E[..., 1:, 1:]) / 2


def observables(q, maps):
    """T = S_R/sqrt(V) by per-simplex terms F_sigma with inverse-Gram dual normals."""
    E = q[maps]
    G = gram(E)
    det = np.linalg.det(G)
    P = np.vstack((-np.ones(4), np.eye(4)))
    Nm = P @ np.linalg.inv(G) @ P.T
    F = np.zeros(N_SIMP)
    for (i, j), n in VALENCE.items():
        a, b, c = sorted(set(range(5)) - {i, j})
        x, y, z = E[:, a, b], E[:, a, c], E[:, b, c]
        area = np.sqrt(4 * x * y - (x + y - z) ** 2) / 4
        cosv = -Nm[:, i, j] / np.sqrt(Nm[:, i, i] * Nm[:, j, j])
        F += area * (2 * pi / n - np.arccos(np.clip(cosv, -1, 1)))
    V = np.sqrt(det).sum() / 24
    chi = det / E.max(axis=(1, 2)) ** 4
    return dict(T=F.sum() / np.sqrt(V), V=V, chi_min=chi.min(), chi_q=np.quantile(chi, [0.01, 0.1, 0.5]))


def T_hinge_sum(q, maps, verts):
    """Second evaluation: vertex coordinates, outward normals by cofactor expansion, coordinate
    areas, valences counted from the triangulation, S_R = sum_h A_h (2 pi - sum of angles)."""
    E = q[maps]
    X = np.zeros((N_SIMP, 5, 4))
    X[:, 1:, :] = np.linalg.cholesky(gram(E))
    normals = np.empty((N_SIMP, 5, 4))
    for i in range(5):
        rest = [k for k in range(5) if k != i]
        d = X[:, rest[1:], :] - X[:, rest[:1], :]
        nv = np.stack([(-1) ** m * np.linalg.det(d[:, :, [c for c in range(4) if c != m]]) for m in range(4)], 1)
        nv[np.einsum('nk,nk->n', X[:, i] - X[:, rest[0]], nv) > 0] *= -1
        normals[:, i] = nv / np.linalg.norm(nv, axis=1, keepdims=True)
    keys, areas, thetas = [], [], []
    for i, j in PAIRS:
        a, b, c = sorted(set(range(5)) - {i, j})
        u, w = X[:, b] - X[:, a], X[:, c] - X[:, a]
        areas.append(0.5 * np.sqrt((u * u).sum(1) * (w * w).sum(1) - (u * w).sum(1) ** 2))
        thetas.append(np.arccos(np.clip(-(normals[:, i] * normals[:, j]).sum(1), -1, 1)))
        k = np.sort(verts[:, [a, b, c]], axis=1)
        keys.append(k[:, 0] * 65536 + k[:, 1] * 256 + k[:, 2])
    keys, areas, thetas = map(np.concatenate, (keys, areas, thetas))
    uniq, inv, counts = np.unique(keys, return_inverse=True, return_counts=True)
    a_mean = np.bincount(inv, areas) / counts
    S = (a_mean * (2 * pi - np.bincount(inv, thetas))).sum()
    V = np.abs(np.linalg.det(X[:, 1:, :])).sum() / 24
    return S / np.sqrt(V), len(uniq), np.bincount(counts)

# ---------------------------------------------------------------- block Gibbs sampler


def chol_solve(L, r):
    w0 = r[:, 0] / L[:, 0, 0]
    w1 = (r[:, 1] - L[:, 1, 0] * w0) / L[:, 1, 1]
    w2 = (r[:, 2] - L[:, 2, 0] * w0 - L[:, 2, 1] * w1) / L[:, 2, 2]
    w3 = (r[:, 3] - L[:, 3, 0] * w0 - L[:, 3, 1] * w1 - L[:, 3, 2] * w2) / L[:, 3, 3]
    y3 = w3 / L[:, 3, 3]
    y2 = (w2 - L[:, 3, 2] * y3) / L[:, 2, 2]
    y1 = (w1 - L[:, 2, 1] * y2 - L[:, 3, 1] * y3) / L[:, 1, 1]
    y0 = (w0 - L[:, 1, 0] * y1 - L[:, 2, 0] * y2 - L[:, 3, 0] * y3) / L[:, 0, 0]
    return np.stack([y0, y1, y2, y3], axis=1)


def det_quadratic(q, maps, b):
    """det G_sigma as an exact quadratic A x^2 + B x + C in the class edge x of each simplex
    (rank-two update of the Gram matrix), plus the largest other squared edge M_sigma."""
    E = q[maps]
    Lc = np.linalg.cholesky(gram(E))
    D0 = np.prod(np.diagonal(Lc, axis1=1, axis2=2), axis=1) ** 2
    s_all = np.arange(N_SIMP)
    x0 = q[b['edges']][b['owner']]
    zero = b['i'] == 0
    a = np.where(zero, b['j'] - 1, b['i'] - 1)
    c = b['j'] - 1
    ea = np.zeros((N_SIMP, 4)); ea[s_all, a] = 1.0
    v = np.zeros((N_SIMP, 4)); v[s_all, c] = 1.0; v[zero] = 1.0
    y, z = chol_solve(Lc, ea), chol_solve(Lc, v)
    s_uu, s_uv, s_vv = y[s_all, a], (v * y).sum(-1), (v * z).sum(-1)
    s1 = np.where(zero, s_uv, -s_uv)
    s2 = (s_uv ** 2 - s_uu * s_vv) / 4
    A = D0 * s2
    B = D0 * s1 - 2 * A * x0
    C = D0 - D0 * s1 * x0 + A * x0 * x0
    flat = E.reshape(N_SIMP, 25).copy()
    flat[s_all, b['pos']] = -1.0
    flat[s_all, b['j'] * 5 + b['i']] = -1.0
    return A, B, C, flat.max(axis=1), x0


class Sampler:
    """Density exp(-V) on the fat cone in squared-length Lebesgue measure.  A class update draws
    every class edge from its exact conditional law (independent across the class); one sweep
    updates the fifteen classes in random order and then redraws V from Gamma(1920, 1)."""
    KN = 17

    def __init__(self, seed, profile, q=None):
        self.sites, self.maps, self.verts = build()
        self.classes = edge_classes(self.sites, self.maps)
        self.rng = np.random.Generator(np.random.PCG64(seed))
        if q is None:
            q = initial(self.sites, profile)
            q[:N_EDGES] *= np.sqrt(K_RADIAL / observables(q, self.maps)['V'])
        self.q = q.copy()
        self.q[N_EDGES] = 0.0
        self.tries = self.draws = 0

    def conditional(self, b):
        A, B, C, M, x0 = det_quadratic(self.q, self.maps, b)
        assert np.all(A < 0)
        ok = lambda x: ((A * x + B) * x + C > 0) & ((A * x + B) * x + C >= np.maximum(x, M) ** 4 / 16)
        g = lambda x: (A * x + B) * x + C - x ** 4 / 16
        dg = lambda x: 2 * A * x + B - x ** 3 / 4
        assert np.all(ok(x0))
        M4 = M ** 4 / 16
        Mfeas = (A * M + B) * M + C >= M4
        sq = np.sqrt(np.maximum(B * B - 4 * A * (C - M4), 0))
        r_small, r_big = (-B + sq) / (2 * A), (-B - sq) / (2 * A)
        low_quad = (x0 <= M) | Mfeas
        up_quart = (x0 >= M) | Mfeas
        with np.errstate(all='ignore'):        # Newton on concave g from outside its roots
            xn = M.copy()
            for _ in range(60):
                xn = np.where(low_quad, xn, xn - g(xn) / dg(xn))
            xl = np.where(low_quad, np.maximum(0.0, r_small), xn)
            xn = 2 * (C - B * B / (4 * A)) ** 0.25 * (1 + 1e-9)
            for _ in range(80):
                xn = np.where(up_quart, xn - g(xn) / dg(xn), xn)
            xu = np.where(up_quart, xn, r_big)
        nb, deg, order, owner = len(b['edges']), b['deg'], b['order'], b['owner']
        lo = xl[order].reshape(nb, deg).max(-1) * (1 + 1e-12)
        hi = xu[order].reshape(nb, deg).min(-1) * (1 - 1e-12)
        q0 = self.q[b['edges']]
        assert np.all(hi > lo) and np.all(lo <= q0) and np.all(q0 <= hi)
        assert np.all(ok(lo[owner])) and np.all(ok(hi[owner]))
        logd = lambda X: -np.sqrt((A * X[..., owner] + B) * X[..., owner] + C)[..., order].reshape(
            X.shape[:-1] + (nb, deg)).sum(-1) / 24
        return dict(lo=lo, hi=hi, logd=logd, ok=ok, owner=owner)

    def draw(self, b, cond):
        """Exact draw: piecewise-exponential secant envelope of the convex log density, accept/reject."""
        lo, hi, logd = cond['lo'], cond['hi'], cond['logd']
        nb, K = len(lo), self.KN
        X = lo[None, :] + (hi - lo)[None, :] * np.linspace(0, 1, K)[:, None]
        fg = logd(X)
        fmax = fg.max(0)
        fg = fg - fmax
        dx = (hi - lo) / (K - 1)
        slope = (fg[1:] - fg[:-1]) / dx
        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            piece = np.where(np.abs(slope * dx) > 1e-12, np.expm1(slope * dx) / slope, dx)
        cm = np.cumsum(np.exp(fg[:-1]) * piece, axis=0)
        new = self.q[b['edges']].copy()
        pending = np.arange(nb)
        while len(pending):
            self.tries += len(pending)
            k = np.minimum((cm[:, pending] < self.rng.random(len(pending)) * cm[-1, pending]).sum(0), K - 2)
            s, d = slope[k, pending], dx[pending]
            u = self.rng.random(len(pending))
            with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
                off = np.where(np.abs(s * d) > 1e-12, np.log1p(u * np.expm1(s * d)) / s, u * d)
            off = np.clip(off, 0, d)
            x = lo[pending] + k * d + off
            trial = new.copy()
            trial[pending] = x
            gap = logd(trial[None, :])[0][pending] - fmax[pending] - (fg[k, pending] + s * off)
            assert np.all(gap < 1e-9)
            acc = np.log(self.rng.random(len(pending))) < gap
            new[pending[acc]] = x[acc]
            pending = pending[~acc]
        self.draws += nb
        assert np.all(cond['ok'](new[cond['owner']]))
        return new

    def sweep(self):
        for c in self.rng.permutation(len(self.classes)):
            b = self.classes[c]
            self.q[b['edges']] = self.draw(b, self.conditional(b))
        vpre = np.sqrt(np.linalg.det(gram(self.q[self.maps]))).sum() / 24
        self.q[:N_EDGES] *= np.sqrt(self.rng.gamma(float(K_RADIAL)) / vpre)
        return vpre


SHORT = np.array([e for e in range(N_EDGES) if (e // 256 + 1) in (1, 2, 4, 8, 15)])
LONG = np.setdiff1d(np.arange(N_EDGES), SHORT)


def chain(tag, seed, profile, seconds, outdir):
    state, log = os.path.join(outdir, f'{tag}.state.npz'), os.path.join(outdir, f'{tag}.jsonl')
    if os.path.exists(state):
        z = np.load(state)
        S = Sampler(seed, profile, z['q'])
        S.rng.bit_generator.state = json.loads(str(z['rng']))
        n = int(z['n'])
    else:
        S, n = Sampler(seed, profile), 0
    t0 = time.time()
    with open(log, 'a') as fh:
        while time.time() - t0 < seconds:
            vpre = S.sweep()
            n += 1
            o = observables(S.q, S.maps)
            fh.write(json.dumps(dict(n=n, T=o['T'], V=o['V'], Vpre=vpre, chi_min=o['chi_min'],
                                     chi_q=[float(x) for x in o['chi_q']],
                                     lshort=float(np.log(S.q[SHORT]).mean()), llong=float(np.log(S.q[LONG]).mean()),
                                     acc=S.draws / max(S.tries, 1))) + '\n')
            fh.flush()
    np.savez(state, q=S.q, rng=json.dumps(S.rng.bit_generator.state), n=n)
    print(tag, 'sweeps', n)


def summary(outdir, burn=50):
    tags = sorted(f[:-6] for f in os.listdir(outdir) if f.endswith('.jsonl'))
    data = {t: [json.loads(l) for l in open(os.path.join(outdir, t + '.jsonl'))][burn:] for t in tags}
    def bm(x, size=50):
        n = len(x) // size
        m = np.asarray(x[:n * size]).reshape(n, size).mean(1)
        return m.std(ddof=1) / np.sqrt(n)
    print('chains', {t: len(v) for t, v in data.items()})
    for name, f in [('E T', lambda r: r['T']), ('E T^2', lambda r: r['T'] ** 2), ('E T^3', lambda r: r['T'] ** 3),
                    ('P(T<=-27)', lambda r: float(r['T'] <= -27)), ('E Vpre', lambda r: r['Vpre'])]:
        xs = {t: np.array([f(r) for r in v]) for t, v in data.items()}
        w = np.array([len(x) for x in xs.values()], float)
        pooled = np.concatenate(list(xs.values())).mean()
        se = np.sqrt(np.sum((w / w.sum()) ** 2 * np.array([bm(x) ** 2 for x in xs.values()])))
        print(f'{name}: {pooled:.6g} (batch-means standard error {se:.2g}); per chain',
              ' '.join(f'{x.mean():.6g}' for x in xs.values()))
    T = np.concatenate([[r['T'] for r in v] for v in data.values()])
    print(f'Var T {T.var():.4f}; T between {T.min():.3f} and {T.max():.3f}')

# ---------------------------------------------------------------- toy shape laws

TOY = {  # shape laws used in chapter 10 and appendix H
    'P(-1,2)=(2/3,1/3)': [(-1, Fr(2, 3)), (2, Fr(1, 3))],
    'P(1,-2,3)=(1/2,2/5,1/10)': [(1, Fr(1, 2)), (-2, Fr(2, 5)), (3, Fr(1, 10))],
    'P(-2,0,1,3)=(4,8,5,1)/18': [(-2, Fr(4, 18)), (0, Fr(8, 18)), (1, Fr(5, 18)), (3, Fr(1, 18))],
}


def toy_moments(law, N=9):
    mom = [sum(p * Fr(t) ** n for t, p in law) for n in range(N + 1)]
    kap = [Fr(0)] * (N + 1)
    for n in range(1, N + 1):
        kap[n] = mom[n] - sum(comb(n - 1, k - 1) * kap[k] * mom[n - k] for k in range(1, n))
    c = mom[2] / 2
    e = [(-c) ** (n // 2) / factorial(n // 2) if n % 2 == 0 else Fr(0) for n in range(N + 1)]
    K = [sum(e[i] * mom[n - i] / factorial(n - i) for i in range(n + 1)) for n in range(N + 1)]
    s = sp.symbols('s')
    M = sum(sp.Rational(p.numerator, p.denominator) * sp.exp(s * t) for t, p in law)
    Ks = sp.series(sp.exp(-sp.Rational(c.numerator, c.denominator) * s ** 2) * M, s, 0, N + 1).removeO()
    Ls = sp.series(sp.log(M), s, 0, N + 1).removeO()
    same = all(sp.Rational(K[n].numerator, K[n].denominator) == Ks.coeff(s, n) for n in range(N + 1)) and \
        all(sp.Rational(kap[n].numerator, kap[n].denominator) == Ls.coeff(s, n) * factorial(n) for n in range(1, N + 1))
    return mom, kap, c, K, same

# ---------------------------------------------------------------- Taylor-model certificate


class TM:
    """x = c + sum_k a_k d_k + e with |d_k| <= H[k] and |e| <= rho (arb balls throughout)."""
    H = []

    def __init__(self, c, a=None, rho=None):
        self.c = c if isinstance(c, arb) else arb(c)
        self.a = a if a is not None else [arb(0)] * len(TM.H)
        self.rho = rho if rho is not None else arb(0)

    def lin(self):
        s = arb(0)
        for a, h in zip(self.a, TM.H):
            s += abs(a) * h
        return s

    def rng(self):
        return self.c + arb(0, (self.lin() + self.rho).upper())

    def __add__(s, o):
        o = o if isinstance(o, TM) else TM(o)
        return TM(s.c + o.c, [x + y for x, y in zip(s.a, o.a)], s.rho + o.rho)
    __radd__ = __add__

    def __neg__(s):
        return TM(-s.c, [-x for x in s.a], s.rho)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, TM) else TM(o)))

    def __rsub__(s, o):
        return TM(o) - s

    def __mul__(s, o):
        if not isinstance(o, TM):
            o = o if isinstance(o, arb) else arb(o)
            return TM(s.c * o, [x * o for x in s.a], s.rho * abs(o))
        Rx, Ry = s.lin(), o.lin()
        rho = Rx * Ry + s.rho * (abs(o.c) + Ry + o.rho) + o.rho * (abs(s.c) + Rx)
        return TM(s.c * o.c, [s.c * y + o.c * x for x, y in zip(s.a, o.a)], rho)
    __rmul__ = __mul__

    def _unary(s, f0, f1, f2abs):
        R = s.lin() + s.rho
        return TM(f0, [f1 * x for x in s.a], abs(f1) * s.rho + f2abs * R * R / 2)

    def recip(s):
        X = s.rng()
        return s._unary(1 / s.c, -1 / (s.c * s.c), abs(2 / (X * X * X)))

    def __truediv__(s, o):
        return s * (o if isinstance(o, TM) else TM(o)).recip()

    def sqrt(s):
        X = s.rng()
        r = s.c.sqrt()
        return s._unary(r, 1 / (2 * r), abs(1 / (4 * X * X.sqrt())))

    def acos(s):
        X = s.rng()
        return s._unary(s.c.acos(), -1 / (1 - s.c * s.c).sqrt(), abs(X / (1 - X * X) ** (arb(3) / 2)))


def F_sigma_tm(L):
    """Taylor model of F_sigma for ten squared lengths L (in PAIRS order); also the pivot ranges."""
    E = [[None] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(PAIRS):
        E[i][j] = E[j][i] = L[k]
    G = [[(E[0][a + 1] + E[0][b + 1] - E[a + 1][b + 1]) * arb(0.5) if a != b else E[0][a + 1]
          for b in range(4)] for a in range(4)]
    Mx = [row[:] + [TM(1 if r == c else 0) for c in range(4)] for r, row in enumerate(G)]
    pivots = []
    for c in range(4):
        piv = Mx[c][c]
        pivots.append(piv.rng())
        Mx[c] = [x / piv for x in Mx[c]]
        for r in range(4):
            if r != c:
                f = Mx[r][c]
                Mx[r] = [x - f * y for x, y in zip(Mx[r], Mx[c])]
    Gi = [row[4:] for row in Mx]

    def nm(i, j):
        if i > 0 and j > 0:
            return Gi[i - 1][j - 1]
        if i == 0 and j == 0:
            return sum((Gi[a][b] for a in range(4) for b in range(4)), TM(0))
        return -sum((Gi[a][max(i, j) - 1] for a in range(4)), TM(0))
    F = TM(0)
    for (i, j), n in VALENCE.items():
        a, b, c = sorted(set(range(5)) - {i, j})
        x, y, z = E[a][b], E[a][c], E[b][c]
        area = (4 * x * y - (x + y - z) * (x + y - z)).sqrt() * arb(0.25)
        cosv = -nm(i, j) / (nm(i, i) * nm(j, j)).sqrt()
        F = F + area * (2 * arb.pi() / n - cosv.acos())
    return F, pivots


def box_upper(lo, hi, q):
    """Rigorous upper bound of F_sigma(q * l) over l in prod [lo, hi], or None if not proved."""
    TM.H = [(b - a) / 2 for a, b in zip(lo, hi)]
    ell = [TM((a + b) / 2, [arb(1) if k == e else arb(0) for k in range(10)]) for e, (a, b) in enumerate(zip(lo, hi))]
    F, piv = F_sigma_tm([ell[k] * q[k] for k in range(10)])
    ub = (F.c + F.lin() + F.rho).upper()
    return ub if all(p > 0 for p in piv) and ub.is_finite() else None


def certify(lo, hi, q, depth=14):
    """Bisect the widest side until every sub-box has a negative upper bound."""
    stack, worst, boxes = [(lo, hi, 0)], None, 0
    while stack:
        a, b, d = stack.pop()
        ub = box_upper(a, b, q)
        if ub is not None and ub < 0:
            boxes += 1
            worst = ub if worst is None or ub > worst else worst
            continue
        if d >= depth:
            return False, boxes, None
        e = max(range(10), key=lambda k: b[k] - a[k])
        mid = (a[e] + b[e]) / 2
        b1, a2 = list(b), list(a)
        b1[e], a2[e] = mid, mid
        stack += [(a, b1, d + 1), (a2, b, d + 1)]
    return True, boxes, worst

# ---------------------------------------------------------------- checks


def checks():
    good = []

    def report(ok, text):
        good.append(bool(ok))
        print(('PASS ' if ok else 'FAIL ') + text, flush=True)

    sites, maps, verts = build()
    inc = np.bincount(maps[:, [0, 0, 0, 0, 1, 1, 1, 2, 2, 3], [1, 2, 3, 4, 2, 3, 4, 3, 4, 4]].ravel(), minlength=N_EDGES + 1)[:N_EDGES]
    Tq, hinges, val = T_hinge_sum(initial(sites, 'equilateral'), maps, verts)
    report(len(sites) == 256 and maps.max() == N_EDGES and hinges == 12800 and val[4] == 7680 and val[6] == 5120
           and np.sum(inc == 24) == 1280 and np.sum(inc == 12) == 2560,
           'triangulation: 256 sites, 3840 edges, 6144 four-simplices, 12800 hinges (7680 of valence 4, 5120 of valence 6); '
           '1280 edges in 24 simplices, 2560 in 12')
    classes = edge_classes(sites, maps)
    cover = np.bincount(np.concatenate([c['edges'] for c in classes]), minlength=N_EDGES)
    report(len(classes) == 15 and all(c['once'] and c['grouped'] for c in classes)
           and set(cover[SHORT]) == {1} and set(cover[LONG]) == {2},
           'fifteen edge classes, each meeting every four-simplex in exactly one edge; short edges in one class, long edges in two')
    rng = np.random.default_rng(7)
    q = initial(sites, 'positive')
    worst = 0.0
    for b in classes:
        A, B, C, M, x0 = det_quadratic(q, maps, b)
        q2 = q.copy()
        q2[b['edges']] = q[b['edges']] * (1 + rng.uniform(-0.3, 0.3, len(b['edges'])))
        xs = q2[b['edges']][b['owner']]
        direct = np.linalg.det(gram(q2[maps]))
        worst = max(worst, np.abs((A * xs + B) * xs + C - direct).max() / np.abs(direct).max())
        if not np.all(A < 0):
            worst = np.inf
    report(worst < 1e-10, 'determinant along each class is the concave rank-two quadratic (largest relative error %.1e)' % worst)
    stated = {'flat': (0.0, 125 / 1296), 'equilateral': (-20.2802306, 5 / 16), 'positive': (2.2307747, 0.0636660),
              'negative': (-153.8252013, 0.06250003)}
    for prof, (t_ref, c_ref) in stated.items():
        qp = initial(sites, prof)
        o = observables(qp, maps)
        t2 = T_hinge_sum(qp, maps, verts)[0]
        report(abs(o['T'] - t2) < 1e-9 and abs(o['T'] - t_ref) < 1e-7 and abs(o['chi_min'] - c_ref) < 1e-7,
               f'{prof} profile: T = {o["T"]:.10f} (hinge-sum evaluation differs by {abs(o["T"] - t2):.1e}), least fatness {o["chi_min"]:.8f}')
    ctx.prec = 200
    F1 = 5 * arb(3).sqrt() / 4 * (5 * arb.pi() / 6 - 2 * (arb(1) / 4).acos())
    T1 = 6144 * F1 / (6144 * arb(5).sqrt() / 96).sqrt()
    t_float = observables(initial(sites, 'equilateral'), maps)['T']
    report(abs(T1 - t_float) < 1e-9 and abs(T1 - Tq) < 1e-9,
           f'all-ones lattice: T = {T1.str(22)} contains both floating evaluations')
    ratio = ((arb(3841) / 2).lgamma() - arb(1920).lgamma()).exp()
    report(abs(6144 / ratio - arb('140.2261037276760455')) < 1e-15,
           f'E[T] = 6144 Gamma(1920)/Gamma(1920.5) E[F_sigma] with constant {(6144 / ratio).str(20)}; '
           f'coupling column constant Gamma(1920.5)/(2 Gamma(1920)) = {(ratio / 2).str(16)}')
    ctx.prec = 120
    expect = {'P(-1,2)=(2/3,1/3)': ('nonconstant term of K first at degree 3 (odd), m = 3', 3, 3),
              'P(1,-2,3)=(1/2,2/5,1/10)': ('nonconstant term of K first at degree 4 (even), m = 5', 4, 5),
              'P(-2,0,1,3)=(4,8,5,1)/18': ('nonconstant term of K first at degree 5 (odd), m = 5', 5, 5)}
    for name, law in TOY.items():
        mom, kap, c, K, same = toy_moments(law)
        lead = next(n for n in range(1, 10) if K[n] != 0)
        m = next(n for n in range(1, 10, 2) if mom[n] != 0)
        lemma = all(K[n] == 0 for n in range(1, m, 2)) and K[m] == mom[m] / factorial(m)
        text, l_ref, m_ref = expect[name]
        report(same and lemma and mom[1] == 0 and lead == l_ref and m == m_ref,
               f'shape law {name}: E T = 0, E T^2 = {mom[2]}, E T^3 = {mom[3]}, E T^4 = {mom[4]}, E T^5 = {mom[5]}; '
               f'K = 1 + {K[lead]} s^{lead} + ...; {text}; lowest odd coefficient of K equals E[T^m]/m!; '
               f'enumeration and series agree')
    r = arb(101) / 100
    F87 = r ** (arb(8) / 7)
    for p in range(1, 5):
        qv = [r if i >= p else arb(1) for i, j in PAIRS]
        ub = box_upper([arb(1)] * 10, [F87] * 10, qv)
        report(ub is not None and ub < 0,
               f'ratio-restricted readings, x step at position {p}: F_sigma <= {ub.str(6) if ub is not None else None} < 0 '
               f'for every l in [1, r^(8/7)]^10')
    ok, boxes, worst = certify([arb(1)] * 10, [r ** (arb(15) / 7)] * 10, [arb(1)] * 10)
    report(ok, f'every four-simplex whose ten squared lengths lie within a factor r^(15/7) of each other has F_sigma < 0 '
               f'({boxes} boxes, largest upper bound {worst.str(4) if worst is not None else None})')
    S = Sampler(2024, 'equilateral')
    Ts = []
    for _ in range(40):
        S.sweep()
        Ts.append(observables(S.q, S.maps)['T'])
    Ts = np.array(Ts[10:])
    report(np.all((-32 < Ts) & (Ts < -27)) and -30.5 < Ts.mean() < -28.5,
           f'short chain from the all-ones start (seed 2024): sweeps 11-40 have mean T = {Ts.mean():.3f}, '
           f'range [{Ts.min():.3f}, {Ts.max():.3f}]')
    b = S.classes[7]
    cond = S.conditional(b)
    draws = np.array([S.draw(b, cond) for _ in range(200)])
    X = cond['lo'][None, :] + (cond['hi'] - cond['lo'])[None, :] * np.linspace(0, 1, 2001)[:, None]
    f = cond['logd'](X)
    w = np.exp(f - f.max(0))
    cdf = np.concatenate([np.zeros((1, X.shape[1])), np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(X, axis=0), axis=0)])
    cdf /= cdf[-1]
    pit = np.concatenate([np.interp(draws[:, e], X[:, e], cdf[:, e]) for e in range(X.shape[1])])
    ks = stats.kstest(pit, 'uniform')
    report(ks.pvalue > 1e-3, f'conditional draws of a long-edge class against the quadrature distribution function: '
                             f'{pit.size} draws, Kolmogorov-Smirnov p = {ks.pvalue:.3f}')
    print('RESULT: as stated' if all(good) else 'RESULT: NOT as stated')
    return all(good)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'chain':
        chain(sys.argv[2], int(sys.argv[3]), sys.argv[4], float(sys.argv[5]), sys.argv[6])
    elif len(sys.argv) > 1 and sys.argv[1] == 'summary':
        summary(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 50)
    else:
        sys.exit(0 if checks() else 1)
