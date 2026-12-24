"""Exact one-layer cross-check of the zero-coupling Regge samplers on the periodic 4^4 lattice.

    python3 ch39-regge-sampler-crosscheck.py
        all checks, one line per check, last line RESULT; exit status 1 on failure
    python3 ch39-regge-sampler-crosscheck.py --control
        the same checks with two deliberate errors: the Metropolis update without the
        Hastings factor e^delta, and the heat bath without its acceptance step (draws from the
        piecewise-constant envelope); this run must end with RESULT: FAILED
    --replicas N   replicas per one-layer test (default 6000)
    python3 ch39-regge-sampler-crosscheck.py chain TAG SEED SECONDS DIR
        run or resume one heat-bath chain from the equilateral profile, one CSV row per sweep
    python3 ch39-regge-sampler-crosscheck.py summary BURN FILE...
        mean of T and T^3 with blocking standard errors for CSV files (columns sweep,T,...)

Target: the density exp(-V) in squared-edge-length Lebesgue measure on the fat cone (every
four-simplex has a positive definite Gram matrix and det G >= Q^4/16, Q its largest squared
edge).  A layer is the set of 256 edges whose forward steps cross one fixed nonempty subset of
the four axes.  A four-simplex contains at most one edge of a layer, so conditional on all
other edges the 256 edges of a layer are independent.  Freezing every other edge, the law of
each layer edge is computed independently of both samplers (mpmath determinants, bisection on
a concave function, Chebyshev quadrature).  Then
  * the Metropolis layer update of ch39-regge-lattice-sampler.py (lines copied verbatim) is
    applied once to exact draws: an invariant kernel leaves their law unchanged;
  * the exact heat-bath draw of this program is compared with the same law.
Requires NumPy and mpmath.
"""
import os
import sys
import time
from itertools import combinations, permutations, product
from math import factorial, pi

import mpmath as mp
import numpy as np
from numpy.polynomial import chebyshev as C

N_EDGES, K_RADIAL = 3840, 1920
SHORT_MASKS = (1, 2, 4, 8, 15)
FAILS = []


def report(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILS.append(text)


# ------------------------------------------------------------------ lattice and curvature

def build():
    """Freudenthal-Kuhn triangulation of the periodic 4^4 lattice.  Edge index
    (mask-1)*256 + rank(start site); index 3840 is a sentinel with q = 0 on the diagonal."""
    sites = list(product(range(4), repeat=4))
    rank = {s: i for i, s in enumerate(sites)}
    maps, paths = [], []
    for s in sites:
        for steps in permutations(range(4)):
            path = [s]
            for ax in steps:
                nxt = list(path[-1]); nxt[ax] = (nxt[ax] + 1) % 4
                path.append(tuple(nxt))
            E = np.full((5, 5), N_EDGES, dtype=np.int64)
            for i, j in combinations(range(5), 2):
                mask = sum(1 << k for k in steps[i:j])
                E[i, j] = E[j, i] = (mask - 1) * 256 + rank[path[i]]
            maps.append(E); paths.append(path)
    maps = np.array(maps)
    hinges = list(combinations(range(5), 3))
    count = {}
    for path in paths:
        for t in hinges:
            key = frozenset(path[v] for v in t)
            count[key] = count.get(key, 0) + 1
    val = np.array([[count[frozenset(path[v] for v in t)] for t in hinges] for path in paths])
    return sites, maps, val, hinges, count


def F_and_vol(Esq, val, hinges):
    """Per-simplex F = sum_h A_h (2 pi / n_h - theta_h) and 4-volume, from Cholesky coordinates
    and dihedral angles measured between projections orthogonal to the hinge plane."""
    n = Esq.shape[0]
    G = (Esq[:, 0, 1:, None] + Esq[:, 0, None, 1:] - Esq[:, 1:, 1:]) / 2
    Lc = np.linalg.cholesky(G)
    X = np.concatenate([np.zeros((n, 1, 4)), Lc], axis=1)
    vol = np.prod(np.diagonal(Lc, axis1=1, axis2=2), axis=1) / 24
    F = np.zeros(n)
    for h, (a, b, c) in enumerate(hinges):
        i, j = sorted(set(range(5)) - {a, b, c})
        u1, u2 = X[:, b] - X[:, a], X[:, c] - X[:, a]
        e1 = u1 / np.linalg.norm(u1, axis=1, keepdims=True)
        w2 = u2 - (u2 * e1).sum(1, keepdims=True) * e1
        area = np.linalg.norm(u1, axis=1) * np.linalg.norm(w2, axis=1) / 2
        e2 = w2 / np.linalg.norm(w2, axis=1, keepdims=True)

        def perp(v):
            return v - (v * e1).sum(1, keepdims=True) * e1 - (v * e2).sum(1, keepdims=True) * e2
        pi_, pj_ = perp(X[:, i] - X[:, a]), perp(X[:, j] - X[:, a])
        cosv = (pi_ * pj_).sum(1) / (np.linalg.norm(pi_, axis=1) * np.linalg.norm(pj_, axis=1))
        F += area * (2 * pi / val[:, h] - np.arccos(np.clip(cosv, -1, 1)))
    return F, vol


def T_of(q, maps, val, hinges):
    F, V = F_and_vol(q[maps], val, hinges)
    return F.sum() / np.sqrt(V.sum()), V.sum()


def T_published_formula(q, maps):
    """Second algorithm: outward normals from the inverse Gram matrix (the published formula)."""
    E = q[maps]
    G = (E[:, 0, 1:, None] + E[:, 0, None, 1:] - E[:, 1:, 1:]) / 2
    volume = np.sqrt(np.linalg.det(G)).sum() / 24
    change = np.vstack((-np.ones(4), np.eye(4)))
    normals = change @ np.linalg.inv(G) @ change.T
    action = 0.
    for i, j in combinations(range(5), 2):
        a, b, c = sorted(set(range(5)) - {i, j})
        valence = factorial(b - a) * factorial(c - b) * factorial(5 - c + a)
        x, y, z = E[:, a, b], E[:, a, c], E[:, b, c]
        area = np.sqrt(4 * x * y - (x + y - z) ** 2) / 4
        cosine = -normals[:, i, j] / np.sqrt(normals[:, i, i] * normals[:, j, j])
        action += (area * (2 * pi / valence - np.arccos(cosine))).sum()
    return action / np.sqrt(volume)


def profile(sites, name):
    """Starting profiles of ch39-regge-lattice-sampler.py."""
    q = np.zeros(N_EDGES + 1)
    levels, amp = {'equilateral': ([1, 1, 1, 1], 0), 'positive': ([1, 1.3, 1.475, 1.2], .11),
                   'negative': ([1, 1, .3242533, 1], 0)}[name]
    for mask in range(1, 16):
        j = bin(mask).count('1')
        for i, s in enumerate(sites):
            q[256 * (mask - 1) + i] = levels[j - 1] * (1 + amp * (-1) ** sum(s) * (1 + (-1) ** j))
    return q


def gram_det(E):
    G = (E[..., 0, 1:, None] + E[..., 0, None, 1:] - E[..., 1:, 1:]) / 2
    return np.linalg.det(G)


# ------------------------------------------------------------------ layers and heat bath

def layers_of(maps):
    out = []
    for m in range(1, 16):
        lo = (m - 1) * 256
        cells, pos, owner = [], [], []
        for s in range(maps.shape[0]):
            for i, j in combinations(range(5), 2):
                e = maps[s, i, j]
                if lo <= e < lo + 256:
                    cells.append(s); pos.append((i, j)); owner.append(e - lo)
        cells, pos, owner = np.array(cells), np.array(pos), np.array(owner)
        order = np.argsort(owner, kind='stable')
        cells, pos, owner = cells[order], pos[order], owner[order]
        deg = len(cells) // 256
        other = np.ones((len(cells), 5, 5), dtype=bool)
        r = np.arange(len(cells))
        other[r, pos[:, 0], pos[:, 1]] = other[r, pos[:, 1], pos[:, 0]] = False
        for d in range(5):
            other[:, d, d] = False
        out.append(dict(mask=m, lo=lo, cells=cells, pos=pos, owner=owner, deg=deg, other=other))
    return out


class HeatBath:
    """Exact conditional draws for whole layers.  D_s(x) is the quadratic through three float
    determinants; h_s(x) = D_s(x) - max(x, M_s)^4/16 is concave, so the feasible set is an
    interval, found by bisection; the log density -sum_s sqrt(D_s)/24 is convex, so on each of
    K equal pieces the density is at most its larger end value: a piecewise-constant envelope
    with exact acceptance."""
    K = 32
    accept_all = False          # control only: skip the acceptance step (draw from the envelope)

    def __init__(self, q, maps, seed):
        self.maps = maps
        self.layers = layers_of(maps)
        self.q = q.copy(); self.q[N_EDGES] = 0.0
        self.rng = np.random.Generator(np.random.PCG64(seed))

    def conditional(self, L):
        cells, pos, deg = L['cells'], L['pos'], L['deg']
        E = self.q[self.maps[cells]]
        x0e = self.q[L['lo']:L['lo'] + 256]
        x0 = np.repeat(x0e, deg)
        r = np.arange(len(cells))

        def det_at(x):
            Ex = E.copy()
            Ex[r, pos[:, 0], pos[:, 1]] = Ex[r, pos[:, 1], pos[:, 0]] = x
            return gram_det(Ex)
        ys = [det_at(c * x0) for c in (0.5, 1.0, 1.5)]
        hh = 0.5 * x0
        a = (ys[2] - 2 * ys[1] + ys[0]) / (2 * hh * hh)
        b = (ys[2] - ys[0]) / (2 * hh) - 2 * a * x0
        c = ys[1] - a * x0 * x0 - b * x0
        M = np.where(L['other'], E, -1.0).reshape(len(cells), 25).max(1)

        def h(x):
            return (a * x + b) * x + c - np.maximum(x, M) ** 4 / 16
        assert np.all(h(x0) >= -1e-12 * x0 ** 2) and np.all(h(np.zeros_like(x0)) < 0)
        lo, hi = np.zeros_like(x0), x0.copy()
        for _ in range(64):
            mid = (lo + hi) / 2; ok = h(mid) >= 0
            hi, lo = np.where(ok, mid, hi), np.where(ok, lo, mid)
        left = hi
        lo, hi = x0.copy(), 2 * x0
        while np.any(h(hi) >= 0):
            hi = np.where(h(hi) >= 0, 2 * hi, hi)
        for _ in range(64):
            mid = (lo + hi) / 2; ok = h(mid) >= 0
            lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
        xl, xu = left.reshape(256, deg).max(1), lo.reshape(256, deg).min(1)
        return dict(xl=xl, xu=xu, A=a.reshape(256, deg), B=b.reshape(256, deg), C=c.reshape(256, deg))

    def draw(self, cond, R=None):
        """R independent exact draws per edge (shape (R,256)); R=None gives one draw (256,)."""
        xl, xu, A, B, Cc = cond['xl'], cond['xu'], cond['A'], cond['B'], cond['C']
        K = self.K
        nodes = xl[None] + (xu - xl)[None] * np.linspace(0, 1, K + 1)[:, None]
        D = (A[None] * nodes[..., None] + B[None]) * nodes[..., None] + Cc[None]
        lw = -np.sqrt(np.maximum(D, 0)).sum(-1) / 24
        top = np.maximum(lw[:-1], lw[1:])
        cm = np.cumsum(np.exp(top - top.max(0)), 0)          # equal piece widths
        shape = (1 if R is None else R, 256)
        out = np.empty(shape)
        todo = np.indices(shape).reshape(2, -1).T             # (row, edge)
        while len(todo):
            e = todo[:, 1]
            u = self.rng.random(len(e)) * cm[-1, e]
            k = np.minimum((cm[:, e] < u[None]).sum(0), K - 1)
            x = xl[e] + (xu[e] - xl[e]) * (k + self.rng.random(len(e))) / K
            Dx = (A[e] * x[:, None] + B[e]) * x[:, None] + Cc[e]
            gap = -np.sqrt(np.maximum(Dx, 0)).sum(1) / 24 - top[k, e]
            assert np.all(gap <= 1e-9)
            acc = np.log(self.rng.random(len(e))) < gap
            if self.accept_all:
                acc[:] = True
            out[todo[acc, 0], todo[acc, 1]] = x[acc]
            todo = todo[~acc]
        return out[0] if R is None else out

    def sweep(self):
        for m in self.rng.permutation(15):
            L = self.layers[m]
            self.q[L['lo']:L['lo'] + 256] = self.draw(self.conditional(L))
        vpre = np.sqrt(gram_det(self.q[self.maps])).sum() / 24
        self.q[:N_EDGES] *= np.sqrt(self.rng.gamma(float(K_RADIAL)) / vpre)
        return vpre


# ------------------------------------------------------------------ exact conditional law

mp.mp.dps = 40


def mpdet(Eb):
    G = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            G[i, j] = (Eb[0][i + 1] + Eb[0][j + 1] - Eb[i + 1][j + 1]) / 2
    return mp.det(G)


class ExactLayer:
    """Exact law of every edge of one layer with all other edges frozen, as Chebyshev series in
    t in [-1,1] on its feasible interval: normalized CDF, and f = summed F over incident cells."""
    DEG = 48

    def __init__(self, q, maps, val, hinges, mask):
        lo = (mask - 1) * 256
        self.edges = np.arange(lo, lo + 256)
        self.xl, self.xu = np.empty(256), np.empty(256)
        self.cdf, self.fc, self.cdf64 = [], [], []
        self.Ex, self.Ef = np.empty(256), np.empty(256)
        self.outside_ok = True
        for k, e in enumerate(self.edges):
            cells = np.where((maps == e).any(axis=(1, 2)))[0]
            x0 = mp.mpf(float(q[e]))
            co, Ms = [], []
            for s in cells:
                Em = maps[s]
                base = [[mp.mpf(float(q[Em[i, j]])) if i != j else mp.mpf(0) for j in range(5)] for i in range(5)]
                pos = [(i, j) for i in range(5) for j in range(5) if i != j and Em[i, j] == e]
                Ms.append(max(base[i][j] for i in range(5) for j in range(i + 1, 5) if Em[i, j] != e))
                xs = [x0 * mp.mpf(3) / 4, x0, x0 * mp.mpf(5) / 4]
                ys = []
                for xv in xs:
                    Eb = [row[:] for row in base]
                    for (i, j) in pos:
                        Eb[i][j] = xv
                    ys.append(mpdet(Eb))
                a2 = ((ys[2] - ys[1]) / (xs[2] - xs[1]) - (ys[1] - ys[0]) / (xs[1] - xs[0])) / (xs[2] - xs[0])
                a1 = (ys[1] - ys[0]) / (xs[1] - xs[0]) - a2 * (xs[0] + xs[1])
                co.append((a2, a1, ys[0] - a1 * xs[0] - a2 * xs[0] ** 2))

            def h(x):
                return min(c[0] * x * x + c[1] * x + c[2] - max(x, Mm) ** 4 / 16 for c, Mm in zip(co, Ms))
            assert h(x0) >= 0
            a, b = mp.mpf(0), x0
            assert h(a) < 0
            for _ in range(160):
                m = (a + b) / 2
                a, b = (a, m) if h(m) >= 0 else (m, b)
            xl = b
            hi = 2 * x0
            while h(hi) >= 0:
                hi *= 2
            a, b = x0, hi
            for _ in range(160):
                m = (a + b) / 2
                a, b = (m, b) if h(m) >= 0 else (a, m)
            xu = a
            eps = mp.mpf(10) ** -9 * (xu - xl)
            self.outside_ok &= bool(h(xl - eps) < 0 and h(xu + eps) < 0)
            self.xl[k], self.xu[k] = float(xl), float(xu)
            A = np.array([[float(c[0]), float(c[1]), float(c[2])] for c in co])
            for deg, store in ((self.DEG, True), (self.DEG + 16, False)):
                t = np.cos(np.pi * (np.arange(deg + 1) + 0.5) / (deg + 1))
                xn = (self.xl[k] + self.xu[k]) / 2 + (self.xu[k] - self.xl[k]) / 2 * t
                D = A[None, :, 0] * xn[:, None] ** 2 + A[None, :, 1] * xn[:, None] + A[None, :, 2]
                assert np.all(D > 0)
                lw = -np.sqrt(D).sum(1) / 24
                w = np.exp(lw - lw.max())
                Iw = C.chebint(C.chebfit(t, w, deg), lbnd=-1)
                Z = C.chebval(1.0, Iw)
                if not store:
                    self.cdf64.append(Iw / Z)
                    continue
                Es = np.repeat(q[maps[cells]][None], len(xn), 0)
                Es[np.broadcast_to(maps[cells][None] == e, Es.shape)] = np.repeat(xn, 2 * len(cells))
                Fv, Vv = F_and_vol(Es.reshape(-1, 5, 5), np.tile(val[cells], (len(xn), 1)), hinges)
                Fv = Fv.reshape(len(xn), len(cells)).sum(1)
                assert np.allclose(Vv.reshape(len(xn), len(cells)).sum(1), np.sqrt(D).sum(1) / 24, rtol=1e-9)
                self.cdf.append(Iw / Z)
                self.fc.append(C.chebfit(t, Fv, deg))
                self.Ex[k] = C.chebval(1.0, C.chebint(C.chebfit(t, w * xn, deg), lbnd=-1)) / Z
                self.Ef[k] = C.chebval(1.0, C.chebint(C.chebfit(t, w * Fv, deg), lbnd=-1)) / Z

    def tmap(self, X):
        return (2 * X - (self.xl + self.xu)) / (self.xu - self.xl)

    def u_of(self, X):          # X: (R,256)
        T = self.tmap(X)
        return np.stack([C.chebval(T[:, k], self.cdf[k]) for k in range(256)], 1)

    def f_of(self, X):
        T = self.tmap(X)
        return np.stack([C.chebval(T[:, k], self.fc[k]) for k in range(256)], 1)

    def draws(self, R, rng):
        out = np.empty((R, 256))
        grid = np.linspace(-1, 1, 513)
        for k in range(256):
            Fg = C.chebval(grid, self.cdf[k]); Fg[0], Fg[-1] = 0.0, 1.0
            Fg = np.maximum.accumulate(Fg)
            u = rng.random(R)
            t = np.interp(u, Fg, grid)
            d = C.chebder(self.cdf[k])
            for _ in range(5):
                t = np.clip(t - (C.chebval(t, self.cdf[k]) - u) / C.chebval(t, d), -1, 1)
            out[:, k] = (self.xl[k] + self.xu[k]) / 2 + (self.xu[k] - self.xl[k]) / 2 * t
        return out


# ------------------------------------------------------------------ published Metropolis

def published_layers(maps):
    """The layer tuples of ch39-regge-lattice-sampler.py: (cells, owners, maps[cells])."""
    groups = [[] for _ in range(15)]
    for s in range(maps.shape[0]):
        for i, j in combinations(range(5), 2):
            e = maps[s, i, j]
            groups[e // 256].append((s, e % 256))
    out = []
    for rows in groups:
        cells, owners = np.array(rows).T
        out.append((cells, owners, maps[cells]))
    return out


def geometry(edges):
    gram = (edges[:, 0, 1:, None] + edges[:, 0, None, 1:] - edges[:, 1:, 1:]) / 2
    determinant = np.linalg.det(gram)
    cutoff = edges.max(axis=(1, 2))**4 / 16
    return gram, determinant, cutoff


def metropolis_once(q, maps, layers, layer, rng, width, control):
    """One update of one layer; the marked lines are verbatim from the sampler's sweep loop."""
    volumes = np.sqrt(geometry(q[maps])[1])/24
    # ---- verbatim from ch39-regge-lattice-sampler.py (control: drop the factor e^delta) ----
    cells, owners, local_map = layers[layer]
    begin = 256 * layer
    block = q[begin:begin+256]
    previous = block.copy()
    delta = rng.uniform(-width, width, 256)
    block[:] = previous * np.exp(delta)
    _, det, cutoff = geometry(q[local_map])
    assert np.isfinite(det).all()
    invalid = np.bincount(owners, det < cutoff, minlength=256) > 0
    proposal = np.sqrt(np.maximum(0, det))/24
    cost = np.bincount(owners, proposal-volumes[cells], minlength=256)
    keep = ~invalid & (np.log(rng.random(256)) < (0 if control else delta)-cost)
    block[~keep] = previous[~keep]
    # ------------------------------------------------------------------------------------
    return keep.mean()


# ------------------------------------------------------------------ statistics

def law_test(name, ex, X, Y, paired):
    """Y must have the exact law.  Paired: Y is one kernel step from exact draws X."""
    R = Y.shape[0]
    fX, fY = ex.f_of(X), ex.f_of(Y)
    if paired:
        stats = [('mean x', (Y - X).mean(1)), ('summed f', (fY - fX).sum(1))]
    else:
        stats = [('mean x', Y.mean(1) - ex.Ex.mean()), ('summed f', fY.sum(1) - ex.Ef.sum())]
    zs = []
    for label, d in stats:
        m, s = d.mean(), d.std(ddof=1) / np.sqrt(R)
        zs.append(m / s)
        report(abs(m / s) < 4.5, f'{name}: {label} drift {m:+.3e} +- {s:.2e}, z = {m / s:+.2f} (|z| < 4.5)')
    U = ex.u_of(Y).ravel()
    cnt = np.histogram(U, bins=np.linspace(0, 1, 21))[0]
    e = U.size / 20
    chi2 = float(((cnt - e) ** 2 / e).sum())
    tail = int(((U < 1e-3) | (U > 1 - 1e-3)).sum())
    report(chi2 < 50, f'{name}: probability-integral transform, chi2 = {chi2:.1f} on 19 dof (< 50); '
                      f'{tail} values in the outer 0.1% tails, expected {2e-3 * U.size:.0f}')
    return zs, chi2


# ------------------------------------------------------------------ modes

def checks(control, R):
    t0 = time.time()
    sites, maps, val, hinges, count = build()
    vals = np.array(list(count.values()))
    report(maps.shape == (6144, 5, 5) and len(count) == 12800 and (vals == 4).sum() == 7680
           and (vals == 6).sum() == 5120, '6144 four-simplices, 12800 hinges: 7680 of valence 4, 5120 of valence 6')
    masks = (maps[:, [0, 0, 0, 0, 1, 1, 1, 2, 2, 3], [1, 2, 3, 4, 2, 3, 4, 3, 4, 4]] // 256)
    report(all(len(set(r)) == 10 for r in masks.tolist()), 'each four-simplex has ten edges in ten distinct layers')
    pub = {'equilateral': (-20.281, -20.280), 'positive': (2.23, 2.231), 'negative': (-153.826, -153.825)}
    for name, (lo, hi) in pub.items():
        q = profile(sites, name)
        T1, _ = T_of(q, maps, val, hinges)
        T2 = T_published_formula(q, maps)
        report(lo < T1 < hi and abs(T1 - T2) < 1e-9, f'profile {name}: T = {T1:.10f} (projection) vs '
                                                     f'{T2:.10f} (inverse Gram), published bounds ({lo}, {hi})')
    # environment: heat-bath sweeps from the equilateral profile
    q = profile(sites, 'equilateral')
    q[:N_EDGES] *= np.sqrt(K_RADIAL / T_of(q, maps, val, hinges)[1])
    hb = HeatBath(q, maps, 20261224)
    for _ in range(40):
        hb.sweep()
    env = hb.q.copy()
    T_env, V_env = T_of(env, maps, val, hinges)
    report(-33 < T_env < -26, f'environment after 40 heat-bath sweeps: T = {T_env:.4f}, V = {V_env:.2f}')
    layers = published_layers(maps)
    rng = np.random.Generator(np.random.PCG64(4242))
    for mask in (3, 15):
        ts = time.time()
        ex = ExactLayer(env, maps, val, hinges, mask)
        dev = max(np.abs(C.chebval(np.linspace(-1, 1, 101), a) - C.chebval(np.linspace(-1, 1, 101), b)).max()
                  for a, b in zip(ex.cdf, ex.cdf64))
        report(ex.outside_ok and dev < 1e-9, f'mask {mask}: exact laws of 256 edges; relative distance 1e-9 '
               f'outside each interval infeasible; degree 48 vs 64 CDF difference {dev:.1e}')
        # Metropolis, one step from exact draws
        X = ex.draws(R, rng)
        Y = np.empty_like(X)
        qq = env.copy()
        acc = 0.0
        for r in range(R):
            qq[ex.edges] = X[r]
            acc += metropolis_once(qq, maps, layers, mask - 1, rng, 0.2, control)
            Y[r] = qq[ex.edges]
        tag = 'Metropolis without e^delta' if control else 'Metropolis'
        print(f'       {tag}, mask {mask}: {R} replicas, acceptance {acc / R:.4f}', flush=True)
        law_test(f'{tag}, mask {mask}', ex, X, Y, paired=True)
        # heat bath: independent draws from the frozen environment
        hb.q = env.copy()
        L = hb.layers[mask - 1]
        hb.accept_all = control
        Yh = hb.draw(hb.conditional(L), R)
        hb.accept_all = False
        law_test(('heat bath without acceptance' if control else 'heat bath') + f', mask {mask}',
                 ex, X, Yh, paired=False)
        print(f'       mask {mask} done in {time.time() - ts:.0f} s', flush=True)
    print(f'total {time.time() - t0:.0f} s')
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
    sys.exit(1 if FAILS else 0)


def chain(tag, seed, seconds, outdir):
    sites, maps, val, hinges, _ = build()
    state, log = os.path.join(outdir, tag + '.npz'), os.path.join(outdir, tag + '.csv')
    if os.path.exists(state):
        z = np.load(state, allow_pickle=True)
        hb = HeatBath(z['q'], maps, seed)
        hb.rng.bit_generator.state = z['rng'].item()
        sweep = int(z['sweep'])
    else:
        q = profile(sites, 'equilateral')
        q[:N_EDGES] *= np.sqrt(K_RADIAL / T_of(q, maps, val, hinges)[1])
        hb = HeatBath(q, maps, seed)
        sweep = 0
        with open(log, 'w') as fh:
            fh.write('sweep,T,volume,vpre\n')
    t0 = time.time()
    with open(log, 'a') as fh:
        while time.time() - t0 < seconds:
            vpre = hb.sweep()
            sweep += 1
            T, V = T_of(hb.q, maps, val, hinges)
            fh.write(f'{sweep},{T:.11g},{V:.11g},{vpre:.11g}\n')
    np.savez(state, q=hb.q, rng=np.array(hb.rng.bit_generator.state, dtype=object), sweep=sweep)
    print(tag, 'sweeps', sweep)


def blocking_se(x):
    best, b = 0.0, 1
    while len(x) // b >= 32:
        m = len(x) // b
        best = max(best, x[:m * b].reshape(m, b).mean(1).std(ddof=1) / np.sqrt(m))
        b *= 2
    return best


def summary(burn, files):
    rows = []
    for f in files:
        d = np.genfromtxt(f, delimiter=',', names=True)
        T = d['T'][d['sweep'] > burn]
        rows.append((T.mean(), blocking_se(T), (T ** 3).mean(), blocking_se(T ** 3), len(T)))
        print(f'{f}: n = {len(T)}, E T = {T.mean():.4f} +- {rows[-1][1]:.4f}, '
              f'E T^3 = {rows[-1][2]:.1f} +- {rows[-1][3]:.1f}, Var T = {T.var():.3f}')
    m = np.array(rows)
    w = 1 / m[:, 1] ** 2
    print(f'inverse-variance pool: E T = {(w * m[:, 0]).sum() / w.sum():.4f} +- {w.sum() ** -0.5:.4f}')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'chain':
        chain(a[1], int(a[2]), float(a[3]), a[4])
    elif a and a[0] == 'summary':
        summary(int(a[1]), a[2:])
    else:
        R = int(a[a.index('--replicas') + 1]) if '--replicas' in a else 6000
        checks('--control' in a, R)
