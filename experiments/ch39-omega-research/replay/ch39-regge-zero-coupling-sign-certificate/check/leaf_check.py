"""Checks leaves of the certificate tree against densities computed by pair_ratio.py.

A record has 48 doubles: lo[10] hi[10] a g[10] c[10] sp sigma mode phi logN mass slack.
On the box lo <= p <= hi (p = q/q_PQ) and for s = q_PQ > 0 the program claims
    s^14 N_A N_B |L|^3/Lt^4 exp(-s^2 sqrt D + 24 lam s F)  <=  E / |L|      (mode 0, link uniform on its interval L)
    with  log E = logN + 14 log s - sigma s^2 + 24 lam s (a + sum_k g_k (p_k - c_k)),
and that `mass` is at least the integral of E over s and the eight remaining squared edges.
"""
import numpy as np
import pair_ratio as pr

E9 = [6, 9, 0, 3, 4, 7, 2, 8, 1]


def run(path, lam, seed, rounds, shift=0.0):
    L = np.fromfile(path).reshape(-1, 48)
    rng = np.random.default_rng(seed)
    lo, hi, a, g, c = L[:, :10], L[:, 10:20], L[:, 20], L[:, 21:31], L[:, 31:41]
    sp, sig, mode, phi, lN, mass, _ = [L[:, 41 + k] for k in range(7)]
    w = hi - lo
    act = np.ones((len(L), 10))
    act[:, 5] = 0
    act[:, 1] = mode
    st = dict(leaves=len(L), points=0, bad=0, badF=0, best=-np.inf)
    for _ in range(rounds):
        u = rng.random((len(L), 10))
        u = np.where(rng.random(u.shape) < .3, np.round(u), u)      # many points on faces and corners
        p = lo + u * w
        p[:, 5] = 1
        s = np.abs(np.sqrt(7 / sp) + 1.5 * rng.standard_normal(len(L))) + 1e-3
        D, F = pr.regge(p)
        lin = a + (g * act * (p - c)).sum(1)
        st['badF'] += int((F[D > 0] > lin[D > 0] - shift).sum())
        y = pr.logw0(s[:, None] * p, lam) + 9 * np.log(s)
        i = np.where(np.isfinite(y))[0]
        q = p[i]
        T = pr.Tri(q[:, 5], q[:, 6], q[:, 9])
        A, B = pr.plane(T, q[:, 0], q[:, 2], q[:, 3]), pr.plane(T, q[:, 4], q[:, 7], q[:, 8])
        ln = pr.Link(T, A, B, np.delete(q, 1, 1).max(1)).len
        e = lN[i] + 14 * np.log(s[i]) - sig[i] * s[i] ** 2 + 24 * lam * s[i] * lin[i] + np.where(mode[i] > 0, np.log(phi[i] / w[i, 1]), -np.log(ln)) - shift
        d = y[i] - e
        st['points'] += len(d)
        st['bad'] += int((d > 0).sum())
        st['best'] = max(st['best'], float(d.max()))
    x, wx = np.polynomial.legendre.leggauss(200)
    rat = []
    for k in rng.choice(len(L), min(300, len(L)), replace=False):
        top = np.sqrt(60 / sp[k])
        S, W = top * (x + 1) / 2, wx * top / 2
        f = lN[k] + 14 * np.log(S) - S * S * sig[k] + 24 * lam * S * a[k] + np.log(w[k, E9[:8]]).sum()
        for e in E9:
            if act[k, e]:
                z = np.abs(12 * lam * S * g[k, e] * w[k, e])
                f = f + np.log(np.sinh(z) / z)
        if mode[k] > 0:
            f = f + np.log(phi[k])
        m = f.max()
        rat.append(np.log(mass[k]) - m - np.log((W * np.exp(f - m)).sum()))
    st['mass'] = float(min(rat))
    return st


if __name__ == '__main__':
    print(run('leaves.f64', 1.5, 1, 30))
