"""Part T of the recheck: theorem 13 (explicit estimate when the relation
block is commensurable) tested end to end on toy ordinate sets.

A toy set is F0 = {g, (num/den) g} (an exact relation), two actual ordinates
below X (the set F'), and every actual ordinate above X up to gamma_1500.
Theorem 13 holds for any such set: its proof uses only the relation structure of
F = F0 + F' and the moment bounds.  Three relations are tested: 3g, 5g/3, 2g.

Imported by run_check.py; also runs alone.  Uses python-flint (zero isolation),
numpy, scipy (linear programming) and mpmath (30-digit recomputation).
"""
import itertools
import math

import mpmath as mp
import numpy as np
from flint import acb, ctx
from scipy.optimize import linprog

ctx.prec = 128
M2, M4 = 247, 73653


def zeros(n):
    return [z.imag for z in acb.zeta_zeros(1, n)]


class Toy:
    def __init__(self, Zf, num, den, extras, eta, K, Q):
        g = Zf[0]
        self.g, self.eta, self.K, self.Q = g, eta, K, Q
        self.omega = g / den
        self.n0 = [den, num]
        self.F0 = [n * self.omega for n in self.n0]
        self.L = M4 - g**4
        self.a = K / (K + 1)
        self.theta = 1.0 / K
        a, th = self.a, self.theta
        self.lam = math.sqrt((1 + th) * eta / (4 * a * self.L))
        lam = self.lam
        self.M = 1 / (4 * lam) + lam * g**4
        self.alpha = (self.M + g * g) / 2
        self.beta = (self.M - g * g) / 2
        self.X = math.sqrt((1 + (1 / a - 1) / 2) / lam)
        self.Fp = np.array(extras)
        assert max(self.F0) < self.X and max(extras) < self.X and min(extras) > max(self.F0)
        high = Zf[Zf > self.X]
        self.G = np.sort(np.concatenate([self.F0, extras, high]))
        self.npr = len(self.Fp)
        self.phi = np.arccos(np.clip((np.minimum(self.Fp**2, self.M) - self.alpha) / self.beta, -1, 1))
        self.B = [x * x - g * g for x in self.F0]
        self.Btot = sum(self.B)
        self.cond = self.beta * (1 - a) >= 2 * a * self.Btot
        self.t = [-a * b / self.beta for b in self.B]
        r = np.arange(Q)
        nu = np.full(Q, (1 - a) / Q)
        nu[0] += a
        for tn, n in zip(self.t, self.n0):
            nu += 2 / Q * tn * np.cos(2 * math.pi * r * n / Q)
        self.nu = nu

    def eps_prime(self):
        K, om = self.K, self.omega
        best = np.inf
        for m in itertools.product(range(-(K + 1), K + 2), repeat=self.npr):
            if not any(m):
                continue
            v = float(np.dot(m, self.Fp)) / om
            best = min(best, abs(v - round(v)) * om)
        return best - 1e-9

    def setup_grid(self, epsp, N0=None):
        K, Q = self.K, self.Q
        s = K + 1
        self.h = 2 * math.pi / (Q * self.omega)
        if N0 is None:
            N0 = int(math.ceil(3 * s**self.npr * self.omega / (2 * self.theta * self.eta * epsp)))
        self.N0 = N0
        self.N = Q * N0
        self.T = self.N * self.h
        self.epsstar = s**self.npr * self.omega / (2 * N0 * epsp)
        ms = np.array(list(itertools.product(range(-K, K + 1), repeat=self.npr)), dtype=float)
        self.ms = ms
        self.freq = ms @ self.Fp
        kc = np.prod(1 - np.abs(ms) / (K + 1), axis=1)
        self.q = kc * np.exp(-1j * (ms @ (self.phi + math.pi)))
        self._E0 = self.class_sums(0.0)[0]

    def class_sums(self, probe):
        """For each residue r and sign, sum over j = r (mod Q), 1 <= j <= N, of e^{i j h (freq_m +- probe)}."""
        Q, N0, h, om = self.Q, self.N0, self.h, self.omega
        rt = np.array([Q] + list(range(1, Q)), dtype=float)
        out = []
        for sg in (1.0, -1.0):
            th = self.freq + sg * probe
            u = th / om
            fr = u - np.round(u)
            res = np.abs(fr) < 1e-9
            num = np.exp(2j * math.pi * np.mod(N0 * u, 1.0)) - 1
            den = np.exp(2j * math.pi * fr) - 1
            Gs = np.where(res, complex(N0), num / np.where(res, 1, den))
            out.append(np.exp(1j * h * np.outer(th, rt)) * Gs[:, None])
        return out

    def W(self, probe, nu=None):
        nu = self.nu if nu is None else nu
        Ep, Em = self.class_sums(probe)
        ratio = (self.q[:, None] * (Ep + Em) / 2).sum(0).real / (self.q[:, None] * self._E0).sum(0).real
        return -(nu * ratio).sum()


def lp_worst(G, wvec, lamL2, noise):
    Aub = np.vstack([G**2, G**4])
    bub = np.array([M2, M4], dtype=float)
    Aeq = np.ones((1, len(G)))
    r1 = linprog(-wvec, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0], bounds=(0, None), method="highs")
    r2 = linprog(wvec, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0], bounds=(0, None), method="highs")
    ok = r1.status == 0 and r2.status == 0
    return ok, max(abs(-r1.fun - lamL2), abs(r2.fun - lamL2)) + noise


def run(report, Z=None):
    if Z is None:
        Z = zeros(1500)
    Zf = np.array([float(z.mid()) for z in Z])
    extras = [Zf[29], Zf[89]]
    eta, K = 2e-5, 2
    for name, num, den, Q in [("3g", 3, 1, 7), ("5g/3", 5, 3, 11), ("2g", 2, 1, 5)]:
        toy = Toy(Zf, num, den, extras, eta, K, Q)
        epsp = toy.eps_prime()
        toy.setup_grid(epsp)
        G = toy.G
        Ws = np.array([toy.W(x) for x in G])
        P = toy.alpha + toy.beta / toy.a * Ws
        w = G**2 - P
        Estar = toy.beta / toy.a * toy.theta * eta
        band = bool(np.all(w >= -Estar) and np.all(w <= toy.lam * (G**4 - toy.g**4) + Estar))
        es = toy.epsstar
        iF0 = [int(np.argmin(np.abs(G - x))) for x in toy.F0]
        iFp = [int(np.argmin(np.abs(G - x))) for x in toy.Fp]
        okF0 = all(abs(Ws[i] + toy.a * (1 - b / toy.beta)) <= 1e-9 for i, b in zip(iF0, toy.B))
        okFp = all(abs(Ws[i] - toy.a * math.cos(ph)) <= 3 * es for i, ph in zip(iFp, toy.phi))
        oknu = toy.cond and toy.nu.min() >= 0 and abs(toy.nu.sum() - 1) < 1e-12
        okl, worst = lp_worst(G, w, toy.lam * toy.L / 2, toy.beta / toy.a * eta)
        bound = 0.5 * math.sqrt((1 + toy.theta) / toy.a) * math.sqrt(toy.L * eta)
        report(band and okF0 and okFp and oknu and okl and worst <= bound,
               "T1[%s] theorem 13 end to end (eta=%g, Fejer K=%d, Q=%d, X=%.1f, F'=gamma_30,gamma_90, eps'>=%.4g, "
               "N0=%.3g, T=%.3g, eps*=%.2e): residue weights nu >= 0 with sum 1 and beta(1-a) >= 2a B_tot; "
               "W = -a(1-B/beta) on F0 to 1e-9, |W - a cos phi| <= 3 eps* on F', band on all %d toy points; "
               "LP worst error %.4f <= bound %.4f"
               % (name, eta, K, Q, toy.X, epsp, toy.N0, toy.T, es, len(G), worst, bound))
        # control A: residue weights without the Fourier correction
        nuA = np.full(Q, (1 - toy.a) / Q)
        nuA[0] += toy.a
        i1 = iF0[1]
        PA = toy.alpha + toy.beta / toy.a * toy.W(G[i1], nuA)
        errA = abs(G[i1]**2 - PA - toy.lam * toy.L / 2)
        report(errA > 100 * bound,
               "T2[%s] control: residue weights a delta_0 + (1-a)/Q without the Fourier correction give P(%.3f) = %.1f, "
               "so the estimate at the point law there errs by %.1f > bound" % (name, G[i1], PA, errA))
        # control B: all weight on residue 0
        nuB = np.zeros(Q)
        nuB[0] = 1.0
        PB = toy.alpha + toy.beta / toy.a * toy.W(G[iF0[0]], nuB)
        errB = abs(G[iF0[0]]**2 - PB - toy.lam * toy.L / 2)
        report(errB > 10 * bound,
               "T3[%s] control: all weight on residue 0 gives W(g) = -1, the estimate at the point law on g errs by %.2f > bound"
               % (name, errB))
        if name == "3g":
            # T4: closed forms against direct summation (N0 = 3000) and 30-digit mpmath at the full N0
            N0full = toy.N0
            toy.setup_grid(epsp, N0=3000)
            jj = np.arange(1, toy.N + 1)
            t = jj * toy.h
            Qm = np.ones_like(t)
            for gm, ph in zip(toy.Fp, toy.phi):
                Qm *= 1 + sum(2 * (1 - m / (K + 1)) * np.cos(m * (t * gm - ph - math.pi)) for m in range(1, K + 1))
            r = jj % Q
            worstd = 0.0
            for x in list(toy.F0) + list(toy.Fp) + [G[200], G[900]]:
                Wc = toy.W(x)
                Wd = -sum(toy.nu[k] * (Qm[r == k] * np.cos(t[r == k] * x)).sum() / Qm[r == k].sum() for k in range(Q))
                worstd = max(worstd, abs(Wd - Wc))
            okd = worstd < 1e-9
            toy.setup_grid(epsp, N0=N0full)
            mp.mp.dps = 30
            q = [mp.mpc(v) for v in toy.q]
            fr = [mp.mpf(v) for v in toy.freq]
            om, h, N0 = mp.mpf(toy.omega), mp.mpf(toy.h), toy.N0

            def gsum(th, rtil):
                u = th / om
                fu = u - mp.nint(u)
                if abs(fu) < mp.mpf(10)**-12:
                    return mp.expj(rtil * h * th) * N0
                return mp.expj(rtil * h * th) * (mp.expj(2 * mp.pi * N0 * u) - 1) / (mp.expj(2 * mp.pi * fu) - 1)
            dW = 0.0
            mpW = []
            for x in toy.F0:
                xm = mp.mpf(x)
                tot = mp.mpf(0)
                for rr in range(Q):
                    rtil = Q if rr == 0 else rr
                    numr = sum(qq * (gsum(f + xm, rtil) + gsum(f - xm, rtil)) / 2 for qq, f in zip(q, fr))
                    denr = sum(qq * gsum(f, rtil) for qq, f in zip(q, fr))
                    tot += mp.mpf(toy.nu[rr]) * (numr / denr).real
                mpW.append(-tot)
                dW = max(dW, abs(float(-tot) - toy.W(x)))
            target = [-toy.a * (1 - b / toy.beta) for b in toy.B]
            okm = dW < 1e-8 and all(abs(float(v) - tg) < 1e-9 for v, tg in zip(mpW, target))
            report(okd and okm,
                   "T4[3g] closed forms: direct summation over all j (N0 = 3000) agrees to %.1e at six probes; 30-digit mpmath "
                   "recomputation of W(g), W(3g) at N0 = %d agrees with float to %.1e and with -a(1-B/beta) (%s, %s)"
                   % (worstd, toy.N0, dW, mp.nstr(mpW[0], 12), mp.nstr(mpW[1], 12)))
            # T5: theorem 9's product kernel over all of F (relation inside), limit N -> infinity
            Fall = np.array(sorted(list(toy.F0) + list(toy.Fp)))
            phall = np.arccos(np.clip((np.minimum(Fall**2, toy.M) - toy.alpha) / toy.beta, -1, 1))
            msa = np.array(list(itertools.product(range(-K, K + 1), repeat=len(Fall))), dtype=float)
            qa = np.prod(1 - np.abs(msa) / (K + 1), axis=1) * np.exp(-1j * (msa @ phall))
            fa = msa @ Fall
            tol = 1e-9
            den9 = qa[np.abs(fa) < tol].sum().real
            dev = []
            for x, ph in zip(Fall, phall):
                num9 = 0.5 * (qa[np.abs(fa + x) < tol].sum() + qa[np.abs(fa - x) < tol].sum()).real
                dev.append(abs(num9 / den9 - toy.a * math.cos(ph)))
            report(max(dev) > 0.05,
                   "T5[3g] control: theorem 9's nonnegative product kernel over all of F (the relation 3g - 3*g = 0 inside) "
                   "has limiting kernel averages off the targets a cos phi by up to %.3f on F0 (allowed: theta*eta = %.0e)"
                   % (max(dev), toy.theta * eta))


def run14(report, Z=None):
    """Theorem 14 (general finite rank) on a d = 2 toy: F0 = {g, y, g + y}, y = gamma_2, F' = {gamma_30, gamma_90}."""
    if Z is None:
        Z = zeros(1500)
    mp.mp.dps = 30
    g, y = mp.mpf(Z[0].mid().str(30, radius=False)), mp.mpf(Z[1].mid().str(30, radius=False))
    xs = [mp.mpf(Z[29].mid().str(30, radius=False)), mp.mpf(Z[89].mid().str(30, radius=False))]
    Om = [g, y]
    ns = [(1, 0), (0, 1), (1, 1)]
    F0 = [n[0] * g + n[1] * y for n in ns]
    eta, K = mp.mpf(2) * mp.mpf(10)**-5, 1
    a, th, s = mp.mpf(K) / (K + 1), mp.mpf(1) / K, K + 1
    L = M4 - g**4
    lam = mp.sqrt((1 + th) * eta / (4 * a * L))
    M = 1 / (4 * lam) + lam * g**4
    alpha, beta = (M + g * g) / 2, (M - g * g) / 2
    X = mp.sqrt((1 + (1 / a - 1) / 2) / lam)
    assert max(xs) < X and min(xs) > max(F0)
    B = [x * x - g * g for x in F0]
    kp = lambda m, Kp: max(mp.mpf(0), 1 - mp.mpf(abs(m)) / (Kp + 1))
    Kp = 1
    while 2 * a * (sum(1 - kp(n[0], Kp) * kp(n[1], Kp) for n in ns) + sum(B) / beta) > 1 - a:
        Kp += 1
    t = [a * (1 - b / beta) - a * kp(n[0], Kp) * kp(n[1], Kp) for n, b in zip(ns, B)]
    nu_min_bound = (1 - a) - 2 * sum(abs(v) for v in t)
    # epsilon'' and the frequency range
    lmax, mmax = Kp + 2, K + 1
    xf = [float(v) for v in xs]
    gf, yf = float(g), float(y)
    L1 = np.arange(-lmax, lmax + 1)
    best = np.inf
    for m in itertools.product(range(-mmax, mmax + 1), repeat=2):
        base = m[0] * xf[0] + m[1] * xf[1]
        vals = np.abs(base + L1[:, None] * gf + L1[None, :] * yf)
        if not any(m):
            vals[lmax, lmax] = np.inf
        best = min(best, float(vals.min()))
    epsdd = best - 1e-9
    Phimax = lmax * (gf + yf) + mmax * (xf[0] + xf[1])
    h = mp.pi / mp.mpf(Phimax)
    sigma = (a * (Kp + 1)**2 + 1) * s**2
    T = 3 * mp.pi * sigma / (th * eta * mp.mpf(epsdd))
    N = int(mp.ceil(T / h))
    T = N * h
    epsstar = mp.pi * sigma / (T * mp.mpf(epsdd))
    phis = [mp.acos((min(x * x, M) - alpha) / beta) for x in xs]
    # Fourier coefficients of nu (base) and of the F' kernel
    nu_c = {}
    for l1 in range(-Kp, Kp + 1):
        for l2 in range(-Kp, Kp + 1):
            nu_c[(l1, l2)] = a * kp(l1, Kp) * kp(l2, Kp)
    nu_c[(0, 0)] += 1 - a
    for n, tn in zip(ns, t):
        for sg in (1, -1):
            key = (sg * n[0], sg * n[1])
            nu_c[key] = nu_c.get(key, 0) + tn
    q_c = {}
    for m1 in range(-K, K + 1):
        for m2 in range(-K, K + 1):
            q_c[(m1, m2)] = kp(m1, K) * kp(m2, K) * mp.expj(-(m1 * (phis[0] + mp.pi) + m2 * (phis[1] + mp.pi)))
    modes = [(l, m, cl * cm) for l, cl in nu_c.items() for m, cm in q_c.items()]
    freqs = [(l[0] * g + l[1] * y + m[0] * xs[0] + m[1] * xs[1], c) for l, m, c in modes]

    def G(theta):
        z = mp.expj(h * theta)
        if abs(z - 1) < mp.mpf(10)**-25:
            return mp.mpf(N)
        return z * (mp.expj(N * h * theta) - 1) / (z - 1)
    den = sum(c * G(f) for f, c in freqs)

    def W(x):
        return -(sum(c * (G(f + x) + G(f - x)) / 2 for f, c in freqs) / den).real
    WF0 = [W(x) for x in F0]
    WFp = [W(x) for x in xs]
    tgt0 = [-a * (1 - b / beta) for b in B]
    tgtp = [a * mp.cos(p) for p in phis]
    e0 = max(abs(u - v) for u, v in zip(WF0, tgt0))
    ep = max(abs(u - v) for u, v in zip(WFp, tgtp))
    # nu >= 0 on a grid (independent of the bound) and zero-mode identity by FFT
    grid = np.linspace(0, 2 * np.pi, 257)[:-1]
    P1, P2 = np.meshgrid(grid, grid, indexing="ij")
    kap = lambda x: np.abs(sum(np.exp(1j * r * x) for r in range(Kp + 1)))**2 / (Kp + 1)
    nug = float(a) * kap(P1) * kap(P2) + float(1 - a) + sum(2 * float(tn) * np.cos(n[0] * P1 + n[1] * P2) for n, tn in zip(ns, t))
    nuhat = [float(np.mean(nug * np.cos(n[0] * P1 + n[1] * P2))) for n in ns]
    okhat = all(abs(v - float(tg)) < 1e-12 for v, tg in zip(nuhat, [-u for u in tgt0]))
    # worst error: F points exact (computed P), high ordinates with adversarial W = -1 / +1
    Zall = np.array([float(z.mid()) for z in Z])
    Gall = np.unique(np.round(np.concatenate([[float(v) for v in F0], xf, Zall[Zall > float(X)]]), 9))
    Pf = {}
    for v, wv in zip(F0 + xs, WF0 + WFp):
        Pf[round(float(v), 9)] = float(alpha + beta / a * wv)
    hi_lo = np.array([Pf.get(round(v, 9), float(alpha - beta / a)) for v in Gall])
    hi_hi = np.array([Pf.get(round(v, 9), float(alpha + beta / a)) for v in Gall])
    lamL2 = float(lam * L / 2)
    okl1, w1 = lp_worst(Gall, Gall**2 - hi_lo, lamL2, 0.0)
    okl2, w2 = lp_worst(Gall, Gall**2 - hi_hi, lamL2, 0.0)
    worst = max(w1, w2) + float(beta / a * eta)
    bound = float(mp.sqrt((1 + th) / a) * mp.sqrt(L * eta) / 2)
    ok = (nu_min_bound >= 0 and float(nug.min()) >= 0 and okhat and e0 <= 3 * epsstar and ep <= 3 * epsstar
          and 3 * epsstar <= th * eta and okl1 and okl2 and worst <= bound)
    report(ok, "T6 theorem 14 end to end, d = 2 (F0 = g, gamma_2, g+gamma_2; F' = gamma_30, gamma_90; eta=2e-5, Fejer K=1, "
               "base Fejer K'=%d, eps''>=%.3g, h=%.3g, N=%.3g, T=%.3g): nu >= 0 (bound %.3f, grid min %.3f), FFT zero modes "
               "= a(1-B/beta), |W - target| = %.1e on F0 and %.1e on F' <= 3 eps* = %.1e (30-digit closed forms, %d modes); "
               "worst error with adversarial W on high ordinates %.4f <= bound %.4f"
               % (Kp, epsdd, float(h), N, float(T), float(nu_min_bound), float(nug.min()), float(e0), float(ep),
                  float(3 * epsstar), len(freqs), worst, bound))
    # control: same weights without the correction terms t (nu = a kappa' x kappa' + 1 - a)
    nu_c0 = {}
    for l1 in range(-Kp, Kp + 1):
        for l2 in range(-Kp, Kp + 1):
            nu_c0[(l1, l2)] = a * kp(l1, Kp) * kp(l2, Kp)
    nu_c0[(0, 0)] += 1 - a
    W0 = -sum(nu_c0.get(n, 0) for n in [ns[2]])  # zero-mode limit of W at g + y
    err0 = abs(F0[2]**2 - (alpha + beta / a * W0) - lam * L / 2)
    report(err0 > 100 * bound,
           "T7 control: without the correction terms the limit W(g+gamma_2) = -a k'_1^2 = %s gives an error %s at the point law"
           % (mp.nstr(W0, 6), mp.nstr(err0, 6)))


if __name__ == "__main__":
    fails = []

    def report(ok, msg):
        print(("[ok] " if ok else "[FAIL] ") + msg, flush=True)
        if not ok:
            fails.append(msg)
    run(report)
    run14(report)
    print("RESULT: as stated" if not fails else "RESULT: FAILED")
