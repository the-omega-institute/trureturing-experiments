"""Part S of the recheck: odd-sum relations (theorem 15), the sign-pattern
criterion (proposition 16) and the constants S_p, C_p by two methods.

Imported by run_check.py; also runs alone.  Uses mpmath, numpy, scipy, sympy.
"""
import itertools
import math

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

mp.mp.dps = 40


def run(report):
    rng = np.random.default_rng(153)

    # S1 lemma 15b: max of sum cos(phi_i) given sum phi_i = s (mod 2 pi)
    worst = 0.0
    for p in (3, 5, 7):
        for _ in range(12):
            s = rng.uniform(-math.pi, math.pi)
            target = p * max(math.cos((s + 2 * math.pi * k) / p) for k in range(-p, p + 1))
            best = -1e9
            for _ in range(40):
                x0 = rng.uniform(-math.pi, math.pi, p - 1)
                f = lambda x: -(np.cos(x).sum() + math.cos(s - x.sum()))
                r = minimize(f, x0, method="BFGS")
                best = max(best, -r.fun)
            worst = max(worst, best - target)
    report(worst < 1e-9,
           "S1 lemma 15b (float, p = 3,5,7, 12 random s, 40 starts each): max sum cos phi_i over sum phi_i = s "
           "never exceeds p max_k cos((s+2 pi k)/p); largest excess %.1e" % worst)

    # S_p by two methods
    def Sp_mp(p):
        f = lambda u: mp.cos(p * u) - mp.cos(u)
        df = lambda u: -p * mp.sin(p * u) + mp.sin(u)
        best = max(abs(f(mp.mpf(0))), abs(f(mp.pi)))
        grid = [mp.pi * i / (40 * p) for i in range(40 * p + 1)]
        for a, b in zip(grid[:-1], grid[1:]):
            if df(a) * df(b) < 0:
                r = mp.findroot(df, (a, b), solver="anderson")
                best = max(best, abs(f(r)))
        return best

    def Sp_cheb(p):
        x = sp.symbols("x")
        P = sp.chebyshevt(p, x) - x
        crit = [r for r in sp.Poly(sp.diff(P, x), x).nroots(n=45) if abs(sp.im(r)) < 1e-30 and abs(sp.re(r)) <= 1]
        vals = [abs(P.subs(x, sp.re(r))) for r in crit] + [abs(P.subs(x, 1)), abs(P.subs(x, -1))]
        return mp.mpf(str(sp.N(max(vals), 45)))

    ok, rows = True, []
    for p in (3, 5, 7, 9, 11):
        a1, a2 = Sp_mp(p), Sp_cheb(p)
        Cp = (1 - mp.mpf(1) / p**2) * mp.sqrt(2 / a1) / 2
        ok &= abs(a1 - a2) < mp.mpf(10)**-30 and a1 < 2 * (1 - mp.mpf(1) / p**2)**2
        rows.append("%d: S=%s C=%s" % (p, mp.nstr(a1, 12), mp.nstr(Cp, 12)))
    Jstar = 2 * mp.mpf(3)**(mp.mpf(-5) / 4)
    C3 = (1 - mp.mpf(1) / 9) * mp.sqrt(2 / Sp_mp(3)) / 2
    ok &= abs(Sp_mp(3) - 8 / (3 * mp.sqrt(3))) < mp.mpf(10)**-35 and abs(C3 - Jstar) < mp.mpf(10)**-35
    report(ok, "S2 S_p two ways (mpmath root finding on cos pu - cos u; sympy roots of d/dx (T_p(x)-x)) agree to 1e-30, "
               "S_p < 2(1-1/p^2)^2, S_3 = 8/(3 sqrt 3), C_3 = J*: " + "; ".join(rows))

    # S3 lemma 15a: sup over T^p of |cos(sum) - mean cos| equals S_p (diagonal)
    ok, info = True, []
    for p in (3, 5):
        Sp = float(Sp_mp(p))
        best = 0.0
        for _ in range(60):
            x0 = rng.uniform(-math.pi, math.pi, p)
            for sgn in (1, -1):
                f = lambda x: -sgn * (math.cos(x.sum()) - np.cos(x).mean())
                r = minimize(f, x0, method="BFGS")
                best = max(best, -r.fun)
        X = rng.uniform(-math.pi, math.pi, (200000, p))
        mc = np.max(np.abs(np.cos(X.sum(1)) - np.cos(X).mean(1)))
        ok &= best <= Sp + 1e-9 and best >= Sp - 1e-7 and mc <= Sp + 1e-12
        info.append("p=%d: local max %.10f, Monte Carlo max %.6f, S_p %.10f" % (p, best, mc, Sp))
    report(ok, "S3 lemma 15a (float): sup over T^p of |cos(phi_1+..+phi_p) - mean cos phi_i| = S_p, attained on the diagonal; "
               + "; ".join(info))

    # S4 control: even p gives sup 2 (no cancellation): all phi_i = pi
    ok = all(abs(math.cos(p * math.pi) - math.cos(math.pi) - 2) < 1e-12 for p in (2, 4, 6))
    report(ok, "S4 control: for even p the point phi_i = pi gives cos(sum) - mean cos = 2, so the bound S_p < 2 fails")

    # S5 sign patterns (proposition 16)
    def covered(ns):
        k = len(ns)
        d = len(ns[0])
        pats = set()
        for th in itertools.product((0, 1), repeat=d):
            pats.add(tuple((-1)**(sum(n[i] * th[i] for i in range(d)) % 2) for n in ns))
        allp = set(itertools.product((1, -1), repeat=k))
        miss = [e for e in allp if e not in pats and tuple(-x for x in e) not in pats]
        return miss
    m_ab = covered([(1, 0), (0, 1), (1, 1)])
    m_2ab = covered([(1, 0), (0, 1), (2, 1)])
    m_21 = covered([(1,), (2,)])
    m_31 = covered([(1,), (3,)])
    m_abcd = covered([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)])
    report(not m_ab and not m_21 and m_2ab and m_31 and m_abcd,
           "S5 sign patterns on {0,pi}-points of the orbit closure (exact): c=a+b and 2:1 cover all patterns up to sign; "
           "c=2a+b misses %s, 3:1 misses %s, c=a+b+d misses %s" % (m_2ab, m_31, m_abcd))

    # S6 theorem 15, unscaled: a hypothetical exact configuration c = 2 a + b at height 3000
    g = mp.mpf("14.134725141734693790457251983562")
    M4 = mp.mpf(73653)
    L = M4 - g**4
    a_, b_ = mp.mpf(1000), mp.mpf(1000) + mp.mpf("0.37")
    c_ = 2 * a_ + b_
    cc = L / (c_**4 - g**4)
    S3 = 8 / (3 * mp.sqrt(3))
    ts = [mp.mpf(i) / 997 for i in range(1, 20001)]
    mx = max(abs(mp.cos(t * c_) - (2 * mp.cos(t * a_) + mp.cos(t * b_)) / 3) for t in ts)
    etac = cc * S3 / 2
    m_mu = (1 - cc) * g + cc * c_
    m_nu = (1 - cc) * g + cc * (2 * a_ + b_) / 3
    V_mu = (1 - cc) * g**2 + cc * c_**2 - m_mu**2
    V_nu = (1 - cc) * g**2 + cc * (2 * a_**2 + b_**2) / 3 - m_nu**2
    ratio = (V_mu - V_nu) / 2 / mp.sqrt(L * etac)
    rho = (2 * (a_ / c_)**2 + (b_ / c_)**2) / 3
    pred = (1 - rho) * mp.sqrt(2 / S3) / 2
    ok = mx <= S3 and (1 - cc) * g**2 + cc * c_**2 < 247 and abs(ratio - pred) < mp.mpf("0.01") and ratio > mp.mpf("0.5")
    report(ok, "S6 theorem 15 at a hypothetical exact triple c = 2a+b, a = 1000, b = 1000.37 (mpmath, 20000 times): "
               "max reading gap / c = %s <= S_3; half variance gap / sqrt(L eta_c) = %s (prediction (1-rho)sqrt(2/S_3)/2 = %s, "
               "J* = %s)" % (mp.nstr(mx, 8), mp.nstr(ratio, 8), mp.nstr(pred, 8), mp.nstr(Jstar, 8)))


if __name__ == "__main__":
    fails = []

    def report(ok, msg):
        print(("[ok] " if ok else "[FAIL] ") + msg)
        if not ok:
            fails.append(msg)
    run(report)
    print("RESULT: as stated" if not fails else "RESULT: FAILED")
