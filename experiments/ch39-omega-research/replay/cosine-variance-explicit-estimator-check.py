#!/usr/bin/env python3
"""Recheck for cosine-variance-explicit-estimator.md (theorems 9 to 12).

Needs Python 3, sympy, numpy, scipy and python-flint.  Reads no files.
Each check prints one line starting with [ok] or [FAIL].  Lines marked
"control" are mutated claims that must fail; they print [ok] when the
mutation is detected.  The last line is "RESULT: as stated" when every
check passes; otherwise the program exits with status 1.
"""
import bisect
import itertools
import math
import sys
import time
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from flint import acb, arb, ctx
from scipy.optimize import linprog

ctx.prec = 128
FAILS = []


def report(ok, msg):
    print(("[ok] " if ok else "[FAIL] ") + msg)
    if not ok:
        FAILS.append(msg)


M2, M4 = 247, 73653

# ---------------------------------------------------------------------------
# A. Symbolic identities (sympy, exact)
# ---------------------------------------------------------------------------
lam, g_, x, d, eta, Ls, c, a_, b_ = sp.symbols("lambda g x d eta L c a b", positive=True)
Msym = 1 / (4 * lam) + lam * g_**4
beta = (Msym - g_**2) / 2

report(sp.simplify(x - Msym - lam * (x**2 - g_**4) + lam * (x - 1 / (2 * lam))**2) == 0,
       "A1 band: x - M - lam(x^2-g^4) = -lam(x-1/(2lam))^2 for M = 1/(4lam)+lam g^4")
report(sp.simplify(2 * beta - (1 - 2 * lam * g_**2)**2 / (4 * lam)) == 0,
       "A2 2*beta = M - g^2 = (1-2 lam g^2)^2/(4 lam)")

X2 = (1 + d / 2) / lam
t1 = sp.Rational(3, 4) - lam**2 * g_**4 + d / 2 - d * (1 - 2 * lam * g_**2)**2 / 8
report(sp.simplify(sp.expand(lam * (X2 - Msym - beta * d)) - t1) == 0,
       "A3a lam*(X^2 - M - beta d) = 3/4 - lam^2 g^4 + d/2 - d(1-2lam g^2)^2/8")
report(sp.simplify(t1 - (sp.Rational(3, 4) - lam**2 * g_**4) - sp.Rational(3, 8) * d
                   - d * lam * g_**2 * (1 - lam * g_**2) / 2) == 0,
       "A3b ... = (3/4 - lam^2 g^4) + 3d/8 + d lam g^2 (1 - lam g^2)/2  (>= 0 when lam^2 g^4 <= 3/4)")
t2 = sp.expand(lam * (lam * (X2 - 1 / (2 * lam))**2 - beta * (2 + d)))
report(sp.simplify(t2 - ((3 * d + 2 * d**2) / 8 + (2 + d) * lam * g_**2 * (1 - lam * g_**2) / 2)) == 0,
       "A3c lam*(lam(X^2-1/(2lam))^2 - beta(2+d)) = (3d+2d^2)/8 + (2+d) lam g^2(1-lam g^2)/2")
report(sp.simplify(X2 - 1 / (2 * lam) - (1 + d) / (2 * lam)) == 0, "A3d X^2 - 1/(2lam) = (1+d)/(2lam) >= 0")

u_ = sp.symbols("u", positive=True)
lam0 = sp.sqrt(u_ * eta / (4 * Ls))
report(sp.simplify(lam0 * Ls / 2 - sp.sqrt(u_ * Ls * eta) / 4) == 0 and
       sp.simplify(u_ * eta / (8 * lam0) - sp.sqrt(u_ * Ls * eta) / 4) == 0,
       "A4 lam = sqrt(u eta/(4L)), u = (1+theta)/a, gives lam L/2 = u eta/(8 lam) = sqrt(u L eta)/4")
fobj = lam * Ls / 2 + u_ * eta / (8 * lam)
report(sp.simplify(sp.diff(fobj, lam).subs(lam, lam0)) == 0 and sp.simplify(sp.diff(fobj, lam, 2)) != 0,
       "A4b that lam minimizes lam L/2 + u eta/(8 lam) over lam > 0; minimum (1/2)sqrt(u) sqrt(L eta)")

Ksym, th = sp.symbols("K theta", positive=True)
afej = Ksym / (Ksym + 1)
report(sp.simplify(sp.sqrt((1 + 1 / Ksym) / afej) - (1 + 1 / Ksym)) == 0,
       "A5 Fejer, theta = 1/K: (1/2)sqrt((1+theta)/a) = (1/2)(1+1/K)")
report(sp.simplify(sp.sqrt(1 / afej) - sp.sqrt(1 + 1 / Ksym)) == 0,
       "A5b Fejer, theta -> 0: (1/2)sqrt(1/a) = (1/2)sqrt(1+1/K)")
lamF = (Ksym + 1) / Ksym * sp.sqrt(eta / (4 * Ls))
report(sp.simplify((1 + (1 / afej - 1) / 2) / lamF - (2 * Ksym + 1) / (Ksym + 1) * sp.sqrt(Ls / eta)) == 0,
       "A5c Fejer, theta = 1/K: X^2 = (1+d/2)/lam = (2K+1)/(K+1) sqrt(L/eta)")

ok = True
for K in range(1, 41):
    k = [Fr(K + 1 - abs(m), K + 1) for m in range(-K, K + 1)]
    auto = [Fr(sum(1 for i in range(K + 1) if 0 <= i + m <= K), K + 1) for m in range(-K, K + 1)]
    ok &= (k == auto) and (sum(k) == K + 1) and (k[K + 1] == Fr(K, K + 1)) and (k[K] == 1)
report(ok, "A6 Fejer K=1..40: F_K = |sum_{r<=K} e^{irx}|^2/(K+1) >= 0, k_0 = 1, k_1 = K/(K+1), sum|k_m| = K+1")

ok = True
for K in range(2, 61):
    s = [arb.sin_pi(arb(j) / (K + 2)) for j in range(1, K + 2)]
    den = sum((v * v for v in s), arb(0))
    cm = [sum((s[j] * s[j + m] for j in range(K + 1 - m)), arb(0)) / den for m in range(K + 1)]
    c1 = cm[1]
    tot = cm[0] + 2 * sum(cm[1:], arb(0))
    th_ = arb.pi() / (K + 2)
    ok &= abs(c1 - th_.cos()) < arb(10)**-30
    ok &= abs(tot - 2 * (arb.pi() / (2 * K + 4)).cot()**2 / (K + 2)) < arb(10)**-30
    ok &= bool(c1 > arb(K) / (K + 1)) and bool(abs(cm[0] - 1) < arb(10)**-30)
    ok &= all(bool(v > 0) for v in cm)
report(ok, "A7 sine kernel K=2..60: c_0 = 1, c_1 = cos(pi/(K+2)) > K/(K+1), all c_m > 0, "
           "sum c_m = 2cot^2(pi/(2K+4))/(K+2)  (K=1: c_1 = 1/2 = K/(K+1))")

Vmu = (1 - c) * g_**2 + c * a_**2 - ((1 - c) * g_ + c * a_)**2
Vnu = (1 - c) * g_**2 + c * b_**2 - ((1 - c) * g_ + c * b_)**2
report(sp.simplify(Vmu - Vnu - c * (1 - c) * (a_ - b_) * (a_ + b_ - 2 * g_)) == 0,
       "A8 V((1-c)d_g + c d_a) - V((1-c)d_g + c d_b) = c(1-c)(a-b)(a+b-2g)")

M4s, cc = sp.symbols("M4 cc", positive=True)
fm = M4s * cc**3 / sp.pi**3 + sp.pi / (2 * cc)
c0s = sp.pi / (6 * M4s)**sp.Rational(1, 4)
report(sp.simplify(sp.diff(fm, cc).subs(cc, c0s)) == 0 and
       sp.simplify(fm.subs(cc, c0s) - sp.Rational(2, 3) * (6 * M4s)**sp.Rational(1, 4)) == 0,
       "A9 mean step h_m = c0 eta^(1/4), c0 = pi/(6M4)^(1/4): M4 c^3/pi^3 + pi/(2c) minimal, value (2/3)(6M4)^(1/4)")

# A10: product-kernel Fourier facts, numerically on a grid (floating point)
rng = np.random.default_rng(1)
K, n = 2, 2
G = 64
xs = 2 * np.pi * np.arange(G) / G
X1, X2g = np.meshgrid(xs, xs, indexing="ij")
phi = rng.uniform(0, np.pi, size=2)


def fejer(x, K):
    out = np.ones_like(x)
    for m in range(1, K + 1):
        out = out + 2 * (1 - m / (K + 1)) * np.cos(m * x)
    return out


Qg = fejer(X1 - phi[0], K) * fejer(X2g - phi[1], K)
coef = np.fft.fft2(Qg) / G**2
r0 = np.mean(Qg * np.cos(X1))
ok = abs(coef[0, 0] - 1) < 1e-12 and abs(np.abs(coef).sum() - (K + 1)**n) < 1e-9 \
    and abs(r0 - (K / (K + 1)) * math.cos(phi[0])) < 1e-12
report(ok, "A10 product kernel (n=2, K=2, random phases, grid FFT, float): q_0 = 1, sum|q_m| = (K+1)^n, "
           "zero coefficient of Q cos(x_1) = a cos(phi_1)")

# ---------------------------------------------------------------------------
# B. Constants (ball arithmetic)
# ---------------------------------------------------------------------------
g = acb.zeta_zero(1).imag
L = M4 - g**4
sqL = L.sqrt()
Jstar = 2 * arb(3)**(arb(-5) / 4)
S = arb(8) / (3 * arb(3).sqrt())
report(bool(g > arb("14.134725139")) and bool(g < arb("14.134725145")), "B0 g = gamma_1 in (14.134725139, 14.134725145): " + g.str(15))
print("     L = %s, sqrt L = %s, (1/2)sqrt L = %s, J* = %s, S = %s" % (L.str(12), sqL.str(12), (sqL / 2).str(10), Jstar.str(12), S.str(12)))
report(bool(g**2 + L / (23**2 + g**2) < 247), "B1 g^2 + L/(23^2+g^2) < 247 (second moment of the two-law pairs, theorem 10)")
report(bool(g**4 / (8 * L) < arb(1) / 4),
       "B2 eta <= a/(2(1+theta)) implies lam^2 g^4 = (1+theta) eta g^4/(4aL) <= g^4/(8L) < 1/4, so 0 < lam g^2 < 1/2: g^4/(8L) = "
       + (g**4 / (8 * L)).str(8))
fes12 = (arb.pi() / 14).sec().sqrt() / 2
fes11 = (arb.pi() / 13).sec().sqrt() / 2
# sec(pi/(K+2)) decreases in K, so one crossing decides the threshold
report(bool(fes12 < Jstar) and bool(fes11 > Jstar),
       "B3 sine kernel: sqrt(sec(pi/(K+2)))/2 < J* iff K >= 12 (K=12: %s, K=11: %s)" % (fes12.str(10), fes11.str(10)))
fe38 = (1 + arb(1) / 38).sqrt() / 2
fe37 = (1 + arb(1) / 37).sqrt() / 2
report(bool(fe38 < Jstar) and bool(fe37 > Jstar),
       "B4 Fejer: sqrt(1+1/K)/2 < J* iff K >= 38 (K=38: %s, K=37: %s)" % (fe38.str(10), fe37.str(10)))
six = (arb(6) * M4).root(4)
c0 = arb.pi() / six
mean_coef = 2 * arb(M2).sqrt() * 2 * six / 3
report(bool(abs(c0 - arb("0.1218468")) < arb("1e-6")),
       "B5 mean part: c0 = pi/(6M4)^(1/4) = %s, (2/3)(6M4)^(1/4) = %s, 2 sqrt(M2) (2/3)(6M4)^(1/4) = %s, "
       "relative to (1/2)sqrt L: %s eta^(1/4)" % (c0.str(8), (2 * six / 3).str(8), mean_coef.str(8), (mean_coef / (sqL / 2)).str(6)))

# ---------------------------------------------------------------------------
# C. p:1 pairs (theorem 11)
# ---------------------------------------------------------------------------
xx = sp.symbols("xx")
ok = True
for p in (3, 5, 7, 9):
    Tp = sp.chebyshevt(p, xx)
    sp_ = 2 * (1 - sp.Rational(1, p * p))**2
    for sign in (1, -1):
        P = sp.Poly(sp.expand(sp_ - sign * (Tp - xx)), xx)
        ok &= P.count_roots(-1, 1) == 0 and P.eval(0) > 0
report(ok, "C1 p = 3,5,7,9 (exact Sturm counts): |T_p(x) - x| < 2(1-1/p^2)^2 on [-1,1], hence C_p > 1/2")
psi11 = 22 * (arb(2).sqrt() / 11).asin()
report(bool(psi11 < arb.pi()) and bool(1 - psi11.cos() < 2 * (1 - arb(1) / 121)**2),
       "C2 p >= 11: psi_11 = 22 asin(sqrt2/11) = %s < pi and 1 - cos psi_11 = %s < 2(1-1/121)^2 = %s"
       % (psi11.str(8), (1 - psi11.cos()).str(8), (2 * (1 - arb(1) / 121)**2).str(8)))
ok = all(sp.chebyshevt(p, -1) - (-1) == 2 for p in range(2, 41, 2))
report(ok, "C3 control: even p = 2..40 give T_p(-1)-(-1) = 2, so S_p = 2 and C_p = (1-1/p^2)/2 < 1/2 (no obstruction)")


def S_p(p):
    from flint import fmpz_poly
    T0, T1, x2 = fmpz_poly([1]), fmpz_poly([0, 1]), fmpz_poly([0, 2])
    for _ in range(p - 1):
        T0, T1 = T1, x2 * T1 - T0
    f = T1 - fmpz_poly([0, 1])
    best = max(abs(f(arb(1))), abs(f(arb(-1))), key=lambda v: float(v.mid()))
    for r, _m in f.derivative().complex_roots():
        if r.imag.contains(0) and abs(float(r.real.mid())) < 1:
            v = abs(f(r.real))
            if float(v.mid()) > float(best.mid()):
                best = v
    return best


vals = []
for p in range(3, 52, 2):
    Sp = S_p(p)
    Cp = (1 - arb(1) / p**2) * (2 / Sp).sqrt() / 2
    vals.append((p, Cp))
print("     C_p (p odd): " + ", ".join("%d: %s" % (p, Cp.str(7)) for p, Cp in vals[:6]) + ", ...")
report(abs(vals[0][1] - Jstar) < arb(10)**-25, "C4 C_3 = J* (ball arithmetic)")
report(all(bool(Cp < fes12) for p, Cp in vals if p >= 15),
       "C5 consistency of theorems 11 and 12 (K=12): C_p < sqrt(sec(pi/14))/2 for odd p = 15..51")

# ---------------------------------------------------------------------------
# D. Certified ordinates: sizes for theorem 9, lower bounds of theorem 10
# ---------------------------------------------------------------------------
t0 = time.time()
Z = [z.imag for z in acb.zeta_zeros(1, 1500)]
ok = all(bool(Z[i] < Z[i + 1]) for i in range(len(Z) - 1)) and bool(abs(Z[0] - g) < arb(10)**-30)
report(ok, "D0 first 1500 ordinates isolated by flint (%.1f s), strictly increasing, gamma_1500 = %s" % (time.time() - t0, Z[-1].str(12)))

print("     theorem 9 sizes (Fejer, theta = 1/K, K = 10): eta | X | n = N(X) | S_F | log10 of 3 pi K (K+1)^n/eta | lower bound for log10 T from eps_F <= (K+1)S_F/((K+2)^n-1)")
ok = True
for e in (4, 6, 8):
    et = arb(1) / 10**e
    K = 10
    lam_ = arb(K + 1) / K * (et / (4 * L)).sqrt()
    dd = arb(1) / K
    X = ((1 + dd / 2) / lam_).sqrt()
    if not bool(X < Z[-1]):
        ok = False
        continue
    n = 0
    for z in Z:
        if bool(z < X):
            n += 1
        elif bool(z > X):
            break
        else:
            ok = False
    SF = sum(Z[:n], arb(0))
    coef_ = (3 * arb.pi() * K / et).log() / arb(10).log() + n * arb(K + 1).log() / arb(10).log()
    pig = ((arb(K + 2)**n - 1) / ((K + 1) * SF)).log() / arb(10).log()
    main = float((X / (2 * arb.pi())).mid()) * (math.log(float((X / (2 * arb.pi())).mid())) - 1) + 7 / 8
    print("     1e-%d | %s | %d (main term %.1f) | %s | %s | >= %s" % (e, X.str(7), n, main, SF.str(7), coef_.str(6), (coef_ + pig).str(6)))
report(ok, "D1 counts n = #{gamma <= X} decided rigorously for eta = 1e-4, 1e-6, 1e-8")

zmid = [float(z.mid()) for z in Z]


def nmain(t):
    u = t / (2 * math.pi)
    return u * (math.log(u) - 1) + 7 / 8


def block(tlo, thi):
    """Certified ordinates (index, ball) covering [tlo, thi], fetched by index from flint."""
    pad = 15
    while True:
        i0 = max(1, int(nmain(max(tlo, 20))) - pad)
        i1 = int(nmain(thi)) + pad
        zs = acb.zeta_zeros(i0, i1 - i0 + 1)
        ims = [z.imag for z in zs]
        if (i0 == 1 or bool(ims[0] < tlo)) and bool(ims[-1] > thi):
            return [(i0 + k, v) for k, v in enumerate(ims)]
        pad *= 2


print("     theorem 10: pairs (b, a), a >= 23 in the window, b nearest a/3, c_E < c_a; certified T >= (2 eta/c_E - S)/|a-3b|")
ok = True
for e in (6, 8, 10, 12):
    et = arb(1) / 10**e
    for eps in ("0.001", "0.003"):
        E = (arb(1) / 2 + arb(eps)) * (L * et).sqrt()
        kap = (Jstar / (arb(1) / 2 + arb(eps)))**2 - 1
        astar = ((arb(4) / 9) * L / E).sqrt()
        alo = astar / (1 + kap).sqrt()
        A = block(float(alo.mid()) - 5, float(astar.mid()) + 5)
        B = block(float(alo.mid()) / 3 - 5, float(astar.mid()) / 3 + 5)
        bmid = [float(v.mid()) for _, v in B]
        best, arg, npos, npairs = None, None, 0, 0
        for ja, a in A:
            if not (bool(a > alo) and bool(a <= astar)):
                continue
            k0 = bisect.bisect_left(bmid, float(a.mid()) / 3)
            for k in (k0 - 1, k0):
                if k < 0 or k >= len(B):
                    continue
                ib, b = B[k]
                npairs += 1
                P = (a - b) * (a + b - 2 * g)
                cE = (1 - (1 - 8 * E / P).sqrt()) / 2
                ca = L / (a**4 - g**4)
                if not bool(cE < ca):
                    if not bool(cE > ca):
                        ok = False
                    continue
                lb = (2 * et / cE - S) / abs(a - 3 * b)
                if bool(lb > 0):
                    npos += 1
                    if best is None or bool(lb > best):
                        best, arg = lb, (ib, ja, abs(a - 3 * b))
                elif not bool(lb < 0):
                    ok = False
        head = "     eta=1e-%d, E=(1/2+%s)sqrt(L eta): a in (%s, %s], %d pairs" % (e, eps, alo.str(6), astar.str(6), npairs)
        if arg is None:
            print(head + ", none with a positive bound")
        else:
            print(head + ", %d with a positive bound, best T >= %s (gamma_%d, gamma_%d, |a-3b| = %s)"
                  % (npos, arb(best.lower()).str(4), arg[0], arg[1], arg[2].str(4)))
report(ok, "D2 theorem 10 evaluated on certified ordinates without undecided signs (the bounds are informational)")

# ---------------------------------------------------------------------------
# E. Toy test of the kernel lemma on three actual ordinates (floating point)
# ---------------------------------------------------------------------------
gam = np.array([zmid[0], zmid[1], zmid[2]])
K, n = 3, 3
a1, sK = K / (K + 1), K + 1
best = None
rng3 = range(-(K + 1), K + 2)
for m1 in rng3:
    for m2 in rng3:
        for m3 in rng3:
            if m1 == m2 == m3 == 0:
                continue
            v = abs(m1 * Z[0] + m2 * Z[1] + m3 * Z[2])
            if best is None or bool(v < best[0]):
                best = (v, (m1, m2, m3))
epsF = float(best[0].lower())
phis = np.array([math.pi, 2.0, 0.7])
estar = 0.05
T = math.pi * sK**n / (estar * epsF)
h = math.pi / ((K + 1) * gam.sum())
N = int(math.ceil(T / h))


def kernel_avgs(gam, phis, h, N, K, probe):
    sQ = 0.0
    sQc = np.zeros(len(probe))
    chunk = 2_000_000
    for s0 in range(1, N + 1, chunk):
        j = np.arange(s0, min(N, s0 + chunk - 1) + 1, dtype=np.float64)
        Q = np.ones_like(j)
        for gm, ph in zip(gam, phis):
            Q *= fejer(j * h * gm - ph, K)
        sQ += Q.sum()
        for t, pr in enumerate(probe):
            sQc[t] += (Q * np.cos(j * h * pr)).sum()
    return sQ / N, sQc / N


avgQ, avgQc = kernel_avgs(gam, phis, h, N, K, gam)
psi = avgQc / avgQ
err = np.abs(psi - a1 * np.cos(phis))
ebound = 2 * estar / (1 - estar)
report(abs(avgQ - 1) <= estar and np.all(np.abs(avgQc - a1 * np.cos(phis)) <= estar) and np.all(err <= ebound),
       "E1 kernel lemma on gamma_1..gamma_3 (K=3, eps_F = %.4g at m = %s, T = %.4g, N = %d): "
       "max|psi - a cos phi| = %.2e <= eps** = %.3f, |avg Q - 1| = %.2e"
       % (epsF, best[1], T, N, err.max(), ebound, abs(avgQ - 1)))

fake = np.array([zmid[0], 3 * zmid[0]])
ph2 = np.array([math.pi / 3, math.pi / 3])
devs = []
for Nf in (10**5, 10**6):
    aQ, aQc = kernel_avgs(fake, ph2, math.pi / ((K + 1) * fake.sum()), Nf, K, fake)
    devs.append(abs(aQc[1] / aQ - a1 * math.cos(ph2[1])))
report(min(devs) > 0.1 and abs(devs[0] - devs[1]) < 0.01,
       "E2 control: heights (g, 3g) with exact relation and targets (pi/3, pi/3): |psi(3g) - a cos(pi/3)| = "
       "%.3f, %.3f for N = 1e5, 1e6 (does not shrink)" % tuple(devs))

# ---------------------------------------------------------------------------
# F. Mutated choices must fail
# ---------------------------------------------------------------------------
lamq = Fr(1, 1000)
gq = Fr(14134725141, 10**9)
xq = 1 / (2 * lamq)
Mbad = 1 / (4 * lamq)
report(xq - Mbad - lamq * (xq**2 - gq**4) > 0,
       "F1 control: M = 1/(4lam) without + lam g^4 violates x - min(x,M) <= lam(x^2-g^4) at x = 1/(2lam)")
Mgood = 1 / (4 * lamq) + lamq * gq**4
betaq = (Mgood - gq**2) / 2
dq = Fr(1, 10)
X2bad = 1 / (2 * lamq)
report(lamq * (X2bad - 1 / (2 * lamq))**2 < betaq * (2 + dq) and Fr(1, 4) / lamq < Mgood + betaq * dq,
       "F2 control: X^2 = 1/(2lam) breaks tail condition (b); X^2 = 1/(4lam) breaks tail condition (a)")
et = arb(1) / 10**6
K = 10
a1f = arb(K) / (K + 1)
lam_ = arb(K + 1) / K * (et / (4 * L)).sqrt()
Mf = 1 / (4 * lam_) + lam_ * g**4
betaf = (Mf - g**2) / 2
bound = (sqL * et.sqrt()) / 2 * (1 + arb(1) / K)
# exact readings of delta_g: psi(g) lies within eta/K of -a, so the mutated
# estimate alpha + beta psi + lam L/2 differs from the stated one by beta(1/a-1)|psi(g)|
shift = betaf * (1 / a1f - 1) * (a1f - et / K)
report(bool(shift - bound > bound),
       "F3 control: dropping the 1/a damping (eta=1e-6, K=10) moves the estimate at delta_g by >= %s, "
       "so its error exceeds the theorem bound %s" % (shift.str(5), bound.str(5)))

# ---------------------------------------------------------------------------
# G. End-to-end test of theorem 9 (a) on actual ordinates (floating point)
# ---------------------------------------------------------------------------
Zf = np.array(zmid)
gf, Lf = Zf[0], M4 - Zf[0]**4


def setup(eta_, K):
    th_, a_k = 1.0 / K, K / (K + 1)
    lam_k = math.sqrt((1 + th_) * eta_ / (4 * a_k * Lf))
    M_k = 1 / (4 * lam_k) + lam_k * gf**4
    al_k, be_k = (M_k + gf * gf) / 2, (M_k - gf * gf) / 2
    X_k = math.sqrt((1 + (1 / a_k - 1) / 2) / lam_k)
    return th_, a_k, lam_k, M_k, al_k, be_k, X_k


def eps_lower(nF, K):
    """min |m . gamma| over 0 < max|m| <= K+1 by meet in the middle (float), minus a safety margin."""
    vals = range(-(K + 1), K + 2)
    h1 = nF // 2
    A1 = np.array([sum(m * z for m, z in zip(v, zmid[:h1])) for v in itertools.product(vals, repeat=h1)])
    A2 = np.array([sum(m * z for m, z in zip(v, zmid[h1:nF])) for v in itertools.product(vals, repeat=nF - h1)])
    A2s = np.sort(A2)
    idx = np.searchsorted(A2s, -A1)
    best_ = np.inf
    for off in (-1, 0, 1):
        k = np.clip(idx + off, 0, len(A2s) - 1)
        v = np.abs(A1 + A2s[k])
        v[v < 1e-9] = np.inf   # the zero vector (only m = 0 gives an exact zero here)
        best_ = min(best_, v.min())
    return best_ - 1e-9


def psi_closed(Fv, phis_, K, h_, N_, probes):
    """psi(gamma) = sum_j rho_j cos(j h gamma), with rho from the Fejer product kernel, via geometric sums."""
    ms = np.array(list(itertools.product(range(-K, K + 1), repeat=len(Fv))), dtype=float)
    qm = np.prod(1 - np.abs(ms) / (K + 1), axis=1) * np.exp(-1j * (ms @ phis_))
    fr = ms @ Fv

    def Gs(t):
        out = np.full(t.shape, complex(N_))
        nz = np.abs(np.remainder(t + np.pi, 2 * np.pi) - np.pi) > 1e-13
        tt = t[nz]
        out[nz] = np.exp(1j * tt) * (np.exp(1j * N_ * tt) - 1) / (np.exp(1j * tt) - 1)
        return out
    den = (qm * Gs(h_ * fr)).sum().real
    return np.array([(qm * 0.5 * (Gs(h_ * (fr + pr)) + Gs(h_ * (fr - pr)))).sum().real / den for pr in probes]), den / N_


eta_, K = 0.1, 2
th_, a_k, lam_k, M_k, al_k, be_k, X_k = setup(eta_, K)
Fv = Zf[Zf <= X_k]
nF = len(Fv)
mlist = [m for m in itertools.product(range(-(K + 1), K + 2), repeat=nF) if any(m)]
epsF_ = min(float(abs(sum((mi * z for mi, z in zip(m, Z[:nF])), arb(0))).lower()) for m in mlist)
h_ = math.pi / ((K + 1) * Fv.sum())
N_ = int(math.ceil(3 * math.pi * (K + 1)**nF / (th_ * eta_ * epsF_) / h_))
phis_ = np.arccos(np.clip((np.minimum(Fv**2, M_k) - al_k) / be_k, -1, 1))
psi_all, avgQ_ = psi_closed(Fv, phis_, K, h_, N_, Zf)
pd_ = kernel_avgs(Fv, phis_, h_, N_, K, [Zf[0], Zf[10]])
pd_ = pd_[1] / pd_[0]
Pk = al_k + be_k / a_k * psi_all
wk = Zf**2 - Pk
lo_k = -be_k / a_k * th_ * eta_
hi_k = lam_k * (Zf**4 - gf**4) + be_k / a_k * th_ * eta_
bound_k = 0.5 * math.sqrt((1 + th_) / a_k) * math.sqrt(Lf * eta_)
Aub = np.vstack([Zf**2, Zf**4])
bub = np.array([M2, M4], dtype=float)
Aeq = np.ones((1, len(Zf)))
r1 = linprog(-wk, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0], bounds=(0, None), method="highs")
r2 = linprog(wk, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0], bounds=(0, None), method="highs")
worst = max(abs(-r1.fun - lam_k * Lf / 2), abs(r2.fun - lam_k * Lf / 2)) + be_k / a_k * eta_
report(r1.status == 0 and r2.status == 0 and abs(pd_[0] - psi_all[0]) < 1e-9 and abs(pd_[1] - psi_all[10]) < 1e-9
       and bool(np.all(wk >= lo_k)) and bool(np.all(wk <= hi_k)) and worst <= bound_k,
       "G1 theorem 9 (a) end to end (eta = 0.1, Fejer K = 2, theta = 1/2, F = gamma_1..gamma_%d, eps_F >= %.4g, N = %d): "
       "psi from closed-form geometric sums agrees with direct summation (%.1e); step-4 inequality at gamma_1..gamma_1500; "
       "worst error over laws on gamma_1..gamma_1500 with adversarial reports %.3f <= bound %.3f"
       % (nF, epsF_, N_, max(abs(pd_[0] - psi_all[0]), abs(pd_[1] - psi_all[10])), worst, bound_k))

eta_, K = 0.03, 2
th_, a_k, lam_k, M_k, al_k, be_k, X_k = setup(eta_, K)
Fv = Zf[Zf <= X_k]
nF = len(Fv)
epsF_ = eps_lower(nF, K)
h_ = math.pi / ((K + 1) * Fv.sum())
N_ = int(math.ceil(3 * math.pi * (K + 1)**nF / (th_ * eta_ * epsF_) / h_))
phis_ = np.arccos(np.clip((np.minimum(Fv**2, M_k) - al_k) / be_k, -1, 1))
psi_F, _ = psi_closed(Fv, phis_, K, h_, N_, Fv)
bound_k = 0.5 * math.sqrt((1 + th_) / a_k) * math.sqrt(Lf * eta_)
stated = abs(gf**2 - (al_k + be_k / a_k * psi_F[0] + lam_k * Lf / 2)) + be_k / a_k * eta_
mutated = abs(gf**2 - (al_k + be_k * psi_F[0] + lam_k * Lf / 2)) + be_k * eta_
report(stated <= bound_k and mutated > bound_k,
       "G2 control (eta = 0.03, K = 2, n = %d, N = %.3g): at delta_g with adversarial reports the stated estimate errs by "
       "%.3f <= bound %.3f, while dropping the 1/a damping errs by %.3f" % (nF, N_, stated, bound_k, mutated))

if FAILS:
    print("RESULT: %d check(s) failed" % len(FAILS))
    sys.exit(1)
print("RESULT: as stated")
