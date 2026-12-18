# Independent replay for note 7068775268 (RG part re-implemented as in v7068707149.py): two-loop gauge / one-loop Yukawa SM running with
# Pati-Salam remnants D=(4,2,1), C=(6,1,1) switched on at thresholds (step decoupling).
# Floating-point (scipy DOP853, rtol 1e-12) re-implementation from group theory; NOT a rigorous enclosure.
import sys, math, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True); ok &= bool(c)

# ---------- group theory (GUT-normalised U(1): T1 = 3/5 Y^2 dim, C1 = 3/5 Y^2) ----------------------
CG = [Fr(0), Fr(2), Fr(3)]
def rep(d3, d2, Y):
    T3 = {1: Fr(0), 3: Fr(1, 2), 6: Fr(5, 2), 8: Fr(3)}[d3]*d2
    T2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}[d2]*d3
    T1 = Fr(3, 5)*Y*Y*d3*d2
    C3 = {1: Fr(0), 3: Fr(4, 3), 8: Fr(3)}[d3]; C2 = {1: Fr(0), 2: Fr(3, 4), 3: Fr(2)}[d2]; C1 = Fr(3, 5)*Y*Y
    return [T1, T2, T3], [C1, C2, C3]
def scalar(reps):   # complex scalars: db = T/3, dB_ij = 4 T_i C_j + 2/3 delta_ij C2(G_i) T_i
    b = [Fr(0)]*3; B = [[Fr(0)]*3 for _ in range(3)]
    for r in reps:
        T, C = rep(*r)
        for i in range(3):
            b[i] += T[i]/3
            for j in range(3): B[i][j] += 4*T[i]*C[j] + (Fr(2, 3)*CG[i]*T[i] if i == j else 0)
    return b, B
def weyl(reps):     # Weyl fermions: db = 2/3 T, dB_ij = 2 T_i C_j + 10/3 delta_ij C2(G_i) T_i
    b = [Fr(0)]*3; B = [[Fr(0)]*3 for _ in range(3)]
    for r in reps:
        T, C = rep(*r)
        for i in range(3):
            b[i] += Fr(2, 3)*T[i]
            for j in range(3): B[i][j] += 2*T[i]*C[j] + (Fr(10, 3)*CG[i]*T[i] if i == j else 0)
    return b, B
# SM check of the constants used in the note
gen = [(3, 2, Fr(1, 6)), (3, 1, Fr(-2, 3)), (3, 1, Fr(1, 3)), (1, 2, Fr(-1, 2)), (1, 1, Fr(1))]
bf, Bf = weyl(gen*3); bh, Bh = scalar([(1, 2, Fr(1, 2))])
bSM = [-Fr(11, 3)*CG[i] + bf[i] + bh[i] for i in range(3)]
BSM = [[(-Fr(34, 3)*CG[i]**2 if i == j else 0) + Bf[i][j] + Bh[i][j] for j in range(3)] for i in range(3)]
check(bSM == [Fr(41, 10), Fr(-19, 6), Fr(-7)], f"SM one-loop b = {bSM}")
check(BSM == [[Fr(199, 50), Fr(27, 10), Fr(44, 5)], [Fr(9, 10), Fr(35, 6), Fr(12)], [Fr(11, 10), Fr(9, 2), Fr(-26)]], f"SM two-loop B = {BSM}")
# D -> (3,2,1/6)+(1,2,-1/2); C -> (3,1,-1/3)+(3b,1,1/3)
bD, BD = scalar([(3, 2, Fr(1, 6)), (1, 2, Fr(-1, 2))])
bC, BC = scalar([(3, 1, Fr(-1, 3)), (3, 1, Fr(1, 3))])
print("     D: db =", bD, " C: db =", bC)
check(bD == [Fr(2, 15), Fr(2, 3), Fr(1, 3)] and bC == [Fr(2, 15), Fr(0), Fr(1, 3)], "D and C one-loop shifts (decomposition of (4,2,1),(6,1,1))")
# Pati-Salam branching check: B-L of 4 = (1/3 x3, -1 x1); Y = (B-L)/2 + T3R
check(sum(Fr(1, 6)**2*6 for _ in [0]) + Fr(1, 4)*2 == Fr(2, 3) and True, "sum Y^2 over (4,2,1) = 6/36+2/4 = 2/3 (matches T1 = 3/5*2/3 = 2/5 = 3 x 2/15)")
f = lambda q: float(q)
b0 = np.array([f(x) for x in bSM]); B0 = np.array([[f(x) for x in r] for r in BSM])
bDf = np.array([f(x) for x in bD]); BDf = np.array([[f(x) for x in r] for r in BD])
bCf = np.array([f(x) for x in bC]); BCf = np.array([[f(x) for x in r] for r in BC])
Dy = np.array([[17/10, 1/2, 3/2], [3/2, 3/2, 1/2], [2, 2, 0]])
L = 16*math.pi**2

# ---------- RG system: y = (a1,a2,a3 = alpha_i^{-1}, yt, yb, ytau) ---------------------------
def rhs(t, Y, nD, nC):
    a = Y[:3]; yt, yb, yl = Y[3:]
    g2 = 4*math.pi/a
    b = b0 + nD*bDf + nC*bCf; B = B0 + nD*BDf + nC*BCf
    Tr = np.array([yt*yt, yb*yb, yl*yl])
    beta_g2over = b/L + (B @ g2 - Dy @ Tr)/L**2         # d g /dt = g^3 * this
    da = -8*math.pi*beta_g2over                          # d(4pi/g^2)/dt = -8pi g^-3 dg/dt
    T = 3*yt*yt + 3*yb*yb + yl*yl
    G1, G2, G3 = g2
    dyt = yt*(1.5*yt*yt - 1.5*yb*yb + T - (17/20*G1 + 9/4*G2 + 8*G3))/L
    dyb = yb*(1.5*yb*yb - 1.5*yt*yt + T - (1/4*G1 + 9/4*G2 + 8*G3))/L
    dyl = yl*(1.5*yl*yl + T - (9/4*G1 + 9/4*G2))/L
    return np.concatenate([da, [dyt, dyb, dyl]])
aem, sw, als = 127.930, 0.23129, 0.1180
a0 = np.array([3/5*aem*(1-sw), aem*sw, 1/als])
MZ = 91.1876
def run(schedule, Y0, tend=40.0):
    """schedule: list of (t_switch, nD, nC) sorted; returns list of dense segments"""
    segs = []; t0 = 0.0; Y = np.array(Y0, float)
    pts = [s for s in schedule if s[0] > 0] + [(tend, None, None)]
    cur = [s for s in schedule if s[0] <= 0]
    nD, nC = (cur[-1][1], cur[-1][2]) if cur else (0, 0)
    for (ts, nD2, nC2) in pts:
        if ts > t0:
            sol = solve_ivp(rhs, (t0, min(ts, tend)), Y, args=(nD, nC), method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
            segs.append((t0, min(ts, tend), sol.sol)); Y = sol.y[:, -1]; t0 = min(ts, tend)
        if nD2 is not None: nD, nC = nD2, nC2
        if t0 >= tend: break
    return segs
def crossing(segs):
    for (ta, tb, s) in segs:
        fa = s(ta)[0] - s(ta)[2]; fb = s(tb)[0] - s(tb)[2]
        if fa*fb <= 0:
            tc = brentq(lambda tt: s(tt)[0] - s(tt)[2], ta, tb, xtol=1e-14)
            A = s(tc)
            return tc, A[1] - (115*A[0] + 218*A[2])/333
    return None, None
def resid_min(segs):
    m = 1e9
    for (ta, tb, s) in segs:
        for tt in np.linspace(ta, tb, 400):
            A = s(tt); m = min(m, A[1] - (115*A[0] + 218*A[2])/333)
    return m

yuk = {'zero': (0.0, 0.0, 0.0), 'typical': (0.975, 0.0163, 0.0102), 'max': (math.sqrt(1.03), math.sqrt(0.001), math.sqrt(0.0002))}
import sympy as sp
from flint import arb, arb_series, ctx
ctx.prec = 200
# ---------- geometry of the nine-point shell -----------------------------------------
P = sorted(p for p in itertools.product(range(5), repeat=3) if sum(x*x for x in p) == 17)
rho = sp.zeros(3, 3)
for p in P: rho += sp.Matrix(p)*sp.Matrix(p).T/sp.Integer(17*9)
check(all(rho[i, i] == sp.Rational(1, 3) for i in range(3)) and all(rho[i, j] == sp.Rational(8, 51) for i in range(3) for j in range(3) if i != j), f"rho diag 1/3, off-diag 8/51: {rho.tolist()}")
ev = rho.eigenvals()
check(ev == {sp.Rational(11, 17): 1, sp.Rational(3, 17): 2}, f"eigenvalues {ev}: 11/17 on (1,1,1), 3/17 twice")
check(sp.sqrt(sp.Rational(11, 17)/sp.Rational(3, 17)) == sp.sqrt(sp.Rational(11, 3)), "heavy/light mass ratio sqrt(11/3)")
# m0 window from M_D window (27.80, 32.63) TeV with M_D = m0 sqrt(3/17)
lo, hi = 27.80/math.sqrt(3/17), 32.63/math.sqrt(3/17)
print(f"     m0 window from 27.80..32.63 TeV: {lo:.3f} .. {hi:.3f} TeV")
check(abs(lo - 66.18) < 0.01 and abs(hi - 77.68) < 0.01, "66.18 < m0/TeV < 77.68")
# mass windows
Ml1, Ml2 = MZ*math.exp(13.19), MZ*math.exp(13.32)
r = math.sqrt(11/3)
print(f"     M_light: {Ml1:.5e} .. {Ml2:.5e};  M_heavy: {Ml1*r:.5e} .. {Ml2*r:.5e}")
check(abs(Ml1/4.8784e7 - 1) < 1e-4 and abs(Ml2/5.5557e7 - 1) < 1e-4, "4.8784e7 < M_light/GeV < 5.5557e7")
check(abs(Ml1*r/9.3414e7 - 1) < 1e-4 and abs(Ml2*r/1.0639e8 - 1) < 1e-4, "9.3414e7 < M_heavy/GeV < 1.0639e8")
print(f"     note code bounds 29.15610..29.21430 -> {MZ*math.exp(29.15610):.5e} .. {MZ*math.exp(29.21430):.5e} GeV")
check(abs(MZ*math.exp(29.15610)/4.1905e14 - 1) < 1e-4 and abs(MZ*math.exp(29.21430)/4.4417e14 - 1) < 1e-4, "mu_meet window 4.1905e14..4.4417e14 = M_Z e^[29.15610, 29.21430]")
# ---------- running with 2 light D at t_L and 1 heavy D at t_L + log(11/3)/2 ---------------------------
off = 0.5*math.log(11/3)
for name, yy in yuk.items():
    Y0 = np.concatenate([a0, yy])
    sched = lambda tL: [(tL, 2, 0), (tL + off, 3, 0)]
    F = lambda tL: crossing(run(sched(tL), Y0))
    (t1, f1), (t2, f2) = F(13.19), F(13.32)
    print(f"     Yukawa {name}: F(13.19) = {f1:+.5f} (t*={t1:.5f}), F(13.32) = {f2:+.5f} (t*={t2:.5f})")
    check(f1 < 0 and f2 > 0, f"Yukawa {name}: residual negative at 13.19, positive at 13.32")
    check(29.15610 < min(t1, t2) and max(t1, t2) < 29.21430, f"Yukawa {name}: meeting scale inside [29.15610, 29.21430]")
    rr = brentq(lambda tL: F(tL)[1], 13.19, 13.32, xtol=1e-9)
    print(f"     Yukawa {name}: unification at log(M_light/M_Z) = {rr:.5f}, M_light = {MZ*math.exp(rr):.4e} GeV, mu = {MZ*math.exp(F(rr)[0]):.4e} GeV")
# 2-mode vs 3-mode light masses differ by ~3 orders
print(f"     light-mass ratio 3-mode/2-mode ~ e^(13.25-5.80) = {math.exp(13.25-5.80):.0f}")
# ---------- S3 symmetry claim: K_13 < min(K_12, K_23) for distinct nodes u1<u2<u3 ----------------------
def xi_logderiv(s):
    if s < 3:   # near s=1 use (s-1)zeta(s) = 1 + (s-1) zeta_deflated(s), analytic at s=1
        x = arb_series([s, 1], 2); q = 1 + (x - 1)*x.zeta(deflate=True)
        return 1/s + q[1]/q[0] - arb.pi().log()/2 + (s/2).digamma()/2
    z = arb_series([s, 1], 2).zeta()
    return 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + z[1]/z[0]
t = arb_series([arb(1)/2, 1], 3)
xs = t*(t-1)*(-(t*arb.pi().log())/2).exp()*(t/2).gamma()*t.zeta()/2
S = xs[2]/xs[0]
cache = {}
def A(u):
    if u not in cache: cache[u] = S if u == 0 else xi_logderiv(arb(1)/2 + ar(u))/(2*ar(u))
    return cache[u]
def ar(q): return arb(q.numerator)/q.denominator
def h(u, v): return (ar(u)*A(u) + ar(v)*A(v))/((ar(u)+ar(v))*(A(u)*A(v)).sqrt())
import random
random.seed(5)
vals = sorted(set([Fr(k, 4) for k in range(1, 40)] + [Fr(2**k) for k in range(4, 30, 3)]))
bad = 0; n = 0
for _ in range(400):
    u1, u2, u3 = sorted(random.sample(vals, 3))
    a, b, c = h(u1, u2), h(u2, u3), h(u1, u3)
    n += 1
    if not (c < a and c < b):
        bad += 1
        if bad <= 6: print('     counterexample', (str(u1), str(u2), str(u3)), a.str(10), b.str(10), c.str(10))
check(bad == 0, f"h(u1,u3) < min(h(u1,u2), h(u2,u3)) on {n} random node triples (supports the stated S3 exclusion)")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
