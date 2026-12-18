# Independent replay for note 7068707149: two-loop gauge / one-loop Yukawa SM running with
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
# Yukawa initial conditions spanning the note's trace envelope [0,1.03]x[0,0.001]x[0,0.0002]
yuk = {'zero': (0.0, 0.0, 0.0), 'typical': (0.975, 0.0163, 0.0102), 'max': (math.sqrt(1.03), math.sqrt(0.001), math.sqrt(0.0002))}

# ---------- claim 2: two D at common mass ---------------------------------------------
roots = {}
for name, yy in yuk.items():
    Y0 = np.concatenate([a0, yy])
    F = lambda tD: crossing(run([(tD, 2, 0)], Y0))[1]
    f1, f2 = F(5.72), F(5.88)
    tc1 = crossing(run([(5.72, 2, 0)], Y0))[0]; tc2 = crossing(run([(5.88, 2, 0)], Y0))[0]
    print(f"     Yukawa {name}: F(5.72) = {f1:+.5f}, F(5.88) = {f2:+.5f}, crossing t in [{min(tc1,tc2):.5f},{max(tc1,tc2):.5f}]")
    check(-0.02219 < f1 < -0.00165 and 0.00139 < f2 < 0.02190, f"Yukawa {name}: F(5.72), F(5.88) inside the note's enclosures")
    check(29.16447 <= min(tc1, tc2) and max(tc1, tc2) <= 29.21766, f"Yukawa {name}: crossing scale inside [29.16447, 29.21766]")
    r = brentq(F, 5.72, 5.88, xtol=1e-9); roots[name] = r
    tc = crossing(run([(r, 2, 0)], Y0))[0]
    print(f"     Yukawa {name}: unification at log(M_D/M_Z) = {r:.5f} (M_D = {MZ*math.exp(r)/1000:.3f} TeV), mu = {MZ*math.exp(tc):.4e} GeV")
# unit conversions
check(abs(MZ*math.exp(5.72)/1000 - 27.80) < 0.01 and abs(MZ*math.exp(5.88)/1000 - 32.63) < 0.01,
      f"e^5.72 M_Z = {MZ*math.exp(5.72)/1000:.4f} TeV, e^5.88 M_Z = {MZ*math.exp(5.88)/1000:.4f} TeV (M_Z=91.1876 assumed)")
print(f"     e^29.16 M_Z = {MZ*math.exp(29.16):.4e}, e^29.22 M_Z = {MZ*math.exp(29.22):.4e}, e^29.16447 M_Z = {MZ*math.exp(29.16447):.4e}, e^29.21766 M_Z = {MZ*math.exp(29.21766):.4e} GeV")
check(MZ*math.exp(29.16447) > 4.20e14 and MZ*math.exp(29.21766) < 4.47e14, "crossing window [29.16447,29.21766] lies inside 4.20e14 < mu/GeV < 4.47e14")
check(4.20e14 < MZ*math.exp(29.16) and MZ*math.exp(29.22) < 4.47e14, "29.16 < log(mu/M_Z) < 29.22 converts into 4.20e14 < mu/GeV < 4.47e14 (consistent)")

# ---------- claim 1: one D + one C, any switching -----------------------------------
# (a) all fixed threshold orderings on a grid (including 'never on')
grid = [0.0, 2, 4, 6, 8, 10, 14, 18, 22, 26, 30, 35, 41]
worst = 1e9; worst_cfg = None
Y0 = np.concatenate([a0, yuk['typical']])
for tD in grid:
    for tC in grid:
        sch = sorted([(tD, 1, 0), (tC, 0, 1)])
        # cumulative: build schedule of (t, nD, nC)
        ev = sorted([(tD, 'D'), (tC, 'C')]); nD = nC = 0; sc = []
        for tt, w in ev:
            if w == 'D': nD = 1
            else: nC = 1
            sc.append((tt, nD, nC))
        m = resid_min(run(sc, Y0))
        if m < worst: worst, worst_cfg = m, (tD, tC)
print(f"     fixed thresholds grid: min residual {worst:.5f} at (t_D, t_C) = {worst_cfg}")
check(worst > 0.35026, "D+C fixed thresholds: residual stays above 0.35026")
# (b) bang-bang control: at each step choose the configuration with smallest d(resid)/dt (greedy minimiser)
for name, yy in yuk.items():
    Y = np.concatenate([a0, yy]); t = 0.0; h = 0.005; mn = Y[1] - (115*Y[0] + 218*Y[2])/333
    cfgs = [(0, 0), (1, 0), (0, 1), (1, 1)]
    while t < 40 - 1e-12:
        def rd(c):
            d = rhs(t, Y, *c); return d[1] - (115*d[0] + 218*d[2])/333
        c = min(cfgs, key=rd)
        sol = solve_ivp(rhs, (t, t+h), Y, args=c, method='DOP853', rtol=1e-11, atol=1e-13)
        Y = sol.y[:, -1]; t += h
        mn = min(mn, Y[1] - (115*Y[0] + 218*Y[2])/333)
    print(f"     greedy switching, Yukawa {name}: min residual over [0,40] = {mn:.5f}")
    check(mn > 0.35026, f"greedy worst-case switching (Yukawa {name}) stays above 0.35026")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
