# Independent replay for note 7079837895 (linear-probe criterion for a closed 3D group; multi-mass realization)
import sympy as sp
import mpmath as mp
import numpy as np
from flint import arb, arb_series, ctx
ctx.prec = 256

# 1. Delta_{S^{d-1}} theta_i = -(d-1) theta_i : Laplacian of the degree-0 function x_i/|x| in R^d
for d in (3, 6, 9):
    X = sp.symbols('x1:%d' % (d+1), real=True)
    rr = sp.sqrt(sum(v**2 for v in X))
    f = X[0]/rr
    lap = sum(sp.diff(f, v, 2) for v in X)
    assert sp.simplify(lap + (d-1)*X[0]/rr**3) == 0
    print("d=%d: Delta(x1/|x|) = -(d-1) x1/|x|^3, so l=1 eigenvalue of Delta_S is -(d-1) = %d" % (d, -(d-1)))

# 2. decay bookkeeping: resample at rate eta (conditional mean 0) + angular BM rate (E-eta)Delta_S/(d-1)
t, eta, E = sp.symbols('t eta E', positive=True)
assert sp.simplify(sp.exp(-eta*t)*sp.exp(-(E-eta)*t) - sp.exp(-E*t)) == 0
print("T_t x_i = e^{-eta t} e^{-(E(r)-eta) t} x_i = e^{-t E(r)} x_i")
# C(t) -> D(w^2): int e^{-E|t|} e^{iwt} dt = 2E/(w^2+E^2)
w = sp.symbols('omega', positive=True)
assert sp.simplify(2*sp.integrate(sp.exp(-E*t)*sp.cos(w*t), (t, 0, sp.oo)) - 2*E/(w**2+E**2)) == 0
# weights p_j propto m w_L/gamma with E = M gamma: residue 2 V E p / (w^2+E^2) propto m w_L/(gamma^2+u), u = w^2/M^2
M, g, L, u, m = sp.symbols('M gamma L u m', positive=True)
wl = L**2/(g**2+L**2)
res = 2*(M*g)*(m*wl/g)/(M**2*u + (M*g)**2)
assert sp.simplify(res*M/(m*wl/(g**2+u)) - 2) == 0
print("p_j propto m w_L/gamma reproduces residues propto m w_L(gamma)/(gamma^2+u): the filtered tower K_L")

# 3. Numerical illustration with the actual d=9 xi law: deviation ||(I-P)T_t x_1||^2 = (1/3) E[|Y|^2 Var(e^{-tE(R)} | |Y|)]
def xi_series(h, nn):
    z = arb_series([arb(1)/2 + h, 1], nn)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()
S = float(xi_series(0, 5).log()[2])
xh = float(xi_series(0, 1)[0])
r = sp.symbols('r', positive=True)
Phi = 2*sum((2*sp.pi**2*n**4*sp.exp(sp.Rational(9, 2)*r) - 3*sp.pi*n**2*sp.exp(sp.Rational(5, 2)*r))*sp.exp(-sp.pi*n**2*sp.exp(2*r)) for n in range(1, 5))
rho = Phi/xh
for _ in range(4):           # rho_{d+2} = -(1/(2 pi r)) d rho_d/dr ; 1 -> 3 -> 5 -> 7 -> 9
    rho = -sp.diff(rho, r)/(2*sp.pi*r)
rho9 = sp.lambdify(r, rho, 'mpmath')
mp.mp.dps = 40
Rg = np.linspace(1e-4, 3.2, 3201)
area8 = float(2*mp.pi**sp.Rational(9, 2)/mp.gamma(sp.Rational(9, 2)))
q = np.array([float(rho9(mp.mpf(x))) for x in Rg])*area8*Rg**8      # radius density of mu_9
neg = Rg[q < 0]
print("negative entries of computed rho_9 at r =", neg[:5], "... count", len(neg))
assert np.all(q >= 0)
tot = np.trapezoid(q, Rg)
er2 = np.trapezoid(q*Rg**2, Rg)
print("mu_9 radius density: total mass %.10f, E R^2/9 = %.10f, 2S = %.10f" % (tot, er2/9, 2*S))
assert abs(tot - 1) < 1e-6 and abs(er2/9 - 2*S) < 1e-6
# nu_* = r^2-reweighted radius law; split at its median into two energy levels
nu = q*Rg**2/er2
cdf = np.concatenate([[0], np.cumsum((nu[1:]+nu[:-1])/2*np.diff(Rg))])
rmed = np.interp(0.5, cdf, Rg)
# joint law: |Y|^2 = R^2 U, U ~ Beta(3/2, 3) (Dirichlet(3/2, 3/2, 3/2) aggregated), independent of R
from scipy.stats import beta as Beta
def deviation(E1, E2, tt):
    Eofr = np.where(Rg < rmed, E1, E2)
    phi = np.exp(-tt*Eofr)
    sg = np.linspace(1e-4, 3.2, 801)
    tot_ = 0.0
    for s in sg:
        mask = Rg > s
        if mask.sum() < 3: continue
        Rm = Rg[mask]
        # density of s given R: Beta pdf at s^2/R^2 times 2s/R^2
        wgt = q[mask]*Beta.pdf((s/Rm)**2, 1.5, 3.0)*2*s/Rm**2
        Z = np.trapezoid(wgt, Rm)
        if Z <= 0: continue
        m1 = np.trapezoid(wgt*phi[mask], Rm)/Z
        m2_ = np.trapezoid(wgt*phi[mask]**2, Rm)/Z
        tot_ += s**2*Z*(m2_ - m1**2)*(sg[1]-sg[0])/3
    return tot_
d1 = deviation(2.0, 2.0, 0.5)
d2 = deviation(1.0, 3.0, 0.5)
print("single line E=2: deviation = %.3e ; two lines E=1,3 (median split): deviation = %.3e" % (d1, d2))
assert abs(d1) < 1e-12 and d2 > 1e-6
# continuity remark: continuous E on a full-support radius law -> spectral measure E_* nu_* has interval support unless E constant
print("ALL CHECKS PASSED")
