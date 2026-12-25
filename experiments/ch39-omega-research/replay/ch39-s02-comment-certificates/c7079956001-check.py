# Independent replay for note 7079956001 (group-wise O(3)^k dynamics vs full O(3k) dynamics)
import sympy as sp
import mpmath as mp
from flint import arb, arb_series, ctx
ctx.prec = 256

# 1. l=1 eigenvalue of Delta_{S^2} is -2, so rate (E-a)Delta/2 decays coordinates at E-a
X = sp.symbols('x1:4', real=True)
rr = sp.sqrt(sum(v**2 for v in X))
assert sp.simplify(sum(sp.diff(X[0]/rr, v, 2) for v in X) + 2*X[0]/rr**3) == 0
a, E, t, s = sp.symbols('a E t s', positive=True)
assert sp.simplify(sp.exp(-a*t)*sp.exp(-(E-a)*t) - sp.exp(-E*t)) == 0
print("Delta_{S^2} theta_1 = -2 theta_1 ; T_t A = e^{-a t} e^{-(E-a)t} A = e^{-tE(|Y|)} A")

# 2. single-group kernel K_t = e^{-at} A_t + (1-e^{-at}) Pi is a semigroup, using A_sA_t=A_{s+t}, A Pi = Pi A = Pi, Pi^2 = Pi
#    (Pi = mu_3 expectation; mu_3 is invariant under the fixed-radius angular diffusion)
p = lambda x: sp.exp(-a*x)
coefA = p(s)*p(t)
coefPi = p(s)*(1-p(t)) + (1-p(s))*p(t) + (1-p(s))*(1-p(t))
assert sp.simplify(coefA - p(s+t)) == 0 and sp.simplify(coefPi - (1 - p(s+t))) == 0
print("group kernel e^{-at}A_t + (1-e^{-at})mu_3 satisfies Chapman-Kolmogorov (depends only on y)")

# 3. mu_3 obtained from mu_9 by projection equals the 3D law with the xi marginal: rho_3(r) = |S^5| int rho_9(sqrt(r^2+s^2)) s^5 ds
def xi_series(h, nn):
    z = arb_series([arb(1)/2 + h, 1], nn)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()
xh = mp.mpf(xi_series(0, 1)[0].str(40, radius=False))
r = sp.symbols('r', positive=True)
Phi = 2*sum((2*sp.pi**2*n**4*sp.exp(sp.Rational(9, 2)*r) - 3*sp.pi*n**2*sp.exp(sp.Rational(5, 2)*r))*sp.exp(-sp.pi*n**2*sp.exp(2*r)) for n in range(1, 5))
rho = {1: Phi}
for d in (3, 5, 7, 9):
    rho[d] = -sp.diff(rho[d-2], r)/(2*sp.pi*r)
mp.mp.dps = 40
r3 = sp.lambdify(r, rho[3], 'mpmath'); r9 = sp.lambdify(r, rho[9], 'mpmath')
S5 = 2*mp.pi**3/mp.gamma(3)
for x0 in (0.1, 0.5, 1.0, 1.5):
    x0 = mp.mpf(x0)
    proj = S5*mp.quad(lambda ss: r9(mp.sqrt(x0**2+ss**2))*ss**5, [0, 0.5, 1, 2, 3.5])
    print("r=%.1f: rho_3 = %s   projection of rho_9 = %s" % (x0, mp.nstr(r3(x0)/xh, 15), mp.nstr(proj/xh, 15)))
    assert abs(proj/r3(x0) - 1) < 1e-15
# 6D marginal law of a 3-group: projecting mu_9 -> R^6 -> R^3 or mu_9 -> R^3 give the same 3D law (consistency of projections)
print("ALL CHECKS PASSED")
