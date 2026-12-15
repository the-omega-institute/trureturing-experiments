# Independent replay for note 7078108994 (probe time constant selects the spectral weight w_L)
import sympy as sp
from flint import arb, arb_series, ctx
ctx.prec = 256

Lam, t, E, M, g, u = sp.symbols('Lambda t E M gamma u', positive=True)
k = Lam*sp.exp(-Lam*t)
# step response = int_0^t k
step = sp.integrate(k.subs(t, sp.Symbol('s')), (sp.Symbol('s'), 0, t))
assert sp.simplify(step - (1 - sp.exp(-Lam*t))) == 0
print("step response:", sp.simplify(step))
# half-rise time
th = sp.solve(sp.Eq(1 - sp.exp(-Lam*t), sp.Rational(1, 2)), t)
assert len(th) == 1 and sp.simplify(th[0] - sp.log(2)/Lam) == 0
print("t_1/2 =", th[0])
# transfer function at frequency E (both signs)
for sgn in (+1, -1):
    kh = sp.integrate(k*sp.exp(-sgn*sp.I*E*t), (t, 0, sp.oo), conds='none')
    assert sp.simplify(kh - Lam/(Lam + sgn*sp.I*E)) == 0
    assert sp.simplify(kh*sp.conjugate(kh) - Lam**2/(Lam**2 + E**2)) == 0
print("|k^(E)|^2 = Lambda^2/(Lambda^2+E^2)")
# at E = M gamma with L = Lambda/M this is w_L(gamma)
L = Lam/M
assert sp.simplify(Lam**2/(Lam**2 + (M*g)**2) - L**2/(L**2 + g**2)) == 0
print("w_L(gamma) = L^2/(gamma^2+L^2) with L = Lambda/M")

# Euclidean covariance of the filtered positive spectrum vs multiplying D by Lambda^2/(Lambda^2+s)
def xi_series(h, n):
    z = arb_series([arb(1)/2 + h, 1], n)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()
S = xi_series(0, 5).log()[2]
def F(h):
    x = xi_series(arb(h), 2)
    return x[1]/(2*arb(h)*S*x[0])
Lv = 16
FL = F(Lv)
def dF_du(h):
    lz = xi_series(arb(h), 3).log(); h = arb(h)
    return (2*h*lz[2] - lz[1])/(4*h**3*S)
KL16 = -arb(Lv)**2*dF_du(Lv)          # K_L at u = L^2 = 256
val = KL16/(1 - FL)
print("normalized filtered readout at 16M (L=16):", val.str(12))
assert abs(float(val) - 0.5750867488) < 1e-10
alt = F(16)*arb(Lv)**2/(arb(Lv)**2 + 256)   # naive D(s)*Lambda^2/(Lambda^2+s), normalized at s=0 (F(0)=1, factor 1)
print("naive multiplied curve at 16M:", alt.str(12), "(differs, as the note states)")
assert abs(float(alt) - float(val)) > 0.1
print("ALL CHECKS PASSED")
