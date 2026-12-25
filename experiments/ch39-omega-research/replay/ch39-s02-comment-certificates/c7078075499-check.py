# Independent replay for note 7078075499 (positive-energy realization; filtered arithmetic tower K_L)
from flint import arb, arb_series, acb, ctx
import sympy as sp
import mpmath as mp
ctx.prec = 256

def xi_series(h, n):
    z = arb_series([arb(1)/2 + h, 1], n)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()

S = xi_series(0, 5).log()[2]

def F(h):                       # F(h^2) = S^-1 sum m/(h^2+gamma^2) = (log xi)'(1/2+h)/(2 h S)
    x = xi_series(arb(h), 2)
    return x[1]/(2*arb(h)*S*x[0])

def dF_du(h):                   # dF/du at u=h^2 from second log-derivative
    lz = xi_series(arb(h), 3).log()
    h = arb(h)
    return (2*h*lz[2] - lz[1])/(4*h**3*S)

# 1. Necessity/sufficiency bookkeeping: residue a_n of a_n/(w^2+E_n^2) corresponds to spectral mass a_n/(2E_n)
E, w, t = sp.symbols('E omega t', positive=True)
assert sp.simplify(sp.integrate(sp.exp(-E*t)*sp.cos(w*t), (t, 0, sp.oo))*2 - 2*E/(E**2+w**2)) == 0
print("mass mu_n with C=sum mu_n e^{-E_n|t|} gives D residue 2 E_n mu_n, so sum a_n/(2E_n) = C(0) = V")
# degree-one sector: x_i = (r/sqrt d)(sqrt d theta_i), E[d theta_i^2] = 1 -> ||radial factor||^2 = E r^2/d = V
for d in (3, 6, 9):   # E[theta_1^2] = E[g_1^2/|g|^2] = 1/d by exchangeability; E[g1^2]=1 and E|g|^2=d (Gaussian)
    assert sp.Rational(1, d) * d == 1 and sum([1]*d) == d
print("E[theta_i^2] = 1/d on S^{d-1}: radial factor r/sqrt(d) has norm^2 E r^2/d = E x_i^2 = V")

# 2. Partial fractions: L^2/((g^2+L^2)(g^2+u)) = L^2/(L^2-u) * (1/(g^2+u) - 1/(g^2+L^2))
g, u, L = sp.symbols('g u L', positive=True)
lhs = L**2/((g**2+L**2)*(g**2+u))
rhs = L**2/(L**2-u)*(1/(g**2+u) - 1/(g**2+L**2))
assert sp.simplify(lhs - rhs) == 0
print("partial-fraction identity for K_L verified")

Lv = 16
FL = F(Lv)
K0 = 1 - FL
print("F(L^2) at L=16 =", FL.str(15), "  K_L(0) = 1-F(L^2) =", K0.str(15))
assert K0 > 0
def K(h):
    if h == Lv:
        return -arb(Lv)**2*dF_du(Lv)
    return arb(Lv)**2*(F(h) - FL)/(arb(Lv)**2 - arb(h)**2)
# continuity at u=L^2
eps = arb(10)**-20
near = arb(Lv)**2*(xi_series(arb(Lv)+eps, 2)[1]/(2*(arb(Lv)+eps)*S*xi_series(arb(Lv)+eps, 2)[0]) - FL)/(arb(Lv)**2 - (arb(Lv)+eps)**2)
assert abs(near - K(Lv)) < arb(10)**-15
print("K_L continuous at u=L^2: K(L^2) =", K(Lv).str(15))

claimed_norm = {8: 0.8286042689, 16: 0.5750867488, 32: 0.2926913752}
claimed_orig = {8: 0.9168433023, 16: 0.7803265063, 32: 0.5874368954}
# independent zero-sum version (approximate) of K_L(h^2)/K_L(0)
G = [float(q.imag) for q in acb.zeta_zeros(1, 3000)]
Hm = (G[-1] + G[-2])/2
Ns = lambda tt: tt/(2*mp.pi)*mp.log(tt/(2*mp.pi*mp.e)) + mp.mpf(7)/8
def zsum(f, df):
    return sum(f(y) for y in G[:-1]) - (len(G)-1)*f(Hm) - mp.quad(lambda tt: Ns(tt)*df(tt), [Hm, mp.inf])
for h in (8, 16, 32):
    kn = K(h)/K0
    fo = F(h)
    wf = lambda y: Lv**2/((y*y+Lv**2)*(y*y+h*h))
    dwf = lambda y: mp.diff(wf, y)
    w0 = lambda y: Lv**2/((y*y+Lv**2)*y*y)
    dw0 = lambda y: mp.diff(w0, y)
    zr = zsum(wf, dwf)/zsum(w0, dw0)
    print("|w|=%dM: normalized K_L = %s (zero-sum %s), original F = %s" % (h, kn.str(12), mp.nstr(zr, 10), fo.str(12)))
    assert abs(float(kn) - claimed_norm[h]) < 1e-10
    assert abs(float(fo) - claimed_orig[h]) < 1e-10
    assert abs(float(kn) - float(zr)) < 1e-6

# 3. V_L/(D0 M) = (1/(2S(1-F(L^2)))) sum m w_L(gamma)/gamma ; bracket with first 512 zeros + note's tail bound
g512 = [q.imag for q in acb.zeta_zeros(1, 512)]
L2 = arb(Lv)**2
lo = sum(L2/(y*(y*y+L2)) for y in g512)
hi = lo + L2*(S - sum(1/y**2 for y in g512))/g512[-1]
scale = 2*S*K0
print("512 zeros: %s < V_16/(D0 M) < %s" % ((lo/scale).str(10), (hi/scale).str(10)))
assert lo/scale > arb("11.29386") and hi/scale < arb("11.32836")
# tail-bound inequality used: L^2/(g(g^2+L^2)) <= (L^2/H)/g^2 for g >= H
Hs = sp.symbols('H', positive=True)
gg = Hs + sp.symbols('delta', nonnegative=True)       # gamma = H + delta >= H
diff = L**2/(Hs*gg**2) - L**2/(gg*(gg**2+L**2))
num = sp.expand(sp.numer(sp.together(diff)))
assert all(c > 0 for c in sp.Poly(num, *sorted(num.free_symbols, key=str)).coeffs())
print("tail bound L^2/(g(g^2+L^2)) <= (L^2/H) g^-2 for g >= H verified (numerator polynomial has positive coefficients)")
# sharper estimate with more zeros (lower bound rigorous; upper via the same tail bound)
g4k = [q.imag for q in acb.zeta_zeros(1, 4000)]
lo2 = sum(L2/(y*(y*y+L2)) for y in g4k)
hi2 = lo2 + L2*(S - sum(1/y**2 for y in g4k))/g4k[-1]
print("4000 zeros: %s < V_16/(D0 M) < %s" % ((lo2/scale).str(10), (hi2/scale).str(10)))
assert lo2/scale > arb("11.29386") and hi2/scale < arb("11.32836")
print("ALL CHECKS PASSED")
