# Independent replay for note 7078151889 (3D xi ground-state density -> local potential; mode-count obstruction)
import sympy as sp
import mpmath as mp
import numpy as np
from scipy.linalg import eigh_tridiagonal
from flint import arb, arb_series, acb, ctx
ctx.prec = 256
mp.mp.dps = 30

def xi_series(h, n):
    z = arb_series([arb(1)/2 + h, 1], n)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()
S = xi_series(0, 5).log()[2]
xi_half = xi_series(0, 1)[0]

# Riemann's Phi: Xi(z) = int Phi(u) e^{izu} du ; f = Phi/xi(1/2) is the 1D marginal density with MGF xi(1/2+h)/xi(1/2)
r = sp.symbols('r', real=True)
NT = 4
Phi = 2*sum((2*sp.pi**2*n**4*sp.exp(sp.Rational(9, 2)*r) - 3*sp.pi*n**2*sp.exp(sp.Rational(5, 2)*r))*sp.exp(-sp.pi*n**2*sp.exp(2*r)) for n in range(1, NT+1))
f = Phi/sp.Float(str(float(xi_half)), 30)
f_m = sp.lambdify(r, Phi, 'mpmath')
xh = mp.mpf(xi_half.str(35, radius=False))
for h in (0, 1, 3):
    # Phi is even; the truncated theta series is only accurate for u >= 0, so integrate over [0, inf)
    I = mp.quad(lambda x: f_m(x)*(mp.exp(h*x) + mp.exp(-h*x)), [0, 0.5, 1, 2, 4])
    ref = mp.mpf(xi_series(arb(h), 1)[0].str(35, radius=False))
    print("int Phi e^{hu} du at h=%d: %s   xi(1/2+h) = %s" % (h, mp.nstr(I, 20), mp.nstr(ref, 20)))
    assert abs(I/ref - 1) < 1e-20
# second moment of f equals 2S
m2 = 2*mp.quad(lambda x: x*x*f_m(x), [0, 0.5, 1, 2, 4])/xh
print("int x^2 f = %s, 2S = %s" % (mp.nstr(m2, 20), (2*S).str(20)))
assert abs(m2 - mp.mpf((2*S).str(35, radius=False))) < 1e-20

# rho_3 = -f'/(2 pi r) ; rho_{d+2} = -(1/(2 pi r)) d/dr rho_d
D = lambda g: -sp.diff(g, r)/(2*sp.pi*r)
fx = Phi
rho = {1: fx}
for d in (3, 5, 7, 9):
    rho[d] = D(rho[d-2])
rho_m = {d: sp.lambdify(r, rho[d], 'mpmath') for d in (3, 5, 7, 9)}
grid = [mp.mpf(k)/100 for k in range(1, 301)]
for d in (3, 5, 7, 9):
    vals = [rho_m[d](x) for x in grid]
    assert all(v > 0 for v in vals), d
    print("rho_%d > 0 on grid r in [0.01, 3.00] (300 points; numerical, not a proof)" % d)
f2 = sp.lambdify(r, sp.diff(Phi, r, 2), 'mpmath')(0)
print("f''(0)*xi(1/2) = %s < 0" % mp.nstr(f2, 15))
assert f2 < 0
# Normalisation of rho_3 in R^3 and identities ||x_i psi||^2 = 2S, <x_i psi, L x_i psi> = int rho = 1
r3 = lambda x: rho_m[3](x)/xh
norm = 4*mp.pi*mp.quad(lambda x: x*x*r3(x), [0, 1, 2, 4])
var = (4*mp.pi/3)*mp.quad(lambda x: x**4*r3(x), [0, 1, 2, 4])
print("int rho_3 = %s ; ||x_i psi||^2 = %s" % (mp.nstr(norm, 20), mp.nstr(var, 20)))
assert abs(norm - 1) < 1e-20 and abs(var - mp.mpf((2*S).str(35, radius=False))) < 1e-20
# L(x_1 psi) = -Delta(x_1 psi) + x_1 Delta psi = -2 d_1 psi  => <x_1psi, L x_1psi> = -2 (4pi/3) int r psi psi' r^2 dr
psi = lambda x: mp.sqrt(r3(x))
dpsi = lambda x: mp.diff(psi, x)
quad_form = mp.re(-2*(4*mp.pi/3)*mp.quad(lambda x: x**3*psi(x)*dpsi(x), [mp.mpf("1e-30"), 0.5, 1, 1.5, 2, 3]))
print("<x_1 psi, L x_1 psi> = %s (claimed 1)" % mp.nstr(quad_form, 15))
assert abs(quad_form - 1) < 1e-12

# Asymptotics: f ~ c e^{r/2} y^2 e^{-y}, psi ~ c' r^{-1/2} e^{r/4} y^{3/2} e^{-y/2}, U ~ pi^2 e^{4r}, y = pi e^{2r}
lrho = sp.log(rho[3])
U_expr = sp.diff(lrho, r, 2)/2 + sp.diff(lrho, r)**2/4 + sp.diff(lrho, r)/r   # Delta psi/psi for radial psi=sqrt(rho)
U_m = sp.lambdify(r, U_expr, 'mpmath')
prev = None
for x in (1, 1.5, 2, 2.5, 3):
    x = mp.mpf(x)
    y = mp.pi*mp.exp(2*x)
    cf = f_m(x)/(mp.exp(x/2)*y**2*mp.exp(-y))
    cp = psi(x)/(x**-0.5*mp.exp(x/4)*y**1.5*mp.exp(-y/2))
    cu = U_m(x)/(mp.pi**2*mp.exp(4*x))
    print("r=%.1f  f/(e^{r/2}y^2e^{-y}) = %s  psi/(...) = %s  U/(pi^2 e^{4r}) = %s" % (x, mp.nstr(cf, 10), mp.nstr(cp, 10), mp.nstr(cu, 10)))
assert abs(cu - 1) < 1e-2
# lower bound B for U over r>0
Ugrid = [U_m(mp.mpf(k)/200) for k in range(1, 801)]
B = -min(Ugrid)
print("min U on grid r in (0,4] = %s  (so B ~ %s)" % (mp.nstr(-B, 10), mp.nstr(B, 10)))

# Numerical (finite-difference) check of the radial l=1 count N_1(k^2) <= 1 + R sqrt(k^2+B)/pi
Rmax = 2.6
n = 7000
hgrid = Rmax/(n+1)
xs = [hgrid*(j+1) for j in range(n)]
Uv = np.array([float(U_m(mp.mpf(x))) for x in xs])
diag = 2/hgrid**2 + 2/np.array(xs)**2 + Uv
off = -np.ones(n-1)/hgrid**2
ev = eigh_tridiagonal(diag, off, eigvals_only=True, select='v', select_range=(-1e9, 400.0**2))
for kk in (50, 100, 200, 400):
    cnt = int(np.sum(ev < kk**2))
    # R: last point where U + 2/r^2 <= k^2
    R = max(x for x, uu in zip(xs, Uv) if uu + 2/x**2 <= kk**2)
    bound = 1 + R*np.sqrt(kk**2 + max(float(B), 0))/np.pi
    print("k=%d  FD count N_1(k^2) = %d  Neumann bound = %.1f  R = %.3f  (1/2)log k = %.3f  (k/2pi)log k = %.1f" % (kk, cnt, bound, R, 0.5*np.log(kk), kk/(2*np.pi)*np.log(kk)))
    assert cnt <= bound
print("lowest FD eigenvalue (should be > 0, ground state is l=0):", ev[0])

# Scalar test: C/M >= gamma_1 sqrt(2S); 1/(gamma_1 sqrt(2S)) < 0.4058 (BCY simple-zero proportion, literature)
g1 = acb.zeta_zeros(1, 1)[0].imag
kk = g1*(2*S).sqrt()
print("gamma_1 sqrt(2S) =", kk.str(15), " 1/that =", (1/kk).str(15))
assert abs(float(kk) - 3.03847234097) < 1e-10
assert abs(float(1/kk) - 0.3291127540) < 1e-10
assert 1/kk < arb("0.4058")
# derivation: support of spectral measure of x_i psi w.r.t. L in [(M g1/C)^2, inf) => 1 >= (M g1/C)^2 * 2S
c = sp.symbols('c', positive=True)  # c = C/M
sol = sp.solve(sp.Eq(1, (sp.Symbol('g')/c)**2*sp.Symbol('V')), c)
print("boundary C/M =", sol)
print("ALL CHECKS PASSED")
