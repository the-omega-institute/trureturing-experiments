# Independent replay for note 7076750829 (three-component grouping, cross-group covariance, joint bias test)
from flint import arb, arb_series, acb, ctx
from fractions import Fraction as Fr
import sympy as sp
ctx.prec = 256

def xi_series(h, n):
    """Taylor series in t of xi(1/2+h+t), xi(s)=s(s-1)/2 pi^{-s/2} Gamma(s/2) zeta(s)."""
    z = arb_series([arb(1)/2 + h, 1], n)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()

def close(x, ref, tol):
    return abs(float(x) - ref) < tol

# 1. log Z(h)=log xi(1/2+h)-log xi(1/2). Its Taylor coefficients: [h^2]=S, [h^4]=-A/2 by the pairing product.
Z = xi_series(0, 7)
logZ = Z.log()
S = logZ[2]
A = -2*logZ[4]
assert logZ[1].contains(0) and logZ[3].contains(0) and logZ[5].contains(0)
print("S = sum m/gamma^2 =", S.str(20))
print("A = sum m/gamma^4 =", A.str(20))

# cross-check S and A by summing over zeros (non-rigorous tail approximation from Riemann-von Mangoldt density)
import mpmath as mp
NZ = 3000
g = [float(q.imag) for q in acb.zeta_zeros(1, NZ)]
H = (g[-1] + g[-2])/2   # cut between the last two computed zeros; NZ-1 zeros lie below H
Ns = lambda t: t/(2*mp.pi)*mp.log(t/(2*mp.pi*mp.e)) + mp.mpf(7)/8   # smooth Riemann-von Mangoldt count
def tail(k):  # sum_{gamma>H} gamma^-k = -N(H)/H^k + k*int_H^inf N(t) t^{-k-1} dt, N(H)=NZ-1, N~Ns beyond H
    return -(NZ-1)/H**k + k*mp.quad(lambda t: Ns(t)/t**(k+1), [H, mp.inf])
S_zero = sum(1/y**2 for y in g[:-1]) + float(tail(2))
A_zero = sum(1/y**4 for y in g[:-1]) + float(tail(4))
print("S from zeros (approx) =", S_zero, " A from zeros =", A_zero)
assert close(S, S_zero, 2e-9) and close(A, A_zero, 1e-12)

# 2. Moments: mu2 = 2!*[h^2]Z/Z0, mu4 = 4!*[h^4]Z/Z0 computed from Z itself (not from log)
mu2 = 2*Z[2]/Z[0]
mu4 = 24*Z[4]/Z[0]
print("mu2 =", mu2.str(20), " 2S =", (2*S).str(20))
assert (mu2 - 2*S).contains(0)
k4 = mu4 - 3*mu2**2
print("kappa4 =", k4.str(20), " -12A =", (-12*A).str(20))
assert (k4 + 12*A).contains(0)

# 3. Isotropy: rotate by 45 degrees in the (1,2) plane; odd mixed moments vanish by reflection.
m4, c22 = sp.symbols('m4 c22')
# E((X1+X2)/sqrt2)^4 = (E X1^4 + 6 E X1^2X2^2 + E X2^4)/4 must equal m4
sol = sp.solve(sp.Eq((m4 + 6*c22 + m4)/4, m4), c22)
assert sol == [m4/3]
print("isotropy: E[X1^2 X2^2] =", sol[0])

# 4. relative covariance of |B|^2,|C|^2 for two different groups of 3
cov = 9*(mu4/3 - mu2**2)
rel = cov/((3*mu2)**2)
print("relative covariance =", rel.str(22), "  -A/S^2 =", (-A/S**2).str(22))
assert (rel + A/S**2).contains(0) or abs(rel + A/S**2) < arb(10)**-60
assert close(rel, -0.0696323806096908695, 1e-17)
# Pearson: Var|B|^2 = 3 Var(X^2) + 6 Cov(X1^2,X2^2)
varB = 3*(mu4 - mu2**2) + 6*(mu4/3 - mu2**2)
pear = cov/varB
print("Pearson =", pear.str(22))
assert close(pear, -0.126463448333459954, 1e-17)

# 5. Joint bias test ratio Z(h/sqrt2)^2/Z(h)
xi0 = xi_series(0, 1)[0]
claimed = {4: 1.00224283726426663, 8: 1.03101164735767311, 16: 1.36115613604067938}
for h in (4, 8, 16):
    hh = arb(h)
    r = xi_series(hh/arb(2).sqrt(), 1)[0]**2/(xi0*xi_series(hh, 1)[0])
    # zero-product cross check (first NZ zeros, approximate)
    prod = mp.mpf(1)
    for y in g:
        x = (h/y)**2
        prod *= (1 + x/2)**2/(1 + x)
    print("h=%d ratio(Arb) = %s   zero-product(3000 zeros) = %s" % (h, r.str(20), mp.nstr(prod, 15)))
    assert r > 1
    assert close(r, claimed[h], 1e-15)
    assert abs(float(r) - float(prod)) < 1e-6
print("h=16 relative difference = %.4f" % (float(r) - 1))
assert abs(float(r) - 1 - 0.361) < 5e-4
# termwise positivity: (1+x/2)^2 - (1+x) = x^2/4 > 0
x = sp.symbols('x', positive=True)
assert sp.expand((1+x/2)**2 - (1+x)) == x**2/4
print("termwise factor (1+x/2)^2/(1+x) - 1 = x^2/(4(1+x)) > 0")
print("ALL CHECKS PASSED")
