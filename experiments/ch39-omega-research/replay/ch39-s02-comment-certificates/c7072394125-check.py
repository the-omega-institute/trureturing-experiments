# Independent replay for note 7072394125 (five arithmetic nodes + ten coherent sum sources).
# L(x) = sum_{gamma>0} m/(x^2+gamma^2) is computed from log xi via lgamma/log-zeta power series
# (rigorous arb), and cross-checked with mpmath (digamma + zeta derivative, and numerical Taylor at 0).
from itertools import combinations, product
from fractions import Fraction
from flint import arb, arb_series, ctx
import mpmath as mp
import numpy as np

ctx.prec = 256
ctx.cap = 6

def logxi_series(x, n):
    """Taylor coefficients of log xi(1/2 + x + z) in z, up to z^(n-1)."""
    s = arb_series([arb(1) / 2 + arb(x), 1], n)
    one_minus_s = 1 - s
    zeta = s.zeta()
    sgn_z = -1 if zeta.coeffs()[0] < 0 else 1
    sgn_s1 = -1 if (s - 1).coeffs()[0] < 0 else 1
    lx = (s.log() + (sgn_s1 * (s - 1)).log() - arb(2).log() - s * arb.pi().log() / 2
          + (s / 2).lgamma() + (sgn_z * zeta).log())
    return lx.coeffs()

def L(x):
    if x == 0:
        return logxi_series(0, 3)[2]          # z^2 coefficient = sum m/gamma^2
    return logxi_series(x, 2)[1] / (2 * arb(x))  # (log xi)'(1/2+x) / (2x)

mp.mp.dps = 60
def L_mp(x):
    if x == 0:
        xi = lambda s: s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)
        t = mp.taylor(xi, mp.mpf(1) / 2, 2)
        return t[2] / t[0]
    s = mp.mpf(x) + mp.mpf(1) / 2
    d = 1 / s + 1 / (s - 1) - mp.log(mp.pi) / 2 + mp.digamma(s / 2) / 2 + mp.zeta(s, derivative=1) / mp.zeta(s)
    return d / (2 * x)

X = [0, 10**3, 10**6, 10**9, 10**12]
Ls = [L(x) for x in X]
for x, l in zip(X, Ls):
    lm = L_mp(x)
    rel = abs(mp.mpf(l.mid().str(50, radius=False)) - lm) / lm
    print(f"L({x}) = {l.str(25)}  (mpmath rel diff {mp.nstr(rel, 3)})")
    assert rel < 1e-25

# sanity: partial zero sum for L(0) approaches arb value (tail ~ log T/(2 pi T))
gs = [mp.zetazero(k).imag for k in range(1, 101)]
part = sum(1 / g**2 for g in gs)
T = gs[-1]
tail = mp.quad(lambda t: mp.log(t / (2 * mp.pi)) / (2 * mp.pi) / t**2, [T, mp.inf])
print(f"L(0) from 100 zeros + smooth tail = {mp.nstr(part + tail, 10)}  vs arb {Ls[0].str(10)}")
assert abs(part + tail - mp.mpf(Ls[0].mid().str(30, radius=False))) < 2e-4

def Hij(i, j):
    xi, xj, li, lj = X[i], X[j], Ls[i], Ls[j]
    return (arb(xi) * li + arb(xj) * lj) / ((arb(xi) + arb(xj)) * (li * lj).sqrt())

# check the H formula against the direct pair sum for a toy spectrum (exact rationals)
toy = [(Fraction(3), 2), (Fraction(5), 1), (Fraction(11), 3)]
def Ltoy(x): return sum(Fraction(m) / (x * x + g * g) for g, m in toy)
for x, y in [(Fraction(1), Fraction(2)), (Fraction(0), Fraction(7)), (Fraction(5, 3), Fraction(1, 9))]:
    lhs_num = sum(m * (x * y + g * g) / ((x * x + g * g) * (y * y + g * g)) for g, m in toy)
    rhs_num = (x * Ltoy(x) + y * Ltoy(y)) / (x + y)
    assert lhs_num == rhs_num
print("pair-sum identity sum m(xy+g^2)/((x^2+g^2)(y^2+g^2)) = (xL(x)+yL(y))/(x+y): exact on toy spectrum")

pairs = list(combinations(range(5), 2))
H = {p: Hij(*p) for p in pairs}
for p in pairs:
    assert 0 < H[p] < 1
    print(f"H{p} = {H[p].str(20)}")
SH = sum(H.values())
print("sum H_ij =", SH.str(20))
assert arb('0.448710272053078') < SH < arb('0.448710272053080')

# probability table p(eps) and moments, in floats from midpoints plus exact rational check
Hm = {p: Fraction(H[p].mid().str(40, radius=False)) for p in pairs}
tot = Fraction(0)
mom = {p: Fraction(0) for p in pairs}
minp = None
for eps in product([-1, 1], repeat=5):
    pe = Fraction(1, 32) * (1 + sum(Hm[(i, j)] * eps[i] * eps[j] for i, j in pairs))
    minp = pe if minp is None else min(minp, pe)
    tot += pe
    for (i, j) in pairs:
        mom[(i, j)] += pe * eps[i] * eps[j]
assert tot == 1 and all(mom[p] == Hm[p] for p in pairs) and minp > 0
print(f"p(eps) normalised, E eps_i eps_j = H_ij exactly, min p = {float(minp):.6f} > 0")

r2 = arb(2).sqrt()
D = sum(((2 + 2 * h).sqrt() - r2) ** 2 for h in H.values())
print("D =", D.str(20))
assert arb('0.031033094894009') < D < arb('0.031033094894011')

B = arb(5) / (4 * (1 + r2) ** 2)
print("B = 5/(4(1+sqrt2)^2) =", B.str(20))
assert arb('0.214466094067261') < B < arb('0.214466094067263')
delta = (B - D) / (20 * (2 + 4 * r2))
print("delta lower bound =", delta.str(20))
assert delta > arb('0.00119783525450')

# Check of the per-pair identity ||v_i+v_j-sqrt2 z_ij||^2 = (sqrt(2+2H)-sqrt2)^2 with explicit vectors
Hmat = np.eye(5)
for (i, j), h in H.items():
    Hmat[i, j] = Hmat[j, i] = float(h.mid())
ev = np.linalg.eigvalsh(Hmat)
print("eigenvalues of 5x5 H:", ev)
assert ev.min() > 0
V = np.linalg.cholesky(Hmat).T   # columns v_i
Dnum = 0.0
for (i, j) in pairs:
    z = (V[:, i] + V[:, j]) / np.sqrt(2 + 2 * Hmat[i, j])
    Dnum += np.linalg.norm(V[:, i] + V[:, j] - np.sqrt(2) * z) ** 2
assert abs(Dnum - float(D.mid())) < 1e-12
print("explicit-vector D agrees:", Dnum)

# The quoted mixture bound D_mix >= 5/(4(1+sqrt2)^2) for unit vectors in R^4:
# per pair min_w ||u_i+u_j-sqrt2 w||^2 = (sqrt(2+2g)-sqrt2)^2 = 2g^2/(sqrt(1+g)+1)^2 >= 2g^2/(1+sqrt2)^2,
# and the Welch/frame bound gives sum_{i<j} g_ij^2 >= (n^2/d - n)/2 = 5/8 for n=5, d=4.
# Numerical minimisation (random restarts) must not go below B.
rng = np.random.default_rng(1)
from scipy.optimize import minimize
def obj(flat):
    U = flat.reshape(5, 4)
    U = U / np.linalg.norm(U, axis=1, keepdims=True)
    G = U @ U.T
    return sum((np.sqrt(max(2 + 2 * G[i, j], 0)) - np.sqrt(2)) ** 2 for i, j in pairs)
best = min(minimize(obj, rng.normal(size=20), method='BFGS').fun for _ in range(40))
print(f"numerical min over 5 unit vectors in R^4 of sum (sqrt(2+2g)-sqrt2)^2 = {best:.6f} >= B = {float(B.mid()):.6f}")
assert best >= float(B.mid()) - 1e-9
print("ALL CHECKS PASSED")
