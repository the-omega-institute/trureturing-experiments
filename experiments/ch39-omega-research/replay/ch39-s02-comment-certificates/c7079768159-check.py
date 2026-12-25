# Independent replay for note 7079768159 (can one 3-component group be Markov on its own?)
import itertools, random
from fractions import Fraction as Fr
import sympy as sp
from flint import arb, arb_series, ctx
ctx.prec = 256
random.seed(12345)

# 1. Hilbert identity <g,(P T_2t P - (P T_t P)^2) g> = ||(I-P) T_t g||^2, exact on a finite reversible chain.
Ys, Zs = range(3), range(2)
states = [(y, z) for y in Ys for z in Zs]
n = len(states)
pi = [Fr(random.randint(1, 9)) for _ in states]
tot = sum(pi); pi = [p/tot for p in pi]
W = [[Fr(0)]*n for _ in range(n)]
for i in range(n):
    for j in range(i+1, n):
        W[i][j] = W[j][i] = Fr(random.randint(0, 5), 97)*min(pi[i], pi[j])   # symmetric flows pi_i P_ij
P = [[W[i][j]/pi[i] for j in range(n)] for i in range(n)]
for i in range(n):
    P[i][i] = 1 - sum(P[i][j] for j in range(n) if j != i)
    assert P[i][i] >= 0
def apply(K, f): return [sum(K[i][j]*f[j] for j in range(n)) for i in range(n)]
def ip(f, h): return sum(pi[i]*f[i]*h[i] for i in range(n))
def condY(f):  # conditional expectation given y (orthogonal projection in L^2(pi))
    out = []
    for (y, z) in states:
        idx = [k for k, s in enumerate(states) if s[0] == y]
        out.append(sum(pi[k]*f[k] for k in idx)/sum(pi[k] for k in idx))
    return out
for trial in range(5):
    gy = {y: Fr(random.randint(-5, 5)) for y in Ys}
    g = [gy[s[0]] for s in states]
    Tg = apply(P, g)
    lhs = ip(g, condY(apply(P, Tg))) - ip(g, condY(apply(P, condY(Tg))))
    res = [a - b for a, b in zip(Tg, condY(Tg))]
    rhs = ip(res, res)
    # probabilistic form: E[g(Y_-1) g(Y_1)] - E[ E[g(Y_-1)|Y_0] E[g(Y_1)|Y_0] ] via explicit three-time path law
    j3 = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                pr = pi[a]*P[a][b]*P[b][c]
                key = (states[a][0], states[b][0], states[c][0])
                j3[key] = j3.get(key, 0) + pr
    E = 0
    for y0 in Ys:
        m = sum(p for k, p in j3.items() if k[1] == y0)
        if m == 0: continue
        e1 = sum(p*gy[k[0]] for k, p in j3.items() if k[1] == y0)/m
        e2 = sum(p*gy[k[2]] for k, p in j3.items() if k[1] == y0)/m
        e12 = sum(p*gy[k[0]]*gy[k[2]] for k, p in j3.items() if k[1] == y0)/m
        E += m*(e12 - e1*e2)
    assert lhs == rhs == E
    print("trial %d: lhs = rhs = E Cov(g(Y_-1),g(Y_1)|Y_0) = %s" % (trial, lhs))

# 2. Equivariant generator, single-axis stationarity: (kappa-b)mu2 = a, (kappa-3b)mu4 = 3 a mu2
x, a, b, kap, m2, m4 = sp.symbols('x a b kappa mu2 mu4')
Lx = lambda f: (a + b*x**2)*sp.diff(f, x, 2) - kap*x*sp.diff(f, x)
E2 = sp.expand(Lx(x**2)).subs({x**2: m2})  # 2a + (2b-2kappa) x^2
EL2 = sp.Poly(sp.expand(Lx(x**2)), x).all_coeffs()
EL4 = sp.Poly(sp.expand(Lx(x**4)), x).all_coeffs()
eq2 = EL2[0]*m2 + EL2[2]           # coefficients of x^2, x^0
eq4 = EL4[0]*m4 + EL4[2]*m2        # coefficients of x^4, x^2
assert sp.expand(eq2 - (-2*((kap - b)*m2 - a))) == 0
assert sp.expand(eq4 - (-4*((kap - 3*b)*m4 - 3*a*m2))) == 0
sol = sp.solve([eq2, eq4], [m2, m4], dict=True)[0]
kurt = sp.simplify(sol[m4]/sol[m2]**2)
assert sp.simplify(kurt - 3*(kap - b)/(kap - 3*b)) == 0
assert sp.simplify(kurt - 3 - 6*b/(kap - 3*b)) == 0
print("stationary moments: mu4/mu2^2 =", kurt, "= 3 + 6b/(kappa-3b) >= 3 when b>=0, kappa>3b")

# 3. actual standardized fourth moment of the xi scale law: 3 - 3A/S^2
def xi_series(h, nn):
    z = arb_series([arb(1)/2 + h, 1], nn)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()
Zs_ = xi_series(0, 7)
mu2 = 2*Zs_[2]/Zs_[0]; mu4 = 24*Zs_[4]/Zs_[0]
k = mu4/mu2**2
lz = Zs_.log(); S = lz[2]; A = -2*lz[4]
print("mu4/mu2^2 =", k.str(15), "  3-3A/S^2 =", (3 - 3*A/S**2).str(15))
assert abs(float(k) - 2.79110285817) < 1e-11 and k < 3 and A > 0

# 4. Generator of (Y, U=|Z|^2) for d = 6, 9 by direct differentiation of a test polynomial
for mdim in (3, 6):
    ys = sp.symbols('y1:4'); zs = sp.symbols('z1:%d' % (mdim+1))
    X = list(ys) + list(zs)
    u = sp.Symbol('u')
    aa, bb, cc = sp.symbols('a b c')
    terms = [m for m in itertools.product(range(3), repeat=4) if sum(m) <= 3]
    coeffs = {m: random.randint(-4, 4) for m in terms}
    gpoly = sum(cv*ys[0]**m[0]*ys[1]**m[1]*ys[2]**m[2]*u**m[3] for m, cv in coeffs.items())
    U = sum(zz**2 for zz in zs)
    G = gpoly.subs(u, U)
    full = sum((aa*(1 if i == j else 0) + bb*X[i]*X[j])*sp.diff(G, X[i], X[j]) for i in range(len(X)) for j in range(len(X))) \
        + cc*sum(X[i]*sp.diff(G, X[i]) for i in range(len(X)))
    yv = sp.Matrix(ys)
    claimed = sum((aa*(1 if i == j else 0) + bb*ys[i]*ys[j])*sp.diff(gpoly, ys[i], ys[j]) for i in range(3) for j in range(3)) \
        + cc*sum(ys[i]*sp.diff(gpoly, ys[i]) for i in range(3)) \
        + 4*bb*u*sum(ys[i]*sp.diff(gpoly, ys[i], u) for i in range(3)) \
        + 4*u*(aa + bb*u)*sp.diff(gpoly, u, 2) + (2*mdim*aa + 2*(bb + cc)*u)*sp.diff(gpoly, u)
    assert sp.expand(full - claimed.subs(u, U)) == 0
    print("(Y,U) generator formula verified for d = %d (m = %d)" % (3 + mdim, mdim))

# 5. Resampling jump process: kernel e^{-lt} delta_y + (1-e^{-lt}) mu3 satisfies Chapman-Kolmogorov
l, s, t = sp.symbols('lambda s t', positive=True)
p = lambda tt: sp.exp(-l*tt)        # weight on delta
# compose: delta weight p(s)p(t); mu3 weight 1 - p(s)p(t) (mu3 is invariant)
assert sp.simplify(p(s)*p(t) - p(s + t)) == 0
print("resample kernel semigroup law verified")
print("ALL CHECKS PASSED")
