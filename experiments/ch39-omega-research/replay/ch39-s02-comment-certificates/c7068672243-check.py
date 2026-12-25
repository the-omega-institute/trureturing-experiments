# Independent replay for note 7068672243 (rotor representation of the two-node kernel h, finite sampling).
import sys, random, math
import sympy as sp
import numpy as np
from flint import arb, acb, arb_series, ctx
random.seed(0); np.random.seed(0)
ctx.prec = 200
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True); ok &= bool(c)

# --- algebraic identities (per gamma) ---------------------------------------
g, x, y = sp.symbols('gamma x y', positive=True)
th = sp.atan(x/g)
v = lambda X: sp.Matrix([sp.cos(sp.atan(X/g))**2, sp.cos(sp.atan(X/g))*sp.sin(sp.atan(X/g))])
check(sp.simplify(v(x) - sp.Matrix([g**2, g*x])/(g**2+x**2)) == sp.zeros(2, 1), "r*(cos,sin) with theta=arctan(x/gamma), r=cos theta equals (gamma^2, gamma x)/(gamma^2+x^2)")
vx = sp.Matrix([g**2, g*x])/(g**2+x**2); vy = sp.Matrix([g**2, g*y])/(g**2+y**2)
dot = sp.simplify(vx.dot(vy))
# weight p_gamma = m/(S gamma^2): gamma^{-2} * dot  should equal  (x/(g^2+x^2)+y/(g^2+y^2))/(x+y)
check(sp.simplify(dot/g**2 - (x/(g**2+x**2) + y/(g**2+y**2))/(x+y)) == 0,
      "gamma^-2 v(x).v(y) = (x/(g^2+x^2)+y/(g^2+y^2))/(x+y)  =>  K(x,y) = (x A(x)+y A(y))/((x+y) S), K(x,x)=A(x)/S=F(x^2)")
check(sp.simplify(vx.dot(vx)/g**2 - 1/(g**2+x**2)) == 0, "K(x,x) per-gamma term = 1/(gamma^2+x^2)")
# each sample contribution in (0,1]
mx = 0
for _ in range(20000):
    G = random.uniform(1, 1e4); X = random.uniform(0, 1e4); Y = random.uniform(0, 1e4)
    val = G*G*(G*G+X*Y)/((G*G+X*X)*(G*G+Y*Y)); mx = max(mx, val)
    assert 0 < val <= 1 + 1e-12
check(True, f"sample contribution v(x).v(y) in (0,1] on 20000 random draws (max {mx:.6f})")

# --- kernel numerics -----------------------------------------------------------
def xi_logderiv(s):
    z = arb_series([s, 1], 2).zeta()
    return 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + z[1]/z[0]
t = arb_series([arb(1)/2, 1], 3)
xs = t*(t-1)*(-(t*arb.pi().log())/2).exp()*(t/2).gamma()*t.zeta()/2
S = xs[2]/xs[0]
A = lambda X: S if X == 0 else xi_logderiv(arb(1)/2 + X)/(2*arb(X))
F = lambda X: A(X)/S    # F(X^2)
F16, F64 = F(4), F(8)
h2 = (4*F16 + 8*F64)**2/(144*F16*F64)
print("     F(16) =", F16.str(20), " F(64) =", F64.str(20), " h(4,8)^2 =", h2.str(20))
check(abs(h2 - arb('0.98030844377278')) < arb('1e-14'), "h(4,8)^2 ~ 0.98030844377278")
check(abs(F16 - arb('0.97574664287067')) < arb('1e-14'), "F(16) ~ 0.97574664287067")
# cross-check F(16) with a zero sum (first 3000 zeros, crude tail)
zs = [z.imag for z in acb.zeta_zeros(1, 3000)]
sA = sum(1/(gg*gg + 16) for gg in zs); s0 = sum(1/(gg*gg) for gg in zs)
print("     zero-sum truncated F(16) approx", (sA/s0).str(8), "(tail-dominated difference expected ~1e-4)")

# h(x,y) -> 0 as y -> infinity for fixed x
hv = []
for e in range(2, 13, 2):
    Y = 10**e
    hv.append((A(4)*4 + A(Y)*Y)/((4+Y)*(A(4)*A(Y)).sqrt()))
print("     h(4,10^k), k=2..12:", [hh.str(6) for hh in hv])
check(all(hv[i+1] < hv[i] for i in range(len(hv)-1)) and hv[-1] < arb('0.01'), "h(4,y) decreasing toward 0 as y grows")

# --- normalisation error bound and Hoeffding sample size -------------------------
viol = 0
for _ in range(20000):
    mdim = random.randint(2, 6)
    Bm = np.random.randn(mdim, 4); Kt = Bm @ Bm.T + 0.1*np.eye(mdim)
    f = min(np.diag(Kt)); delta = random.uniform(0, 0.999)*f
    E = np.random.uniform(-delta, delta, (mdim, mdim)); E = (E + E.T)/2; E = np.clip(E, -delta, delta)
    Kh = Kt + E
    H = Kt/np.sqrt(np.outer(np.diag(Kt), np.diag(Kt)))
    Hh = Kh/np.sqrt(np.outer(np.diag(Kh), np.diag(Kh)))
    if np.max(np.abs(Hh)) > 1 + 1e-12: continue   # bound used |Hhat|<=1 (true when Khat PSD)
    if np.max(np.abs(Hh - H)) > 2*delta/f + 1e-12: viol += 1
check(viol == 0, "|Hhat-H| <= 2 delta/f whenever |Khat-K|<=delta<f and |Hhat|<=1 (20000 random tests)")
n_, m_, a_, eta, f_ = sp.symbols('n m alpha eta f', positive=True)
delta = eta*f_/2
bound = m_*(m_+1)/2*2*sp.exp(-2*n_*delta**2)
nmin = 2*sp.log(m_*(m_+1)/a_)/(eta**2*f_**2)
check(sp.simplify(bound.subs(n_, nmin) - a_) == 0, "Hoeffding+union: n = 2 log(m(m+1)/alpha)/(eta^2 f^2) makes failure prob exactly alpha")
# rank <= 2n of empirical matrix
nodes = [0.0, 2.0, 5.0, 11.0, 30.0, 80.0, 200.0]; gs = [float(z) for z in zs[:50]]
wts = np.array([1/gg**2 for gg in gs]); wts /= wts.sum()
for nsamp in (1, 2, 3):
    smp = np.random.choice(gs, nsamp, p=wts)
    V = np.array([[ [gg*gg/(gg*gg+X*X), gg*X/(gg*gg+X*X)] for gg in smp] for X in nodes]).reshape(len(nodes), -1)
    Kh = V @ V.T / nsamp
    check(np.linalg.matrix_rank(Kh, tol=1e-12) <= 2*nsamp and min(np.linalg.eigvalsh(Kh)) > -1e-12, f"n={nsamp} samples: empirical K PSD, rank {np.linalg.matrix_rank(Kh, tol=1e-12)} <= {2*nsamp}")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
