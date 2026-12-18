# Independent replay for note 7071301055 (error of the finite nearest-neighbour chain for all u >= 0).
# The identity and bound hold for any positive measure on [0,T]; we test them on the measure
# mu = (1/S_N) sum_{n<=N} gamma_n^{-2} delta_{gamma_n^{-2}} built from the first N zeta zeros, with mpmath.
import sys
import mpmath as mp
mp.mp.dps = 80
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True); ok &= bool(c)
N = 150
gam = [mp.zetazero(n).imag for n in range(1, N+1)]
x = [1/g**2 for g in gam]; w = [1/g**2 for g in gam]; Sw = sum(w); w = [wi/Sw for wi in w]
T = 1/gam[0]**2
# Stieltjes procedure -> Jacobi coefficients a_k (diag), b_k (off-diag)
nmax = 8
a, b = [], []
p_prev = [mp.mpf(0)]*N; p = [mp.mpf(1)]*N
nrm_prev = None
for kk in range(nmax+1):
    nrm = sum(wi*pi*pi for wi, pi in zip(w, p))
    ak = sum(wi*xi*pi*pi for wi, xi, pi in zip(w, x, p))/nrm
    a.append(ak)
    if kk > 0: b.append(mp.sqrt(nrm/nrm_prev))
    bk2 = (nrm/nrm_prev) if kk > 0 else 0
    p_new = [(xi-ak)*pi - bk2*pp for xi, pi, pp in zip(x, p, p_prev)]
    p_prev, p, nrm_prev = p, p_new, nrm
F = lambda u: sum(wi/(1+u*xi) for wi, xi in zip(w, x))
def Jn(n):
    J = mp.matrix(n, n)
    for i in range(n):
        J[i, i] = a[i]
        if i+1 < n: J[i, i+1] = J[i+1, i] = b[i]
    return J
def Fn(u, n): return mp.inverse(mp.eye(n) + u*Jn(n))[0, 0]
def Hn(t, n): return mp.det(t*mp.eye(n) - Jn(n))
worst_ratio = 0; ident_err = 0; pos = True
for n in range(1, 7):
    # orthogonality norm: int H_n^2 dmu = (b_1...b_n)^2
    nrm = sum(wi*Hn(xi, n)**2 for wi, xi in zip(w, x))
    prodb = mp.fprod(b[:n])**2
    check(abs(nrm/prodb - 1) < mp.mpf(10)**-40, f"n={n}: int H_n^2 dmu = (b_1..b_n)^2 = {mp.nstr(prodb, 12)}")
    for u in [mp.mpf(v) for v in ('0.01', '1', '30', '200', '1000', '1e4', '1e6')]:
        lhs = F(u) - Fn(u, n)
        rhs = sum(wi*Hn(xi, n)**2/(1+u*xi) for wi, xi in zip(w, x))/Hn(-1/u, n)**2
        ident_err = max(ident_err, abs(lhs/rhs - 1))
        pos &= lhs > 0
        eta = u*T/(2+u*T)
        worst_ratio = max(worst_ratio, lhs/(2*eta**(2*n)))
check(ident_err < mp.mpf(10)**-15, f"F - F_n = int H_n^2/(1+ut) dmu / H_n(-1/u)^2 (max rel. err {mp.nstr(ident_err, 3)})")
check(pos, "F - F_n > 0 for all tested n, u")
check(worst_ratio <= 1, f"F - F_n <= 2 (uT/(2+uT))^(2n) (max ratio to bound {mp.nstr(worst_ratio, 6)})")
# polynomial claim: (H(-1/u)^2 - H(t)^2)/(1+ut) has degree 2n-1 in t
t, uu = mp.mpf('0.37'), mp.mpf('2.5')
import sympy as sp
ts, us_ = sp.symbols('t u')
for n in (1, 2, 3):
    J = sp.Matrix(n, n, lambda i, j: sp.Rational(1, 7+i) if i == j else (sp.Rational(1, 3) if abs(i-j) == 1 else 0))
    H = (ts*sp.eye(n) - J).det()
    q, r = sp.div(sp.expand(H.subs(ts, -1/us_)**2*us_**(2*n) - H**2*us_**(2*n)), sp.expand(1 + us_*ts), ts)
    check(sp.simplify(r) == 0 and sp.degree(q, ts) == 2*n-1, f"n={n}: (H(-1/u)^2-H(t)^2)/(1+ut) is a polynomial of degree {sp.degree(q, ts)} in t")
# geometric remainder identity (1+uT/2)(1-eta) = 1 and remainder <= eta^{2n}
check(sp.simplify((1+us_*sp.Symbol('T')/2)*(1 - us_*sp.Symbol('T')/(2+us_*sp.Symbol('T'))) - 1) == 0, "(1+uT/2)(1-eta) = 1")
mx = 0
for n in (1, 3, 5):
    for u in (mp.mpf('0.1'), mp.mpf(50), mp.mpf(5000)):
        eta = u*T/(2+u*T); c = 1/(1+u*T/2)
        for tt in [T*k/50 for k in range(51)]:
            r = u*(tt - T/2)*c
            poly = c*sum((-r)**j for j in range(2*n))
            mx = max(mx, abs(1/(1+u*tt) - poly)/eta**(2*n))
check(mx <= 1 + mp.mpf(10)**-30, f"|1/(1+ut) - geometric poly| <= eta^(2n) on [0,T] (max ratio {mp.nstr(mx, 6)})")
# small-u leading mismatch: (F-F_n)/u^{2n} -> (b_1..b_n)^2
for n in (1, 2, 3):
    u = mp.mpf(10)**-8
    check(abs((F(u)-Fn(u, n))/u**(2*n)/mp.fprod(b[:n])**2 - 1) < 1e-5, f"n={n}: (F-F_n) ~ (b_1..b_n)^2 u^(2n) as u->0")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
