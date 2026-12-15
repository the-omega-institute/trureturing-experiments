# Independent replay for note 7072426337: recursive real-interpolation construction of a fixed-weight
# random-phase (planar) representation of the normalised spectral kernel, and the 2D-necessity argument.
import itertools, random
import mpmath as mp
from flint import arb, arb_series, ctx

mp.mp.dps = 40

def bisect(f, lo, hi, iters=200):
    """root of a strictly monotone f on (lo,hi) that changes sign (poles at the ends allowed)."""
    flo = f(lo + (hi - lo) * mp.mpf('1e-38'))
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def lambdas(a, w):
    """positive roots of C(X,-X): u=X^2 solves sum w/(a^2-u)=0 in each (a_l^2, a_{l+1}^2)."""
    g = lambda u: sum(wl / (al**2 - u) for al, wl in zip(a, w))
    out = []
    for lo, hi in zip(a[:-1], a[1:]):
        L, H = lo**2, hi**2
        u = bisect(g, L, H)
        assert abs(g(u)) < mp.mpf('1e-20') * (1 + abs(g((L + H) / 2)))
        assert L < u < H
        out.append(mp.sqrt(u))
    return out

def solve_F_eq(a, w, cval, lam):
    """all real solutions of F(X)=c, F=sum w/(X-a); leftmost must be -lam."""
    F = lambda X: sum(wl / (X - al) for al, wl in zip(a, w)) - cval
    sols = [-lam]
    for lo, hi in zip(a[:-1], a[1:]):
        r = bisect(F, lo, hi)
        assert abs(F(r)) < mp.mpf('1e-15')
        sols.append(r)
    # check there is no other solution left of a_0 except -lam, none right of a_n (c<0 there impossible)
    assert abs(F(-lam)) < mp.mpf('1e-25')
    return sols

def recurse(a, w, lams, prob, peeled, leaves):
    if not lams:
        assert len(a) == 1 and w[0] > 0
        leaves.append((prob, mp.sqrt(w[0]), list(peeled)))
        return
    lam = lams[0]
    assert -lam < min(a)
    cval = sum(wl / (-lam - al) for al, wl in zip(a, w))
    assert cval < 0
    assert lam not in a
    # F(+lam) = c
    assert abs(sum(wl / (lam - al) for al, wl in zip(a, w)) - cval) < mp.mpf('1e-25')
    b = solve_F_eq(a, w, cval, lam)
    assert len(b) == len(a) and any(abs(bi - lam) < mp.mpf('1e-25') for bi in b)
    ip = min(range(len(b)), key=lambda i: abs(b[i] - lam))
    im = 0
    Q = lambda X: mp.fprod([X - al for al in a])
    def Cdiag(X):  # C(X,X) = Q(X)^2 * sum w/(X-a)^2
        return Q(X)**2 * sum(wl / (X - al)**2 for al, wl in zip(a, w))
    Bp = lambda i: mp.fprod([b[i] - b[k] for k in range(len(b)) if k != i])
    v = [Cdiag(b[i]) / Bp(i)**2 for i in range(len(b))]
    assert all(vi > 0 for vi in v)
    # check off-diagonal C(b_i,b_j)=0
    def C(X, Y):
        return sum(wl * mp.fprod([X - ak for ak in a if ak != al]) * mp.fprod([Y - ak for ak in a if ak != al])
                   for al, wl in zip(a, w))
    for i, j in itertools.combinations(range(len(b)), 2):
        assert abs(C(b[i], b[j])) < mp.mpf('1e-18') * (1 + abs(C(b[i], b[i])))
    vs = v[ip] + v[im]
    for keep, drop, pr in ((ip, im, v[ip] / vs), (im, ip, v[im] / vs)):
        nb = [b[i] for i in range(len(b)) if i != drop]
        nw = [(vs if i == keep else v[i]) for i in range(len(b)) if i != drop]
        recurse(nb, nw, lams[1:], prob * pr, peeled + [b[drop]], leaves)

def build(a, w):
    a = [mp.mpf(x) for x in a]; w = [mp.mpf(x) for x in w]
    lams = lambdas(a, w)
    leaves = []
    recurse(a, w, lams, mp.mpf(1), [], leaves)
    return a, w, lams, leaves

def check_case(name, a, w, offsets):
    a, w, lams, leaves = build(a, w)
    n = len(a)
    assert len(leaves) == 2 ** (n - 1)
    assert abs(sum(p for p, _, _ in leaves) - 1) < mp.mpf('1e-30') and all(p >= 0 for p, _, _ in leaves)
    p_poly = lambda leaf, X: leaf[1] * mp.fprod([X - d for d in leaf[2]])
    Cfun = lambda X, Y: sum(wl * mp.fprod([X - ak for ak in a if ak != al]) * mp.fprod([Y - ak for ak in a if ak != al])
                            for al, wl in zip(a, w))
    # polynomial identity at random complex points
    rnd = random.Random(3)
    err_poly = 0
    for _ in range(6):
        X = mp.mpc(rnd.uniform(-5, 5), rnd.uniform(-5, 5)); Y = mp.mpc(rnd.uniform(-5, 5), rnd.uniform(-5, 5))
        E = sum(lf[0] * p_poly(lf, X) * p_poly(lf, Y) for lf in leaves)
        err_poly = max(err_poly, abs(E - Cfun(X, Y)) / (1 + abs(Cfun(X, Y))))
    Qf = lambda X: mp.fprod([X - al for al in a])
    Lf = lambda x: sum(wl / (x**2 + al**2) for al, wl in zip(a, w))
    U = lambda leaf, x: p_poly(leaf, 1j * x) / (Qf(1j * x) * mp.sqrt(Lf(x)))
    err_mod = 0; err_k = 0
    offs = [mp.mpf(o) for o in offsets]
    for x in offs:
        for lf in leaves:
            err_mod = max(err_mod, abs(abs(U(lf, x)) - 1))
    for x, y in itertools.product(offs, offs):
        if x == y:
            continue
        target = sum(wl / ((1j * x - al) * mp.conj(1j * y - al)) for al, wl in zip(a, w)) / mp.sqrt(Lf(x) * Lf(y))
        got = sum(lf[0] * U(lf, x) * mp.conj(U(lf, y)) for lf in leaves)
        err_k = max(err_k, abs(got - target))
    print(f"{name}: n={n}, leaves={len(leaves)}, lambdas={[mp.nstr(l, 8) for l in lams]}")
    print(f"   max |C - E p p| (rel) = {mp.nstr(err_poly, 3)}, max ||U|-1| = {mp.nstr(err_mod, 3)}, "
          f"max complex-kernel error over {len(offs)*(len(offs)-1)} ordered pairs = {mp.nstr(err_k, 3)}")
    assert err_poly < mp.mpf('1e-25') and err_mod < mp.mpf('1e-25') and err_k < mp.mpf('1e-25')
    return leaves

offsets = ['-19.1', '-4', '-0.25', '0', '0.5', '1.2', '9.7', '17', '4']   # note's offsets plus +4 (y=-x case)
check_case("freq (1,2,4) w (2,3,5)", [1, 2, 4], [2, 3, 5], offsets)
check_case("freq (1,2,4,8,16) w (1..5)", [1, 2, 4, 8, 16], [1, 2, 3, 4, 5], offsets)
zeros6 = [mp.nstr(mp.zetazero(k).imag, 12) for k in range(1, 7)]
zeros6 = [str(mp.floor(mp.mpf(z) * 10**6) / 10**6) for z in zeros6]   # truncated to six decimals
print("six zero ordinates truncated:", zeros6)
check_case("first six zeros, unit weights", zeros6, [1] * 6, offsets)

# --- claim: C(X,-X) = prod(a^2-X^2) * sum w/(a^2-X^2), degree 2(n-1), exactly n-1 positive squared roots
import sympy as sp
Xs = sp.symbols('X')
a_ = [1, 2, 4]; w_ = [2, 3, 5]
Qs = sp.prod([Xs - al for al in a_])
Cxx = sp.expand(sum(wl * sp.cancel(Qs / (Xs - al)) * sp.cancel(Qs / (Xs - al)).subs(Xs, -Xs) for al, wl in zip(a_, w_)))
rhs = sp.expand(sp.prod([al**2 - Xs**2 for al in a_]) * sum(sp.Rational(wl) / (al**2 - Xs**2) for al, wl in zip(a_, w_)))
assert sp.simplify(Cxx - sp.cancel(rhs)) == 0 and sp.degree(Cxx, Xs) == 4
rts = sp.Poly(Cxx, Xs).nroots()
print("C(X,-X) roots for toy (1,2,4;2,3,5):", rts)
rr = sorted(float(sp.re(r)) for r in rts)
assert all(abs(sp.im(r)) < 1e-20 for r in rts) and all(abs(rr[i] + rr[-1 - i]) < 1e-12 for i in range(len(rr)))

# --- 2D necessity: K = ||v'(0)||^2 = (sum w/a^4)/L(0) and e(eps) ~ K eps^2 for the arithmetic spectrum
ctx.prec = 300
def logxi_series(x, n):
    s = arb_series([arb(1) / 2 + arb(x), 1], n)
    z = s.zeta()
    sz = -1 if z.coeffs()[0] < 0 else 1
    s1 = -1 if (s - 1).coeffs()[0] < 0 else 1
    return (s.log() + (s1 * (s - 1)).log() - arb(2).log() - s * arb.pi().log() / 2 + (s / 2).lgamma() + (sz * z).log()).coeffs()
c = logxi_series(0, 6)
S1, S2 = c[2], -2 * c[4]          # sum gamma^-2, sum gamma^-4
K = S2 / S1
print("arithmetic K = sum g^-4 / sum g^-2 =", K.str(15))
assert K > 0
def L(x):
    return logxi_series(x, 2)[1] / (2 * arb(x))
def h(x, y):
    Lx, Ly = L(x), L(y)
    return (arb(x) * Lx + arb(y) * Ly) / ((arb(x) + arb(y)) * (Lx * Ly).sqrt())
for eps in ('0.1', '0.01', '0.001'):
    e = arb(eps)
    ex = h(e, 2 * e) + h(2 * e, 3 * e) - h(e, 3 * e) - 1
    print(f"eps={eps}: h12+h23-h13-1 = {ex.str(12)},  ratio to K eps^2 = {(ex/(K*e*e)).str(10)}")
    assert ex > 0
assert abs(ex / (K * arb('0.001') ** 2) - 1) < arb('0.001')

# derivative length per frequency on toy spectrum: |d/dx f_l(x)/sqrt(L(x))| at 0 = sqrt(w)/(a^2 sqrt(L0))
a_t = [mp.mpf(1), mp.mpf(2), mp.mpf(4)]; w_t = [mp.mpf(2), mp.mpf(3), mp.mpf(5)]
Lt = lambda x: sum(wl / (x**2 + al**2) for al, wl in zip(a_t, w_t))
for al, wl in zip(a_t, w_t):
    vfun = lambda x: mp.sqrt(wl) / (1j * x - al) / mp.sqrt(Lt(x))
    d = mp.diff(vfun, 0)
    assert abs(abs(d) - mp.sqrt(wl) / (al**2 * mp.sqrt(Lt(0)))) < mp.mpf('1e-25')
print("per-frequency derivative length sqrt(w)/(a^2 sqrt L(0)) confirmed numerically (toy spectrum)")
print("ALL CHECKS PASSED")
