#!/usr/bin/env python3
"""Replay the exact certificate for the two-beat theorem in Appendix J.5.16.

Run with Python 3 and SymPy.  All arithmetic is exact and rational.

Statement.  R^8 is split into two parts of four cells each, with projections
Pi_1, Pi_2.  For a state rho >= 0 write A = Pi_1 rho Pi_1, D = Pi_2 rho Pi_2 and
B for the off-diagonal 4x4 block.  A split frame F is an orthonormal basis of R^8
whose first four vectors span part 1 and last four span part 2.  One beat in F is
the half-step S = c*rho + (1-c)*Delta_F(rho) (Delta_F keeps the diagonal in F,
0 < c < 1) followed by squaring, rho' = S^2.  The weight ratio is
q(rho) = Tr A / Tr D.  Define

    Bfun(rho) = TrD * [ (1-c^2)/4 * (TrA)^2 + c^2 * (Tr A^2 + |B|_F^2) ]
              - TrA * [ Tr D^2 + c^2 * |B|_F^2 ].

By the worst-frame lemma, min over split frames F of q(rho') equals the closed
form whose comparison with q(rho) is the sign of Bfun(rho); so "no split frame
lowers the weight ratio" is equivalent to Bfun(rho) >= 0.

Theorem.  Let v be a unit vector, F0 any split frame, 0 < c < 1,
gamma_k = |Pi_k v|^2 with gamma1 >= 4*gamma2 > 0.  Let rho1 = S0^2 with
S0 = c*v v^T + (1-c)*Delta_F0(v v^T).  Then Bfun(rho1) >= 0.  Moreover
Bfun(rho1) > 0 when gamma1 > 4*gamma2, and for gamma1 = 4*gamma2 it vanishes
exactly for the five-equal-amplitude configuration (four equal amplitudes in
part 1, one nonzero amplitude in part 2), for every c.

What this script checks (exact rational arithmetic, deterministic):
  1. Builds H = Bfun(rho1) symbolically from the 8x8 matrices, rewrites it in the
     power sums m_k = sum p_i^k, n_k = sum r_j^k (p_i, r_j the squared amplitudes
     in F0 coordinates) and expands back to confirm the identity.
  2. H has the factor e = 1 - c; H is affine in (m3, m4) and in (n3, n4);
     dH/dm4 = e^3 c^2 (4-3e) TrD1 and dH/dn4 = -e^3 (4-3e) TrA1.
  3. Part 2 in elementary symmetric functions s2, s3, s4 of r: the coefficient
     of s4 is positive (so s4 = 0 gives a lower bound), H is affine in s3, and
     0 <= s3 <= 4 s2^2 / (9 n1) (Newton), 0 <= s2 <= 3 n1^2 / 8 (Maclaurin), so
     only the two s3 end points are needed.  After this substitution the m4
     coefficient is still e^3 c^2 (4-3e) TrD1 > 0.
  4. NOT checked by the script (paper argument; only its conclusion is used):
     for fixed m1, m2 and part-2 data, sum_i (k3 p_i^3 + k4 p_i^4) with k4 > 0
     attains its minimum on {p >= 0, sum p = m1, sum p^2 = m2} at a point with
     at most two distinct positive values.  (Three distinct positive values
     t1<t2<t3: LICQ holds, so KKT gives g(t) = 4 k4 (t-t1)(t-t2)(t-t3); a zero
     component would need multiplier g(0) >= 0, but g(0) < 0; with four positive
     components and a repeated value, the Lagrangian Hessian diag g'(p_i) is
     indefinite on the tangent space: for a repeated t2 use the difference of
     the two t2 cells; for a repeated t1 (or t3) take u on one cell of each value
     with Q(u) = 0 and w the difference of the two t1 cells, whose cross term
     g'(t1)(t3-t2) is nonzero.)  All such points are covered by the shapes
     (k1, k2) in {(1,1), (1,2), (1,3), (2,2)}: k1 cells equal to m1 t / k1,
     k2 cells equal to m1 (1-t) / k2, the rest zero, t in [0, 1].
  5. The resulting 8 polynomials P(a, e, sigma, t) (G = e * P, a = 5 m1 - 4,
     sigma = s2 / n1^2) are certified nonnegative on [0,1]x[0,1]x[0,3/8]x[0,1]
     by exact Bernstein coefficients, splitting t at the equal-amplitude point.
  6. Zero set: with all Bernstein coefficients >= 0, P vanishes at a point in the
     relative interior of a face of the box iff the Bernstein sub-array of that
     face is identically zero.  The script lists the zero faces and checks that
     they lie in {a = 0} or {a = 1} (or in the excluded end c = 1), and that on
     {a = 0, 0 < c < 1} they are exactly the five-equal-amplitude points.
"""
import sys
import time
import platform
from fractions import Fraction
from itertools import product
from math import comb

import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

T0 = time.time()
N_CHECKS = 0
N_FAILED = 0


def report(name, cond):
    """Print one check and record the outcome."""
    global N_CHECKS, N_FAILED
    N_CHECKS += 1
    if not cond:
        N_FAILED += 1
    print(("[ok]   " if cond else "[FAIL] ") + name, flush=True)


print("python %s, sympy %s" % (platform.python_version(), sp.__version__))

# ---------------------------------------------------------------------------
# Step 1: H from the 8x8 definition
# ---------------------------------------------------------------------------
R, c, *V = ring("c,x1,x2,x3,x4,y1,y2,y3,y4", QQ)
v = V  # amplitudes in F0 coordinates: x1..x4 (part 1), y1..y4 (part 2)
N = 8
# S0 = c v v^T + (1-c) diag(v_i^2)
S0 = [[c * v[i] * v[j] + ((1 - c) * v[i] ** 2 if i == j else 0) for j in range(N)] for i in range(N)]
rho1 = [[sum(S0[i][k] * S0[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
I1 = range(0, 4)
I2 = range(4, 8)
TrA = sum(rho1[i][i] for i in I1)
TrD = sum(rho1[i][i] for i in I2)
TrA2 = sum(rho1[i][j] ** 2 for i in I1 for j in I1)
TrD2 = sum(rho1[i][j] ** 2 for i in I2 for j in I2)
BF2 = sum(rho1[i][j] ** 2 for i in I1 for j in I2)
c2 = c ** 2
H_xy = TrD * (QQ(1, 4) * (1 - c2) * TrA ** 2 + c2 * (TrA2 + BF2)) - TrA * (TrD2 + c2 * BF2)
print("Step 1: H expanded from 8x8 matrices, number of terms =", len(H_xy.terms()), flush=True)

# Pass to p_i = x_i^2, r_j = y_j^2 (all exponents must be even)
Rpr, cc, *PR = ring("c,p1,p2,p3,p4,r1,r2,r3,r4", QQ)


def to_pr(f):
    out = Rpr.zero
    even = True
    for mon, co in f.terms():
        if any(k % 2 for k in mon[1:]):
            even = False
        out += Rpr({(mon[0],) + tuple(k // 2 for k in mon[1:]): co})
    return out, even


H_pr, ev1 = to_pr(H_xy)
TrA_pr, ev2 = to_pr(TrA)
TrD_pr, ev3 = to_pr(TrD)
report("H, TrA1, TrD1 are even in every amplitude (polynomials in p, r)", ev1 and ev2 and ev3)
report("H is homogeneous of degree 6 in (p, r)", all(sum(m[1:]) == 6 for m, _ in H_pr.terms()))

# Power-sum form.  Unknowns: coefficients (polynomials in c) of m^lam n^mu with all
# parts <= 4 and total weight 6.  Equations: coefficients of the sorted leading
# monomials p^lam' r^mu' (lam', mu' conjugate partitions, length <= 4).
Rmn, C, m1, m2, m3, m4, n1, n2, n3, n4 = ring("c,m1,m2,m3,m4,n1,n2,n3,n4", QQ)
Pv = PR[:4]
Rv = PR[4:]
psum_p = [None] + [sum(pi ** k for pi in Pv) for k in range(1, 5)]
psum_r = [None] + [sum(rj ** k for rj in Rv) for k in range(1, 5)]
msym = [None, m1, m2, m3, m4]
nsym = [None, n1, n2, n3, n4]


def partitions(n, maxpart):
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def conj(lam):
    return tuple(sum(1 for part in lam if part > i) for i in range(lam[0])) if lam else ()


unknowns = []
for dp in range(0, 7):
    for lam in partitions(dp, 4):
        for mu in partitions(6 - dp, 4):
            unknowns.append((lam, mu))
eqs = [(conj(lam), conj(mu)) for lam, mu in unknowns]
eqs = [(tuple(l) + (0,) * (4 - len(l)), tuple(m) + (0,) * (4 - len(m))) for l, m in eqs]
nU = len(unknowns)


def prod_psum(lam, mu):
    f = Rpr.one
    for k in lam:
        f *= psum_p[k]
    for k in mu:
        f *= psum_r[k]
    return f


basis = [prod_psum(lam, mu) for lam, mu in unknowns]
M = sp.Matrix([[QQ.to_sympy(b.coeff(Rpr({(0,) + el + em: 1}))) for b in basis] for el, em in eqs])
report("power-sum linear system is invertible (%d x %d)" % (nU, nU), M.det() != 0)
Minv = M.inv()
cdeg = max(mon[0] for mon in H_pr.itermonoms())
H_mn = Rmn.zero
for kc in range(cdeg + 1):
    rhs = [QQ.to_sympy(H_pr.coeff(Rpr({(kc,) + el + em: 1}))) for el, em in eqs]
    sol = Minv * sp.Matrix(rhs)
    for (lam, mu), val in zip(unknowns, sol):
        if val != 0:
            term = Rmn(QQ(int(sp.numer(val)), int(sp.denom(val)))) * C ** kc
            for k in lam:
                term *= msym[k]
            for k in mu:
                term *= nsym[k]
            H_mn += term


def mn_to_pr(f):
    g = Rpr.zero
    for mon, co in f.terms():
        t = Rpr(co) * cc ** mon[0]
        for k in range(1, 5):
            t *= psum_p[k] ** mon[k]
            t *= psum_r[k] ** mon[4 + k]
        g += t
    return g


report("power-sum form expands back to H term by term", mn_to_pr(H_mn) == H_pr)
TrA_mn = (1 - C ** 2) * m2 + C ** 2 * m1 * (m1 + n1)
TrD_mn = (1 - C ** 2) * n2 + C ** 2 * n1 * (m1 + n1)
report("TrA1 = (1-c^2) m2 + c^2 m1 (m1+n1)  (m1+n1 = 1 for a unit vector)", mn_to_pr(TrA_mn) == TrA_pr)
report("TrD1 = (1-c^2) n2 + c^2 n1 (m1+n1)", mn_to_pr(TrD_mn) == TrD_pr)
print("  elapsed %.1f s" % (time.time() - T0), flush=True)

# ---------------------------------------------------------------------------
# Step 2: factor e, affinity, the two partial derivatives
# ---------------------------------------------------------------------------
E, M1, M2, M3, M4, N1, N2, N3, N4 = sp.symbols("e m1 m2 m3 m4 n1 n2 n3 n4")
Cs = 1 - E
H = H_mn.as_expr()
H = sp.expand(H.subs(dict(zip(sp.symbols("c m1 m2 m3 m4 n1 n2 n3 n4"), [Cs, M1, M2, M3, M4, N1, N2, N3, N4]))))
TrA1 = (1 - Cs ** 2) * M2 + Cs ** 2 * M1 * (M1 + N1)
TrD1 = (1 - Cs ** 2) * N2 + Cs ** 2 * N1 * (M1 + N1)
Hsub = sp.expand(H.subs(M1, 1 - N1))
_, rem = sp.div(sp.Poly(Hsub, E), sp.Poly(E, E))
report("after m1 = 1 - n1, H has the factor e", rem.is_zero)
report("H has the factor e even without normalisation (c = 1 gives rho1 = |v|^2 v v^T)",
       sp.expand(H.subs(E, 0)) == 0)
report("H is affine in (m3, m4) jointly", sp.Poly(H, M3, M4).total_degree() <= 1)
report("H is affine in (n3, n4) jointly", sp.Poly(H, N3, N4).total_degree() <= 1)
report("dH/dm4 = e^3 c^2 (4-3e) TrD1", sp.expand(sp.diff(H, M4) - E ** 3 * Cs ** 2 * (4 - 3 * E) * TrD1) == 0)
report("dH/dn4 = -e^3 (4-3e) TrA1", sp.expand(sp.diff(H, N4) + E ** 3 * (4 - 3 * E) * TrA1) == 0)
report("H has no cross terms between (m3, m4) and (n3, n4)",
       all(sp.expand(sp.diff(H, u, w)) == 0 for u in (M3, M4) for w in (N3, N4)))
print("  elapsed %.1f s" % (time.time() - T0), flush=True)

# ---------------------------------------------------------------------------
# Step 3: part 2 in elementary symmetric functions
# ---------------------------------------------------------------------------
S2, S3, S4 = sp.symbols("s2 s3 s4")
newton = {
    N2: N1 ** 2 - 2 * S2,
    N3: N1 ** 3 - 3 * N1 * S2 + 3 * S3,
    N4: N1 ** 4 - 4 * N1 ** 2 * S2 + 4 * N1 * S3 + 2 * S2 ** 2 - 4 * S4,
}
_rr = [Fraction(3, 7), Fraction(1, 5), Fraction(2, 9), Fraction(5, 11)]
_s = [Fraction(1)] + [Fraction(0)] * 4
for rj in _rr:
    for k in range(4, 0, -1):
        _s[k] += _s[k - 1] * rj
_n = {k: sum(rj ** k for rj in _rr) for k in range(1, 5)}
_vals = {N1: _n[1], S2: _s[2], S3: _s[3], S4: _s[4]}
report("Newton identities (checked on a rational sample)",
       all(sp.nsimplify(newton[Nk].subs(_vals)) == _n[k] for k, Nk in ((2, N2), (3, N3), (4, N4))))
H3 = sp.expand(H.subs(newton))
TrD1s = sp.expand(TrD1.subs(newton))
report("coefficient of s4 = 4 e^3 (4-3e) TrA1 > 0, so s4 = 0 gives a lower bound",
       sp.expand(sp.diff(H3, S4) - 4 * E ** 3 * (4 - 3 * E) * TrA1) == 0)
report("H is affine in s3", sp.Poly(H3, S3).degree() <= 1)
H3 = H3.subs(S4, 0)

# ---------------------------------------------------------------------------
# Steps 4-5: shapes of part 1, the 8 polynomials
# ---------------------------------------------------------------------------
A_, SIG, T_ = sp.symbols("a sigma t")
n1v = (1 - A_) / 5
m1v = (4 + A_) / 5
ends = {"s3=0": sp.Integer(0), "s3=max": 4 * SIG ** 2 * n1v ** 3 / 9}
shapes = [(1, 1), (1, 2), (1, 3), (2, 2)]
for nm, s3v in ends.items():
    Hk = H3.subs(S3, s3v)
    report("end point %s: dH/dm4 = e^3 c^2 (4-3e) TrD1(n1, s2)" % nm,
           sp.expand(sp.diff(Hk, M4) - E ** 3 * Cs ** 2 * (4 - 3 * E) * TrD1s.subs(S4, 0)) == 0)
# For a unit vector TrD1 = (1-c^2)(n1^2 - 2 s2) + c^2 n1 >= (1-c^2) n1^2/4 + c^2 n1 > 0
report("TrD1 is decreasing in s2 and equals (1-c^2) n1^2/4 + c^2 n1 at s2 = 3 n1^2/8, hence TrD1 > 0",
       sp.expand(TrD1s.subs({S2: sp.Rational(3, 8) * N1 ** 2, M1: 1 - N1}) - (1 - Cs ** 2) * N1 ** 2 / 4 - Cs ** 2 * N1) == 0
       and sp.expand(sp.diff(TrD1s, S2) + 2 * (1 - Cs ** 2)) == 0)

polys = {}
for (k1, k2) in shapes:
    xv = m1v * T_ / k1
    yv = m1v * (1 - T_) / k2
    sub = {M1: m1v, M2: k1 * xv ** 2 + k2 * yv ** 2, M3: k1 * xv ** 3 + k2 * yv ** 3,
           M4: k1 * xv ** 4 + k2 * yv ** 4, N1: n1v, S2: SIG * n1v ** 2}
    for nm, s3v in ends.items():
        G = sp.expand(H3.subs(S3, s3v).subs(sub))
        qq, rr = sp.div(sp.Poly(G, E), sp.Poly(E, E))
        polys[(k1, k2, nm)] = (sp.Poly(sp.expand(qq.as_expr()), A_, E, SIG, T_), rr.is_zero)
report("each of the 8 lower bounds is G = e * P with a polynomial P", all(ok for _, ok in polys.values()))
polys = {k: p for k, (p, _) in polys.items()}
print("  elapsed %.1f s" % (time.time() - T0), flush=True)

# ---------------------------------------------------------------------------
# Step 5: exact Bernstein certificate
# Box: a in [0,1], e in [0,1], sigma in [0,3/8]; t split at the equal-amplitude
# point teq into [0,teq] and [teq,1].  Nonnegative Bernstein coefficients on a
# sub-box imply P >= 0 there.  Otherwise bisect (de Casteljau); a negative corner
# coefficient is a genuine negative value.
# ---------------------------------------------------------------------------
TEQ = {(1, 1): Fraction(1, 2), (1, 2): Fraction(1, 3), (1, 3): Fraction(1, 4), (2, 2): Fraction(1, 2)}
U = sp.symbols("u0:4")
VARS = ("a", "e", "sigma", "t")


def bernstein(expr):
    """Bernstein coefficients on the unit box of a polynomial in u0..u3."""
    p = sp.Poly(expr, *U)
    deg = p.degree_list()
    coef = {mon: Fraction(int(co.p), int(co.q)) for mon, co in p.terms()}
    idx = list(product(*[range(n + 1) for n in deg]))
    cur = {k: coef.get(k, Fraction(0)) for k in idx}
    for ax, n in enumerate(deg):
        new = {}
        for k in idx:
            acc = Fraction(0)
            for j in range(k[ax] + 1):
                acc += cur[k[:ax] + (j,) + k[ax + 1:]] * Fraction(comb(k[ax], j), comb(n, j))
            new[k] = acc
        cur = new
    return deg, cur


def halve(deg, b, ax):
    """Split along axis ax at the midpoint; return Bernstein coefficients of both halves."""
    n = deg[ax]
    left, right = {}, {}
    others = list(product(*[range(deg[i] + 1) if i != ax else [0] for i in range(4)]))
    for o in others:
        col = [b[o[:ax] + (j,) + o[ax + 1:]] for j in range(n + 1)]
        L = [col[0]]
        Rr = [col[n]]
        for _ in range(n):
            col = [(col[j] + col[j + 1]) / 2 for j in range(len(col) - 1)]
            L.append(col[0])
            Rr.append(col[-1])
        Rr.reverse()
        for j in range(n + 1):
            left[o[:ax] + (j,) + o[ax + 1:]] = L[j]
            right[o[:ax] + (j,) + o[ax + 1:]] = Rr[j]
    return left, right


def certify(deg, b, width, depth, leaves):
    """Return True if nonnegativity is certified; collect the leaf sub-boxes."""
    if min(b.values()) >= 0:
        leaves.append(b)
        return True
    for cor in product(*[(0, n) for n in deg]):
        if b[cor] < 0:
            print("    negative corner value: the polynomial is negative on the box", flush=True)
            return False
    if depth > 30:
        print("    subdivision too deep, certificate not completed", flush=True)
        return False
    ax = max(range(4), key=lambda i: width[i] * deg[i])
    L, Rr = halve(deg, b, ax)
    w = list(width)
    w[ax] /= 2
    return certify(deg, L, w, depth + 1, leaves) and certify(deg, Rr, w, depth + 1, leaves)


subboxes = []  # (key, lo, hi, deg, coefficients)
for key in sorted(polys):
    teq = TEQ[key[:2]]
    for lo, hi in ((Fraction(0), teq), (teq, Fraction(1))):
        expr = sp.expand(polys[key].as_expr().subs(
            {A_: U[0], E: U[1], SIG: sp.Rational(3, 8) * U[2],
             T_: sp.Rational(lo.numerator, lo.denominator) + sp.Rational((hi - lo).numerator, (hi - lo).denominator) * U[3]}))
        deg, b = bernstein(expr)
        leaves = []
        ok = certify(deg, b, [Fraction(1)] * 4, 0, leaves)
        report("shape (k1,k2)=(%d,%d), %s, t in [%s, %s]: Bernstein coefficients >= 0 (%d sub-box(es), degrees %s)"
               % (key[0], key[1], key[2], lo, hi, len(leaves), tuple(deg)), ok)
        if ok and len(leaves) == 1:
            subboxes.append((key, lo, hi, deg, b))
        elif ok:
            print("    (zero-set analysis below assumes one sub-box per t-interval)")
            report("one Bernstein box per t-interval (needed for the zero-set analysis)", False)
print("  elapsed %.1f s" % (time.time() - T0), flush=True)

# ---------------------------------------------------------------------------
# Step 6: zero set
# With all Bernstein coefficients >= 0, a point in the relative interior of a face
# (each coordinate fixed at its lower end, its upper end, or free) is a zero iff
# every coefficient of the face sub-array (fixed coordinates: index 0 or n_k; free
# coordinates: all indices) vanishes, because exactly those basis polynomials are
# positive there and all others vanish.  Then P = 0 on the whole closed face.
# The zero set of P in the sub-box is the union of these closed faces.
# ---------------------------------------------------------------------------
print("Step 6: zero faces (maximal ones listed; sigma=0 means s2=0, i.e. r has one nonzero cell)")


def face_zero(deg, b, pattern):
    ranges = []
    for k, s in enumerate(pattern):
        ranges.append([0] if s == "lo" else [deg[k]] if s == "hi" else range(deg[k] + 1))
    return all(b[idx] == 0 for idx in product(*ranges))


def contains(big, small):
    """Closed face 'small' is contained in closed face 'big'."""
    return all(bs == "free" or bs == ss for bs, ss in zip(big, small))


def describe(key, lo, hi, pattern):
    ends = [(Fraction(0), Fraction(1)), (Fraction(0), Fraction(1)), (Fraction(0), Fraction(3, 8)), (lo, hi)]
    parts = []
    for name, s, (l, h) in zip(VARS, pattern, ends):
        if s == "free":
            parts.append("%s in [%s,%s]" % (name, l, h))
        else:
            parts.append("%s=%s" % (name, l if s == "lo" else h))
    return "shape (%d,%d) %s: " % key + ", ".join(parts)


all_in_a_ends = True
a0_interior_e = []  # zero faces on a=0 that meet 0 < e < 1
other_e_end = []    # zero faces with a free... none expected; faces on e=1 not in a in {0,1}
for key, lo, hi, deg, b in subboxes:
    zero = [pat for pat in product(("lo", "hi", "free"), repeat=4) if face_zero(deg, b, pat)]
    maximal = [f for f in zero if not any(g != f and contains(g, f) for g in zero)]
    for f in maximal:
        print("    zero face: " + describe(key, lo, hi, f))
    for f in zero:
        if f[0] == "free":
            all_in_a_ends = False
            print("    zero face NOT inside {a=0} or {a=1}: " + describe(key, lo, hi, f))
        if f[0] == "lo" and f[1] == "free":
            a0_interior_e.append((key, lo, hi, f))
report("(a) every zero face lies in {a=0} (gamma1 = 4 gamma2) or {a=1} (gamma2 = 0, excluded)", all_in_a_ends)

# (b) on a = 0 with 0 < e < 1 the zero faces must be exactly the points where the
# four cells of part 1 are equal (shape (1,3) at t = 1/4, shape (2,2) at t = 1/2)
# and sigma = 0; both s3 end points agree there because s3 end = 0 when sigma = 0.
EQUAL4 = {(1, 3): Fraction(1, 4), (2, 2): Fraction(1, 2)}
ok_b = True
found = set()
for key, lo, hi, f in a0_interior_e:
    t_fixed = None if f[3] == "free" else (lo if f[3] == "lo" else hi)
    good = (f[2] == "lo" and t_fixed is not None and EQUAL4.get(key[:2]) == t_fixed)
    if not good:
        ok_b = False
        print("    unexpected zero face on a=0, 0<e<1: " + describe(key, lo, hi, f))
    else:
        found.add(key)
report("(b) on a=0, 0<e<1 the zero set is exactly sigma=0 with four equal cells in part 1 "
       "(found in %d of the 4 relevant polynomials)" % len(found), ok_b and len(found) == 4)
print("  elapsed %.1f s" % (time.time() - T0), flush=True)

print()
if N_FAILED == 0:
    print("ALL CHECKS PASSED (%d checks): for gamma1 >= 4 gamma2 > 0 and 0 < c < 1, Bfun(rho1) >= 0, "
          "so no split frame in the second beat lowers the weight ratio; Bfun(rho1) > 0 when gamma1 > 4 gamma2; "
          "for gamma1 = 4 gamma2 equality holds exactly at five equal amplitudes "
          "(the shape reduction of step 4 is a paper argument)." % N_CHECKS)
    sys.exit(0)
print("CHECKS FAILED: %d of %d" % (N_FAILED, N_CHECKS))
sys.exit(1)
