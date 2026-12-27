#!/usr/bin/env python3
"""Second reader: exact frontier M(G/L) = m/L and the transition kappa_c, recomputed from the definitions.

Independent of the first author's programs. Arithmetic: sympy for identities in b, c, r; python-flint for
certified root isolation (fmpz_poly.complex_roots) and for ball arithmetic (arb); fractions for bisection.
Requires: Python 3, sympy and python-flint.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys
from fractions import Fraction as Q

import sympy as sp
from flint import arb, ctx, fmpq, fmpz_poly


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILED = []


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""))


def must_fail(text, value):
    """a deliberately wrong statement; the program fails when it is accepted"""
    check("control, wrong statement is rejected: " + text, not value)


b, c, r, t, q = sp.symbols("b c r t q", positive=True)
flat = lambda expr: sp.cancel(sp.together(expr))
zero = lambda expr: flat(expr) == 0


# ---------------------------------------------------------------- 1. the shared-height cycle
print("1. The cycle, integrated from its slopes")


def run(segments, x0, y0, P0=0):
    """segments: (duration, slope of x, slope of y). Returns end values, integrals and the node values of x-y and P."""
    x, y, P = x0, y0, P0
    gain = mx = my = length = 0
    nodes = [(flat(x - y), flat(P))]
    for dur, sx, sy in segments:
        xt, yt = x + sx * t, y + sy * t
        I = lambda f: sp.integrate(sp.expand(f), (t, 0, dur))
        gain += I(xt ** 2 - yt ** 2)
        mx += I(xt)
        my += I(yt)
        length += dur
        P = flat(P + I(xt - yt))
        x, y = flat(xt.subs(t, dur)), flat(yt.subs(t, dur))
        nodes.append((flat(x - y), P))
    return dict(x=x, y=y, P=P, G=flat(gain), mx=flat(mx), my=flat(my),
                L=flat(length), nodes=nodes)


cycle = [(b - c, 1, 1), (1, 1, 0), (1, -1, 0), (b - c, -1, -1), (c, -1, 0), (1 / c - c, 0, 0), (c, 1, 0)]
R = run(cycle, c, c)
G_page = 2 * b + sp.Rational(2, 3) - c - c ** 3 / 3
L_page = 2 * (b + 1) + 1 / c - c
m_page = (b + 1) ** 2
check("the cycle closes: x = y = c and P = 0 at the end", zero(R["x"] - c) and zero(R["y"] - c) and zero(R["P"]))
check("mass of x = mass of y = (b+1)^2", zero(R["mx"] - m_page) and zero(R["my"] - m_page))
check("gain = 2b + 2/3 - c - c^3/3", zero(R["G"] - G_page))
check("duration = 2(b+1) + 1/c - c", zero(R["L"] - L_page))
diffs = [flat(d) for d, _ in R["nodes"]]
levels = [flat(P) for _, P in R["nodes"]]
check("x - y at the nodes is 0,0,1,0,0,-c,-c,0: linear between nodes, one sign per piece, so P is monotone on each piece",
      [flat(d - e) for d, e in zip(diffs, [0, 0, 1, 0, 0, -c, -c, 0])] == [0] * 8)
check("P at the nodes is 0,0,1/2,1,1,1-c^2/2,c^2/2,0: the range is exactly [0,1] for 0 < c < 1",
      [flat(P - e) for P, e in zip(levels, [0, 0, sp.Rational(1, 2), 1, 1, 1 - c ** 2 / 2, c ** 2 / 2, 0])] == [0] * 8)
bad = run([(b - c, 1, 1), (1, 1, 0), (1, -1, 0), (b - c, -1, -1), (c, -1, 0), (1 / c, 0, 0), (c, 1, 0)], c, c)
must_fail("the same cycle with a flat part 1/c instead of 1/c - c closes", zero(bad["P"]))

# ---------------------------------------------------------------- 2. closed forms
print("2. Closed forms on b = b(c)")
bc = (sp.Rational(1, 3) + c ** 2 + 2 * c - sp.Rational(2, 3) * c ** 3) / (1 - c ** 2)
s = c ** 2
lam = 3 * (1 - c) ** 2 / (2 * (2 - c))
e_c = c * (c ** 2 - 3 * c + 4) / (3 - c)
M_c = 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))
check("b(c) - c = (1+c)^2/(3(1-c)) > 0", zero(bc - c - (1 + c) ** 2 / (3 * (1 - c))))
check("G/L = c(c^2-3c+4)/(3-c)", zero((G_page / L_page).subs(b, bc) - e_c))
check("m/L = 4c(2-c)^2/[3(3-c)(1-c)]", zero((m_page / L_page).subs(b, bc) - M_c))
check("(1-s)/(1+b) = 3(1-c)^2/[2(2-c)]", zero((1 - s) / (1 + bc) - lam))
must_fail("m/L with (1-2c) in place of (1-c)", zero((m_page / L_page).subs(b, bc) - 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - 2 * c))))
num_de = sp.expand(flat(sp.diff(e_c, c) * (3 - c) ** 2))
check("(3-c)^2 d(G/L)/dc = 12 - 2c(3-c)^2", sp.expand(num_de - (12 - 2 * c * (3 - c) ** 2)) == 0)
# minimum of 12 - 2c(3-c)^2 on [0,1]: derivative -6(3-c)(1-c) <= 0 there, so the minimum is the value 4 at c = 1
check("d/dc[12 - 2c(3-c)^2] = -6(3-c)(1-c) <= 0 on [0,1], hence the numerator is >= its value 4 at c = 1",
      sp.expand(sp.diff(num_de, c) + 6 * (3 - c) * (1 - c)) == 0 and num_de.subs(c, 1) == 4)
check("G/L runs from 0 to 1", e_c.subs(c, 0) == 0 and e_c.subs(c, 1) == 1)
check("envelope: dM/dc * lambda = de/dc, so the support line of slope 1/lambda touches the curve at c",
      zero(sp.diff(M_c, c) * lam - sp.diff(e_c, c)))
check("e - lambda M = c^2 on the curve", zero(e_c - lam * M_c - s))

# ---------------------------------------------------------------- 3. the support bound
print("3. The support bound e - lambda mu <= s, s = c^2")
lamb, S = sp.symbols("lambda s", positive=True)
K = lamb * r + S
d = sp.symbols("d", positive=True)
phi = d - d ** 3 / 3 - K * (d + 1 / d)
A = 2 * r - lamb + phi.subs(d, 1)
D = -2 * r + lamb + phi.subs(d, r)          # for 0 < r <= 1
check("A(r) of the page is 2r - lambda + phi(1)", zero(A - (2 * r - lamb + sp.Rational(2, 3) - 2 * K)))
check("phi'(d) = (1-d^2)(1+K/d^2)", zero(sp.diff(phi, d) - (1 - d ** 2) * (1 + K / d ** 2)))
Qr = sp.expand(flat(-r * (A + D)))
check("-r(A+D) is the quartic r^4/3 + lambda r^3 + (2 lambda+s-1) r^2 + (2s+lambda-2/3) r + s",
      sp.expand(Qr - (r ** 4 / 3 + lamb * r ** 3 + (2 * lamb + S - 1) * r ** 2 + (2 * S + lamb - sp.Rational(2, 3)) * r + S)) == 0)
# Bernstein coefficients by solving the 5 x 5 linear system
B = sp.symbols("B0:5")
form = sum(B[i] * sp.binomial(4, i) * r ** i * (1 - r) ** (4 - i) for i in range(5))
sol = sp.solve(sp.Poly(sp.expand(form - Qr), r).all_coeffs(), B, dict=True)[0]
page_bern = [S, (lamb + 6 * S - sp.Rational(2, 3)) / 4, (5 * lamb + 13 * S - 3) / 6, 2 * lamb + 3 * S - 1,
             4 * (lamb + S) - sp.Rational(4, 3)]
check("the five Bernstein coefficients of the page (solved from the linear system)",
      all(sp.expand(sol[B[i]] - page_bern[i]) == 0 for i in range(5)), "; ".join(str(sp.factor(sol[B[i]])) for i in range(5)))
must_fail("third coefficient (5 lambda + 12 s - 3)/6", sp.expand(sol[B[2]] - (5 * lamb + 12 * S - 3) / 6) == 0)
on_curve = {lamb: lam, S: s}
nums = []
for idx, factor, page in ((1, 6 * (2 - c), [1, -14, 81, -36]), (2, 2 * (2 - c), [3, -24, 67, -26]), (3, 2 - c, [1, -5, 9, -3])):
    # the page multiplies the numerators (the brackets), here the coefficient itself times its denominator
    lead = {1: 4, 2: 6, 3: 1}[idx]
    val = sp.expand(flat(page_bern[idx].subs(on_curve) * lead * factor))
    check("numerator %d times its factor is %s (ascending powers of c)" % (idx, page), sp.Poly(val, c).all_coeffs()[::-1] == page)
    nums.append(fmpz_poly(page))


def real_roots(poly):
    """isolated real roots of an integer polynomial, as arb balls, by certified complex isolation"""
    out = []
    for z, mult in poly.complex_roots():
        if z.imag.contains(0):
            # a root ball meeting the real axis: isolating balls are conjugation-symmetric, so the root is real
            out.append((z.real, mult))
    return out


ctx.prec = 200
for i, p in enumerate(nums, 1):
    rr = real_roots(p)
    inside = [x for x, _ in rr if not (x < 0 or x > 1)]
    check("numerator %d has no root in [0,1] and is 1, 3 or 1 at c = 0" % i, inside == [] and int(p(0)) > 0,
          "real roots: " + (", ".join(x.str(8, radius=False) for x, _ in rr) or "none"))
check("fifth coefficient = (4/3)(2 lambda + 3 s - 1) + (4/3) lambda",
      sp.expand(page_bern[4] - sp.Rational(4, 3) * page_bern[3] - sp.Rational(4, 3) * lamb) == 0)


# an independent interval proof of Q(r) > 0 that does not use the Bernstein form
def box(lo, hi):
    return arb((arb(lo) + arb(hi)) / 2).union(arb(lo)).union(arb(hi))


def quartic(rb, cb, shift=0):
    l = 3 * (1 - cb) ** 2 / (2 * (2 - cb))
    ss = cb * cb
    return ((rb / 3 + l) * rb + (2 * l + ss - 1)) * rb * rb + (2 * ss + l - arb(2) / 3 - shift) * rb + ss


def positive_everywhere(c0, c1, shift=0.0, limit=20000):
    stack, count = [(Q(0), Q(1), Q(c0), Q(c1))], 0
    lowest = None
    while stack:
        r0, r1, c0_, c1_ = stack.pop()
        count += 1
        if count > limit:
            return False, count, lowest
        val = quartic(box(fmpq(r0.numerator, r0.denominator), fmpq(r1.numerator, r1.denominator)),
                      box(fmpq(c0_.numerator, c0_.denominator), fmpq(c1_.numerator, c1_.denominator)), shift)
        if val > 0:
            continue
        mid = quartic(arb(fmpq((r0 + r1).numerator, 2 * (r0 + r1).denominator)),
                      arb(fmpq((c0_ + c1_).numerator, 2 * (c0_ + c1_).denominator)), shift)
        if mid < 0:
            return False, count, mid
        if r1 - r0 >= c1_ - c0_:
            h = (r0 + r1) / 2
            stack += [(r0, h, c0_, c1_), (h, r1, c0_, c1_)]
        else:
            h = (c0_ + c1_) / 2
            stack += [(r0, r1, c0_, h), (r0, r1, h, c1_)]
    return True, count, lowest


ctx.prec = 80
# for 0 <= c <= 1/20 every coefficient of the quartic is nonnegative: lambda decreases in c, so test at c = 1/20
l0 = Q(3) * (1 - Q(1, 20)) ** 2 / (2 * (2 - Q(1, 20)))
check("for 0 <= c <= 1/20 all coefficients of the quartic are nonnegative (lambda >= %s)" % l0,
      2 * l0 - 1 >= 0 and l0 - Q(2, 3) >= 0)
ok, boxes, _ = positive_everywhere(Q(1, 20), Q(1))
check("for 1/20 <= c <= 1, 0 <= r <= 1 the quartic is positive: interval subdivision, no Bernstein form", ok, "%d boxes" % boxes)
ok, boxes, _ = positive_everywhere(Q(1, 20), Q(1), shift=0.25)
must_fail("the same with the coefficient of r lowered by 1/4", ok)
check("for r >= 1 the sum A + D is 4/3 - 4(lambda r + s)",
      zero((A + (-2 * r + lamb + phi.subs(d, 1))) - (sp.Rational(4, 3) - 4 * (lamb * r + S))))

# the two maxima, with explicit squares instead of a derivative test
Psi = lamb * r ** 2 + 2 * S * r
rel = {S: 1 - lamb * (1 + b)}                 # lambda = (1-s)/(1+b)
up = sp.expand((A - Psi).subs(rel))
check("(A-Psi)(b) - (A-Psi)(r) = lambda (r-b)^2 for r <= R", sp.expand(up.subs(r, b) - up - lamb * (r - b) ** 2) == 0)
check("beyond R the slope of A - Psi is 2 lambda (b - R)",
      sp.expand((sp.diff(A, r) - (2 * lamb * sp.Symbol("R") + 2 * S)).subs(rel) - 2 * lamb * (b - sp.Symbol("R"))) == 0)
down = flat(D + Psi)
check("(D+Psi)(c) - (D+Psi)(r) = (r-c)^2 (1 + r(r+2c)/3)/r for 0 < r <= 1, s = c^2",
      zero((down.subs(r, c) - down).subs(S, c ** 2) - (r - c) ** 2 * (1 + r * (r + 2 * c) / 3) / r))
D1 = -2 * r + lamb + phi.subs(d, 1)           # r >= 1
check("for 1 <= r <= R the slope of D + Psi is 2 lambda (r - b) - 4 lambda, hence <= -4 lambda when r <= b",
      sp.expand((sp.diff(D1 + Psi, r)).subs(rel) - (2 * lamb * (r - b) - 4 * lamb)) == 0)
check("if R = 1, the slope of D + Psi beyond one is -2 + 2s < 0",
      sp.expand(sp.diff(D1, r) + 2 * lamb + 2 * S - (-2 + 2 * S)) == 0)
maxA = up.subs(r, b)
maxD = down.subs(r, c)
total = flat((maxA + maxD.subs(rel)).subs(lamb, (1 - c ** 2) / (1 + b)))
target = flat(G_page - (1 - c ** 2) / (1 + b) * m_page - c ** 2 * L_page)
check("sum of the two maxima = G - lambda m - s L identically in b and c (only lambda = (1-s)/(1+b), s = c^2)", zero(total - target))
check("and it vanishes exactly when b(1-c^2) = 1/3 + c^2 + 2c - (2/3)c^3",
      zero(target - (b * (1 - c ** 2) - (sp.Rational(1, 3) + c ** 2 + 2 * c - sp.Rational(2, 3) * c ** 3))))
must_fail("the sum vanishes for b = 1/3 + c", zero(target.subs(b, sp.Rational(1, 3) + c)))

# ---------------------------------------------------------------- 4. the transition
print("4. The transition")
lhs = sp.together(4 * q * M_c ** 2 - e_c)
want = 64 * q * c * (2 - c) ** 4 - 9 * (3 - c) * (1 - c) ** 2 * (c ** 2 - 3 * c + 4)
ratio = sp.factor(flat(lhs / want))
check("4 q M^2 - e = [64 q c(2-c)^4 - 9(3-c)(1-c)^2(c^2-3c+4)] times a positive factor", zero(ratio - c / (9 * (3 - c) ** 2 * (1 - c) ** 2)), str(ratio))
quint = sp.Poly(sp.expand(want.subs(q, 1)), c)
content, prim = quint.primitive()
coeffs = [int(k) for k in prim.all_coeffs()[::-1]]
if coeffs[0] > 0:
    coeffs = [-k for k in coeffs]
check("for q = 1 it is 73c^5 - 584c^4 + 1770c^3 - 2444c^2 + 1357c - 108 up to a constant", coeffs == [-108, 1357, -2444, 1770, -584, 73], "content %s" % content)
poly = fmpz_poly(coeffs)
ctx.prec = 300
roots = real_roots(poly)
allr = poly.complex_roots()
check("the quintic has three simple real roots and one complex pair",
      len(roots) == 3 and len(allr) == 5 and all(m == 1 for _, m in allr), ", ".join(x.str(12, radius=False) for x, _ in roots))
inside = [x for x, _ in roots if x > 0 and x < 1]
outside = [x for x, _ in roots if x < 0 or x > 1]
check("exactly one of them lies in (0,1)", len(inside) == 1 and len(outside) == 2)
root = inside[0]


def val(x):
    return sum(Q(k) * x ** i for i, k in enumerate(coeffs))


lo, hi = Q(0), Q(1)
check("signs at the ends of [0,1]: negative at 0, positive at 1", val(lo) < 0 < val(hi), "%s, %s" % (val(lo), val(hi)))
for _ in range(220):
    mid = (lo + hi) / 2
    if val(mid) < 0:
        lo = mid
    else:
        hi = mid
bis = arb(fmpq(lo.numerator, lo.denominator)).union(arb(fmpq(hi.numerator, hi.denominator)))
check("bisection in fractions and the certified isolation give the same root", root.overlaps(bis))
p_lo, p_hi = Q(9465031532071563963, 10 ** 20), Q(9465031532071563964, 10 ** 20)
check("0.09465031532071563963 < c_* < 0.09465031532071563964 (strict, rational comparison)", p_lo < lo and hi < p_hi and val(p_lo) < 0 < val(p_hi))
must_fail("c_* below 0.09465031532071563963", hi < p_lo)
kap = lambda x: 2 * (3 - x) / (x * (x * x - 3 * x + 4))
k_lo, k_hi = kap(hi), kap(lo)
P_lo, P_hi = Q(1648083314679054794, 10 ** 17), Q(1648083314679054796, 10 ** 17)
check("16.48083314679054794 < kappa_c < 16.48083314679054796 (from the bisection ends)", P_lo < k_lo and k_hi < P_hi)
check("substituting the two rational ends of the page already gives that interval", P_lo < kap(p_hi) and kap(p_lo) < P_hi,
      "ends: %d and %d in units of 10^-24" % (int(kap(p_hi) * 10 ** 24), int(kap(p_lo) * 10 ** 24)))
ctx.prec = 300
kball = 2 * (3 - root) / (root * (root * root - 3 * root + 4))
check("the ball evaluation of kappa_c lies in the same interval",
      kball > arb(fmpq(P_lo.numerator, P_lo.denominator)) and kball < arb(fmpq(P_hi.numerator, P_hi.denominator)))
print("        c_*     = " + root.str(45, radius=False))
print("        kappa_c = " + kball.str(45, radius=False))
eb = 2 / kball
Mb = eb.sqrt() / 2
print("        e = %s, M = %s, lambda = %s, b = %s" % (eb.str(15, radius=False), Mb.str(15, radius=False),
      (3 * (1 - root) ** 2 / (2 * (2 - root))).str(15, radius=False), (2 * (1 + root) * (2 - root) / (3 * (1 - root)) - 1).str(15, radius=False)))
check("the closed form of M at c_* agrees with sqrt(e)/2", (4 * root * (2 - root) ** 2 / (3 * (3 - root) * (1 - root))).overlaps(Mb))
must_fail("kappa_c below 16.48083314679054795", k_hi < Q(1648083314679054795, 10 ** 17))
# uniqueness for every q
Phi = 64 * c * (2 - c) ** 4 / (9 * (3 - c) * (1 - c) ** 2 * (c ** 2 - 3 * c + 4))
dPhi = sp.factor(sp.diff(Phi, c))
n, dn = sp.fraction(sp.together(dPhi))
core = sp.factor(n)
np_, dp_ = sp.Poly(sp.expand(n), c), sp.Poly(sp.expand(dn), c)
if dp_.eval(sp.Rational(1, 2)) < 0:
    np_, dp_ = -np_, -dp_
np_int = fmpz_poly([int(k) for k in np_.primitive()[1].all_coeffs()[::-1]])
rr = [x for x, _ in real_roots(np_int) if x > 0 and x < 1]
check("d/dc of 1/q = 64c(2-c)^4/[9(3-c)(1-c)^2(c^2-3c+4)] has no zero in (0,1) and is positive at 1/2", rr == [] and np_.eval(sp.Rational(1, 2)) > 0, str(core))
check("1/q runs from 0 at c = 0 to infinity at c = 1: each A, T, rho gives exactly one c in (0,1)",
      Phi.subs(c, 0) == 0 and flat(Phi * (1 - c) ** 2).subs(c, 1) == sp.Rational(16, 9))
sq = sp.factor(sp.together(sp.diff(M_c ** 2 / e_c, c)))
check("second route: d/dc (M^2/e) is that derivative divided by 4, so M/sqrt(e) increases strictly", zero(sq - dPhi / 4))
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
