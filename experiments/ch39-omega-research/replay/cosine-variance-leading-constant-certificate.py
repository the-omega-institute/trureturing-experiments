"""Leading constant 2*3^(-5/4) of centred second-moment estimates for variance from noisy cosine readings.

Setting (see cosine-variance-leading-constant.md next to this file).  G has a law on [g, inf) with
E G^2 <= 247 and E G^4 <= 73653, where g is the first positive zeta ordinate; L = 73653 - g^4.
For nodes tau_i > 0 and real weights w_i with sum_i w_i tau_i^2 = 2 put
    Phi(y)   = sum_i w_i (1 - cos(tau_i y)),
    kappa(y) = (Phi(y) - y^2) / y^4 = sum_i w_i tau_i^4 E(tau_i y),   E(u) = (1 - cos u - u^2/2) / u^4,
    W        = sum_i |w_i|.
If -lam <= kappa <= lam' on (0, inf), the centred estimate has leading constant sqrt(2 (lam + lam') W) sqrt(L).

Checks.
  (1) Exact algebra behind the lower bound (81 lam + lam') W >= 6 sqrt3: cos u - cos 3u = 4 cos u (1 - cos^2 u);
      64/27 - (4x - 4x^3)^2 = (16/27)(1 - 3x^2)^2 (4 - 3x^2); the constants 16/S = 6 sqrt3 with S = 8/(3 sqrt3),
      ((2/81) 6 sqrt3)^2 = (2*3^(-5/4))^4, and the two-point constant of the arbitrary-height model.
  (2) The nodes t = (theta0, pi - theta0, pi + theta0, 2 pi - theta0), theta0 = arccos(1/sqrt3), with weights
      fixed by sum w t^2 = 2, Phi(1) = 1, Phi'(1) = 2, Phi(3) = 5.  Since cos t_i = e_i/sqrt3 with
      e = (+, -, -, +) and sin t_i = s_i sqrt(2/3) with s = (+, +, -, -), the system is equivalent to
          w1 + w4 = (5 + 3 sqrt3)/4,  w2 + w3 = (5 - 3 sqrt3)/4,
          w1 + w2 = P = (sqrt6 + t3 (w2 + w3) + t4 (w1 + w4)) / (2 pi),
          (pi - theta0) w1 + theta0 w2 = Q = (t3^2 (w2 + w3) + t4^2 (w1 + w4) - 2) / (4 pi),
      which the program solves in closed form; the residuals of the four original equations are checked.
      Then: signs (+, -, -, +), W = 3 sqrt3 / 2, and -4/81 <= kappa <= 0 on (0, inf), so the constant is
      exactly 2*3^(-5/4).  Cover of (0, inf): (0, 1/8] by |kappa(y) - kappa(0+)| <= y^2 sum |w| t^6 / 720;
      [1/8, 5/8], [23/16, 7/4], [17/4, 5] by first-order enclosures kappa(m) + kappa'(box) [-r, r] with
      bisection; [5/8, 23/16] by kappa'' < 0 with kappa(1) = kappa'(1) = 0; [7/4, 17/4] by kappa'' > 0 with
      kappa(3) = -4/81, kappa'(3) = 0 (exact consequences of the system); [5, inf) by -2N <= Phi <= 2P.
  (3) The integer nodes (7, 16, 30, 39) with decimal weights w2, w3, w4 and w1 fixed by sum w t^2 = 2:
      -2.650066 < kappa < 10^-6 on (0, inf) (cover (0, 1/128], [1/128, 1], [1, inf) as above), the exact
      rational inequality 2 (2.650066 + 10^-6) W < 0.50655746^2, and W < 0.0484139557; for the other side,
      kappa(0.4096706) < -2.6500651 and kappa(0.1364826) > 6.56e-7, so the constant exceeds 0.5065573.
  (4) Numbers quoted in the book, with g in [14.134725139, 14.134725145], the box for the first ordinate
      certified in Chapter 3 and Appendix C.14 of the book.
Each check prints one line "[ok] ..." or "[FAIL] ..."; the last line is "RESULT: as stated" when every check
passes, and the exit status is 1 otherwise.  Arb balls of python-flint 0.9.0, 128-bit precision.

Run with Python and python-flint 0.9.0 (no files are read; about one second on one core):
    python3 -B experiments/ch39-omega-research/replay/cosine-variance-leading-constant-certificate.py
"""
import sys
from fractions import Fraction as Fr
from math import factorial, isqrt

from flint import arb, ctx, fmpq, fmpq_poly

ctx.prec = 128
FAILED = []


def check(name, ok):
    print(("[ok] " if ok else "[FAIL] ") + name)
    if not ok:
        FAILED.append(name)


def ab(q):
    """exact rational -> arb ball"""
    q = Fr(q)
    return arb(fmpq(q.numerator, q.denominator))


# ---------------------------------------------------------------------------------------------
# E(u) = (1 - cos u - u^2/2)/u^4 and its first two derivatives on balls u > 0
#   E(u)   = sum_{j>=0} (-1)^(j+1) u^(2j) / (2j+4)!
#   E'(u)  = u * sum_{j>=1} (-1)^(j+1) 2j u^(2j-2) / (2j+4)!
#   E''(u) =     sum_{j>=1} (-1)^(j+1) 2j (2j-1) u^(2j-2) / (2j+4)!
# For |u| <= 3 the terms with j >= J are at most t_j = (2j)^2 3^(2j) / (2j+4)!, and t_(j+1)/t_j < 1/2,
# so the omitted tail is at most 2 t_J.
# ---------------------------------------------------------------------------------------------
J = 30
assert Fr(J + 1, J) ** 2 * 9 / ((2 * J + 5) * (2 * J + 6)) < Fr(1, 2)
TAIL = arb(0, ab(Fr(2 * (2 * J) ** 2 * 3 ** (2 * J), factorial(2 * J + 4))))
C0 = [ab(Fr((-1) ** (j + 1), factorial(2 * j + 4))) for j in range(J)]
C1 = [ab(Fr((-1) ** (j + 1) * 2 * j, factorial(2 * j + 4))) for j in range(1, J)]
C2 = [ab(Fr((-1) ** (j + 1) * 2 * j * (2 * j - 1), factorial(2 * j + 4))) for j in range(1, J)]


def horner(cs, z):
    s = arb(0)
    for c in reversed(cs):
        s = s * z + c
    return s


def Ed(U, d):
    if U < 3:
        z = U * U
        if d == 0:
            return horner(C0, z) + TAIL
        if d == 1:
            return U * horner(C1, z) + TAIL
        return horner(C2, z) + TAIL
    assert U > 2
    c, s = U.cos(), U.sin()
    if d == 0:
        return (1 - c) / U ** 4 - 1 / (2 * U ** 2)
    if d == 1:
        return s / U ** 4 - 4 * (1 - c) / U ** 5 + 1 / U ** 3
    return c / U ** 4 - 8 * s / U ** 5 + 20 * (1 - c) / U ** 6 - 3 / U ** 4


def kap(w, t, Y, d=0):
    return sum((wi * ti ** (4 + d) * Ed(ti * Y, d) for wi, ti in zip(w, t)), arb(0))


def ball(p, q):
    return ab((p + q) / 2) + arb(0, ab((q - p) / 2))


def boxes(a, b, width):
    out, p = [], Fr(a)
    while p < b:
        q = min(p + width, Fr(b))
        out.append((p, q, 0))
        p = q
    return out


def first_order(w, t, lo, hi, a, b, width, maxdepth=40):
    """lo < kappa < hi on [a, b]: kappa(m) + kappa'([m-r, m+r]) [-r, r], bisecting where needed"""
    stack, n = boxes(a, b, width), 0
    while stack:
        p, q, dep = stack.pop()
        n += 1
        m, r = (p + q) / 2, (q - p) / 2
        enc = kap(w, t, ab(m)) + kap(w, t, ball(p, q), 1) * arb(0, ab(r))
        if enc > lo and enc < hi:
            continue
        if dep >= maxdepth:
            return False, n
        stack += [(p, m, dep + 1), (m, q, dep + 1)]
    return True, n


def curvature(w, t, sign, a, b, width, maxdepth=40):
    """sign * kappa'' > 0 on [a, b]"""
    stack, n = boxes(a, b, width), 0
    while stack:
        p, q, dep = stack.pop()
        n += 1
        if sign * kap(w, t, ball(p, q), 2) > 0:
            continue
        if dep >= maxdepth:
            return False, n
        m = (p + q) / 2
        stack += [(p, m, dep + 1), (m, q, dep + 1)]
    return True, n


def near_zero(w, t, lo, hi, ya):
    """(0, ya]: |kappa(y) - kappa(0+)| <= y^2 sum |w_i| t_i^6 / 720, kappa(0+) = -sum w_i t_i^4 / 24"""
    k0 = -sum((wi * ti ** 4 for wi, ti in zip(w, t)), arb(0)) / 24
    c6 = sum((abs(wi) * ti ** 6 for wi, ti in zip(w, t)), arb(0)) / 720
    enc = k0 + arb(0, 1) * c6 * ab(ya) ** 2
    return enc > lo and enc < hi


def far(w, t, lo, hi, Y):
    """[Y, inf): -2N <= Phi <= 2P gives -(y^2 + 2N)/y^4 <= kappa <= (2P - y^2)/y^4, the left side increasing"""
    assert all(wi > 0 or wi < 0 for wi in w)
    P = sum((wi for wi in w if wi > 0), arb(0))
    N = sum((-wi for wi in w if wi < 0), arb(0))
    Y = ab(Y)
    return 2 * P < Y ** 2 and hi >= 0 and -(Y ** 2 + 2 * N) / Y ** 4 > lo


# ---------------------------------------------------------------------------------------------
# (1) exact algebra
# ---------------------------------------------------------------------------------------------
x = fmpq_poly([0, 1])
T = [fmpq_poly([1]), x]
for _ in range(2):
    T.append(2 * x * T[-1] - T[-2])
check("cos u - cos 3u = 4 cos u (1 - cos^2 u)  (Chebyshev: x - T3(x) = 4x - 4x^3)", x - T[3] == 4 * x - 4 * x ** 3)
check("64/27 - (4x - 4x^3)^2 = (16/27)(1 - 3x^2)^2 (4 - 3x^2): |cos u - cos 3u| <= S = 8/(3 sqrt3), "
      "equality iff cos^2 u = 1/3",
      fmpq(64, 27) - (4 * x - 4 * x ** 3) ** 2 == fmpq(16, 27) * (1 - 3 * x ** 2) ** 2 * (4 - 3 * x ** 2))
S2 = Fr(64, 27)                                       # S^2
check("16/S = 6 sqrt3 and ((2/81) * 6 sqrt3)^2 = 16/243 = (2*3^(-5/4))^4",
      Fr(256) / S2 == 108 and Fr(4, 6561) * 108 == Fr(16, 243))
check("two-point pair (b, 3b), c = 2 eta / S = 3 sqrt3 eta / 4: half gap (4/9) sqrt(c L) = 2*3^(-5/4) sqrt(L eta)",
      4 / S2 == Fr(27, 16) and (Fr(16, 81) * 2) ** 2 / S2 == Fr(16, 243))
check("for t = pi m +- theta0: cos^2 t = 1/3, sin^2 t = 2/3 give cos 3t = -(5/3) cos t, sin 3t = sin t / 3",
      4 * Fr(1, 3) - 3 == Fr(-5, 3) and 3 - 4 * Fr(2, 3) == Fr(1, 3))
check("kappa(1) = 0, kappa'(1) = 0, kappa(3) = -4/81, kappa'(3) = (Phi'(1)/3 - 6)/81 - 4 (Phi(3) - 9)/243 = 0 "
      "and W = 4/S = 3 sqrt3/2 for weights of signs (-1)^m",
      Fr(1) - 1 == 0 and Fr(2) - 2 - 4 * (Fr(1) - 1) == 0 and Fr(5 - 9, 81) == Fr(-4, 81)
      and (Fr(2, 3) - 6) / 81 - 4 * Fr(5 - 9, 243) == 0 and 16 / S2 == Fr(27, 4))
check("one node (w = 2/t^2): -t^2/12 <= kappa <= 0, constant sqrt(2 (t^2/12)(2/t^2)) = 1/sqrt3 > 2*3^(-5/4)",
      2 * Fr(1, 12) * 2 == Fr(1, 3) and Fr(1, 3) ** 2 > Fr(16, 243))
check("2 cos theta0 = 2/sqrt3 is irrational and not an algebraic integer (12 is not a square; 3x^2 - 4 not monic)",
      isqrt(12) ** 2 != 12)

# ---------------------------------------------------------------------------------------------
# (2) four special nodes
# ---------------------------------------------------------------------------------------------
PI, R3 = arb.pi(), arb(3).sqrt()
TH = (1 / R3).acos()
t4 = [TH, PI - TH, PI + TH, 2 * PI - TH]
A14, A23 = (5 + 3 * R3) / 4, (5 - 3 * R3) / 4
P = (arb(6).sqrt() + t4[2] * A23 + t4[3] * A14) / (2 * PI)
Q = (t4[2] ** 2 * A23 + t4[3] ** 2 * A14 - 2) / (4 * PI)
w1 = (Q - TH * P) / (PI - 2 * TH)
w2 = P - w1
w4 = [w1, w2, A23 - w2, A14 - w1]
res = [sum((wi * ti ** 2 for wi, ti in zip(w4, t4)), arb(0)) - 2,
       sum((wi * (1 - ti.cos()) for wi, ti in zip(w4, t4)), arb(0)) - 1,
       sum((wi * ti * ti.sin() for wi, ti in zip(w4, t4)), arb(0)) - 2,
       sum((wi * (1 - (3 * ti).cos()) for wi, ti in zip(w4, t4)), arb(0)) - 5]
check("closed-form weights (" + ", ".join(wi.str(12, radius=False) for wi in w4) + ") satisfy sum w t^2 = 2, "
      "Phi(1) = 1, Phi'(1) = 2, Phi(3) = 5 (residual balls contain 0, radius < 1e-30)",
      all(r.contains(0) and r.rad() < 1e-30 for r in res))
check("weights have signs (+, -, -, +) = (-1)^m", w4[0] > 0 and w4[1] < 0 and w4[2] < 0 and w4[3] > 0)
W4 = sum((abs(wi) for wi in w4), arb(0))
check("sum |w| = 3 sqrt3 / 2", W4.overlaps(3 * R3 / 2) and W4.rad() < 1e-30)
LO4q, HI4q = Fr(-4, 81), Fr(0)          # claimed bounds
LO4, HI4 = ab(LO4q), ab(HI4q)
check("ball values agree with kappa(1) = 0, kappa'(1) = 0, kappa(3) = -4/81, kappa'(3) = 0",
      kap(w4, t4, arb(1)).contains(0) and kap(w4, t4, arb(1), 1).contains(0)
      and kap(w4, t4, arb(3)).overlaps(-arb(4) / 81) and kap(w4, t4, arb(3), 1).contains(0))
PIECES = [(Fr(0), Fr(1, 8)), (Fr(1, 8), Fr(5, 8)), (Fr(5, 8), Fr(23, 16)), (Fr(23, 16), Fr(7, 4)),
          (Fr(7, 4), Fr(17, 4)), (Fr(17, 4), Fr(5))]          # then [5, inf)
check("the pieces (0,1/8], [1/8,5/8], [5/8,23/16], [23/16,7/4], [7/4,17/4], [17/4,5], [5,inf) cover (0,inf); "
      "1 lies in the concave piece and 3 in the convex piece",
      all(a[1] == b[0] for a, b in zip(PIECES, PIECES[1:])) and PIECES[-1][1] == 5
      and PIECES[2][0] < 1 < PIECES[2][1] and PIECES[4][0] < 3 < PIECES[4][1])
check("(0, 1/8]: -4/81 < kappa < 0 (Taylor bound)", near_zero(w4, t4, LO4, HI4, Fr(1, 8)))
n_fo, ok_fo = 0, True
for a, b in [(Fr(1, 8), Fr(5, 8)), (Fr(23, 16), Fr(7, 4)), (Fr(17, 4), Fr(5))]:
    ok, n = first_order(w4, t4, LO4, HI4, a, b, Fr(1, 256))
    ok_fo, n_fo = ok_fo and ok, n_fo + n
check("[1/8, 5/8], [23/16, 7/4], [17/4, 5]: -4/81 < kappa < 0 (%d boxes)" % n_fo, ok_fo)
ok, n = curvature(w4, t4, -1, Fr(5, 8), Fr(23, 16), Fr(1, 256))
ends = kap(w4, t4, ab(Fr(5, 8))) > LO4 and kap(w4, t4, ab(Fr(23, 16))) > LO4
check("[5/8, 23/16]: kappa'' < 0 (%d boxes), so kappa <= kappa(1) = 0 <= the upper claim; ends above -4/81" % n,
      ok and ends and Fr(0) <= HI4q)
ok, n = curvature(w4, t4, +1, Fr(7, 4), Fr(17, 4), Fr(1, 256))
ends = kap(w4, t4, ab(Fr(7, 4))) < HI4 and kap(w4, t4, ab(Fr(17, 4))) < HI4
check("[7/4, 17/4]: kappa'' > 0 (%d boxes), so kappa >= kappa(3) = -4/81 >= the lower claim; ends below 0" % n,
      ok and ends and Fr(-4, 81) >= LO4q)
check("[5, inf): -4/81 < kappa < 0", far(w4, t4, LO4, HI4, 5))
const4 = (2 * ab(HI4q - LO4q) * W4).sqrt()
JS = 2 * arb(3) ** (arb(-5) / 4)
check("four nodes: -4/81 <= kappa <= 0 on (0, inf) and sqrt(2 (4/81) W) = 2*3^(-5/4) = %s" % JS.str(12),
      const4.overlaps(JS))

# ---------------------------------------------------------------------------------------------
# (3) integer nodes (7, 16, 30, 39)
# ---------------------------------------------------------------------------------------------
tL = [7, 16, 30, 39]
wLq = [None, Fr(-38862949039, 10 ** 14), Fr(-530112405121, 10 ** 15), Fr(169378287026, 10 ** 15)]
wLq[0] = (2 - sum(wi * ti ** 2 for wi, ti in zip(wLq[1:], tL[1:]))) / tL[0] ** 2
WLq = sum(abs(wi) for wi in wLq)
LOL, HIL = Fr(-2650066, 10 ** 6), Fr(1, 10 ** 6)
check("23/7 is a convergent of pi/theta0 (|pi/theta0 - 23/7| < 1/98) and (7,16,30,39) = (q, p-q, p+q, 2p-q)",
      abs(PI / TH - ab(Fr(23, 7))) < ab(Fr(1, 98)) and tL == [7, 23 - 7, 23 + 7, 46 - 7])
check("integer nodes: sum w t^2 = 2 exactly, w1 = %.13e, sum |w| = %.13e" % (float(wLq[0]), float(WLq)),
      sum(wi * ti ** 2 for wi, ti in zip(wLq, tL)) == 2)
wL, tLa = [ab(wi) for wi in wLq], [arb(ti) for ti in tL]
lo, hi = ab(LOL), ab(HIL)
okA = near_zero(wL, tLa, lo, hi, Fr(1, 128))
okB, nB = first_order(wL, tLa, lo, hi, Fr(1, 128), Fr(1), Fr(1, 1024))
okC = far(wL, tLa, lo, hi, 1)
check("integer nodes: -2.650066 < kappa < 1e-6 on (0, inf): (0, 1/128] Taylor, [1/128, 1] %d boxes, [1, inf)" % nB,
      okA and okB and okC)
check("exact: 2 (2.650066 + 1e-6) sum|w| < 0.50655746^2, i.e. the constant is below 0.50655746",
      2 * (-LOL + HIL) * WLq < Fr(50655746, 10 ** 8) ** 2)
check("sum |w| < 0.0484139557 and 2 (2.650066 + 1e-6) * 0.0484139557 < 0.50655746^2",
      WLq < Fr(484139557, 10 ** 10) and 2 * (-LOL + HIL) * Fr(484139557, 10 ** 10) < Fr(50655746, 10 ** 8) ** 2)
check("0.50655746 < 1.000001 * 2*3^(-5/4)", ab(Fr(50655746, 10 ** 8)) < JS * ab(Fr(1000001, 10 ** 6)))
k_lo, k_hi = kap(wL, tLa, ab(Fr(4096706, 10 ** 7))), kap(wL, tLa, ab(Fr(1364826, 10 ** 7)))
c_lo = (2 * (ab(Fr(26500651, 10 ** 7)) + ab(Fr(656, 10 ** 9))) * ab(WLq)).sqrt()
check("integer nodes, other side: kappa(0.4096706) < -2.6500651 and kappa(0.1364826) > 6.56e-7, so the constant "
      "exceeds 0.5065573 > 1.0000003 * 2*3^(-5/4)",
      k_lo < ab(Fr(-26500651, 10 ** 7)) and k_hi > ab(Fr(656, 10 ** 9)) and c_lo > ab(Fr(5065573, 10 ** 7))
      and ab(Fr(5065573, 10 ** 7)) > JS * ab(Fr(10000003, 10 ** 7)))

# ---------------------------------------------------------------------------------------------
# (4) numbers quoted in the book
# ---------------------------------------------------------------------------------------------
G = ab(Fr(14134725139, 10 ** 9)).union(ab(Fr(14134725145, 10 ** 9)))
L = 73653 - G ** 4
RL = L.sqrt()
check("(1/2) sqrt(L) in (91.83, 91.84) and 2*3^(-5/4) sqrt(L) in (93.04, 93.05)",
      RL / 2 > ab(Fr(9183, 100)) and RL / 2 < ab(Fr(9184, 100))
      and JS * RL > ab(Fr(9304, 100)) and JS * RL < ab(Fr(9305, 100)))
check("ratio 4*3^(-5/4) in (1.0131, 1.0132)", 2 * JS > ab(Fr(10131, 10 ** 4)) and 2 * JS < ab(Fr(10132, 10 ** 4)))
check("0.50655746 sqrt(L) < 93.043", ab(Fr(50655746, 10 ** 8)) * RL < ab(Fr(93043, 1000)))
hcoef = (2 * ab(WLq) / ((ab(-LOL) + ab(HIL)) * L)) ** (arb(1) / 4)
check("integer nodes at the optimal scale: h = theta = %s eta^(1/4), in (0.0322, 0.0324); mean part needs "
      "N >= 2k/(14 h) = %s k eta^(-1/4)" % (hcoef.str(5, radius=False), (2 / (14 * hcoef)).str(4, radius=False)),
      hcoef > ab(Fr(322, 10 ** 4)) and hcoef < ab(Fr(324, 10 ** 4)))

print("RESULT: as stated" if not FAILED else "RESULT: FAILED (%d)" % len(FAILED))
sys.exit(0 if not FAILED else 1)
