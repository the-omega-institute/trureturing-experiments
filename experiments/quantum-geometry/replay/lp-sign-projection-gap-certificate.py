#!/usr/bin/env python3
"""Replay certificate: sign-average lower bounds for the projection constant of l_p^d
and the strict gap below it for the convex-hull chordal reconstruction cap.

Notation.  M_d(x) = E|sum_i eps_i x_i| over uniform signs, A_d = M_d(1,...,1),
r(s) = Gamma((s+1)/2) / (sqrt(pi) Gamma(s/2+1)),  g(s) = s r(s)  (so g(d) = A_d for even d),
q = 1/p,  F(s) = s^(-q) r(s),  Phi(u) = F(1/u) = u^(1+q) g(1/u).

Even d.  mu = A_d d^(-q), U = mu^p, u0 = 1/d, l(u) = Phi(u0) + Phi'(u0)(u-u0).
  Checked: l(0) < 0, Phi >= l on (0, U].  (Phi is convex near u0, increasing everywhere.)
Odd d.   a = A_d/d, mu = A_{d-1}(d-1)^(-q), U = mu^p,
  H(s) = s^(1-q) (theta r(s) + (1-theta) a), theta defined by H'(d-1) = 0.
  Checked: 0 < theta < 1 and H >= mu on [1/U, infinity).
Gap.     C_{d,p} = 2 (2d/(d+1))^(1/p),  Q_{d,p} = rho/(1-rho), rho^p = 2^(1-p) d/(d+1);
  Lambda_{d,p} = A_d (even d), A_{d-1} (d/(d-1))^(1/p) (odd d).
  Checked: the cap is strictly below Lambda at the stated left end of each interval.

All quantities are enclosed with interval arithmetic (mpmath.iv, 160-bit).  The digamma
and trigamma differences are evaluated as convergent series whose tails are bracketed by
the midpoint and trapezoid rules for convex decreasing terms.  Exit status is nonzero on
any failure.  Requires Python 3 and mpmath.
"""
import sys
from fractions import Fraction as Fr
from math import comb
from mpmath import iv

iv.prec = 160
HALF = iv.mpf(1) / 2
NTERMS = 400


def I(x):
    x = Fr(x)
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def is_pos(x):
    return (x > 0) is True


def lower_fr(x):
    s, m, e, _ = x._mpi_[0]
    v = Fr(m) * 2 ** e if e >= 0 else Fr(m, 2 ** (-e))
    return -v if s else v


def upper_fr(x):
    s, m, e, _ = x._mpi_[1]
    v = Fr(m) * 2 ** e if e >= 0 else Fr(m, 2 ** (-e))
    return -v if s else v


def A(d):
    return Fr(d * comb(d - 1, (d - 1) // 2), 2 ** (d - 1))


def hull(lo, hi):
    # an interval containing every number between a value of lo and a value of hi
    return lo + (hi - lo) * iv.mpf([0, 1])


def r(s):
    return iv.exp(iv.loggamma((s + 1) / 2) - iv.loggamma(s / 2 + 1)) / iv.sqrt(iv.pi)


def v(s):
    # v(s) = (psi(z+1/2) - psi(z))/2 = (1/4) sum_k 1/((z+k)(z+k+1/2)),  z = (s+1)/2
    z = (s + 1) / 2
    tot = iv.mpf(0)
    for k in range(NTERMS):
        tot += 1 / ((z + k) * (z + k + HALF))
    n = NTERMS
    t_lo = 2 * iv.log((z + n + HALF) / (z + n)) + 1 / ((z + n) * (z + n + HALF)) / 2
    t_hi = 2 * iv.log((z + n) / (z + n - HALF))
    return (tot + hull(t_lo, t_hi)) / 4


def w(s):
    # w(s) = (psi1(z) - psi1(z+1/2))/4 = (1/4) sum_k [(z+k)^-2 - (z+k+1/2)^-2]
    z = (s + 1) / 2
    tot = iv.mpf(0)
    for k in range(NTERMS):
        tot += 1 / (z + k) ** 2 - 1 / (z + k + HALF) ** 2
    n = NTERMS
    f_n = 1 / (z + n) ** 2 - 1 / (z + n + HALF) ** 2
    t_lo = 1 / (z + n) - 1 / (z + n + HALF) + f_n / 2
    t_hi = 1 / (z + n - HALF) - 1 / (z + n)
    return (tot + hull(t_lo, t_hi)) / 4


def powr(x, e):
    return iv.exp(e * iv.log(x))


def bisect(lowfun, a, b, depth=0, maxdepth=50):
    """Certify lowfun(a, b) > 0, where lowfun is a lower bound valid on [a, b]."""
    stack = [(a, b, 0)]
    count = 0
    while stack:
        x, y, dep = stack.pop()
        if is_pos(lowfun(x, y)):
            count += 1
            continue
        if dep >= maxdepth:
            raise AssertionError("interval check failed near %s" % float(x))
        m = (x + y) / 2
        stack.append((x, m, dep + 1))
        stack.append((m, y, dep + 1))
    return count


FAIL = []


def ok(cond, msg):
    if cond:
        print("[ok] " + msg)
    else:
        print("[FAIL] " + msg)
        FAIL.append(msg)


def even_certificate(d, p1, tang=Fr(1, 3)):
    p = I(p1)
    qq = 1 / p
    dd = I(d)
    mu = I(A(d)) * powr(dd, -qq)
    U = powr(mu, p)
    F = lambda s: powr(s, -qq) * r(s)
    c0 = F(dd)
    c1 = dd * dd * c0 * (qq / dd + v(dd))      # Phi'(1/d) = s^2 F(s) (q/s + v(s)) at s = d
    l0 = c0 - c1 / dd
    if not (is_pos(iv.mpf(10) ** -40 - abs(dd * c0 - mu)) and is_pos(c1) and is_pos(-l0)):
        return False, "identity d*Phi(1/d)=mu, slope or intercept"
    uz = lower_fr(-l0 / c1)

    def kf(sa, sb):    # lower bound of (s F'' + 2F')/F on [sa, sb]
        A_, B_ = I(sa), I(sb)
        vb = v(B_)
        return A_ * w(B_) + A_ * vb * vb - 2 * (1 - qq) * v(A_) - qq * (1 - qq) / A_

    def low(a, b):     # Phi increasing, l increasing
        return F(1 / I(a)) - (c0 + c1 * (I(b) - 1 / dd))
    try:
        n1 = bisect(kf, Fr(d) / (1 + tang), Fr(d) / (1 - tang))
        n2 = bisect(low, uz, Fr(1, d) * (1 - tang)) + bisect(low, Fr(1, d) * (1 + tang), upper_fr(U))
    except AssertionError as e:
        return False, str(e)
    return True, "convex pieces %d, intervals %d" % (n1, n2)


def odd_certificate(d, p1, delta=Fr(1)):
    p = I(p1)
    qq = 1 / p
    a = I(A(d)) / d
    s0 = I(d - 1)
    mu = I(A(d - 1)) * powr(s0, -qq)
    U = powr(mu, p)
    h0 = powr(s0, 1 - qq) * r(s0)               # h(d-1), equals mu
    if not (is_pos(iv.mpf(10) ** -40 - abs(h0 - mu)) and
            is_pos(iv.mpf(10) ** -40 - abs(a * powr(s0, 1 - qq) - mu))):
        return False, "identities at d-1"
    hp = h0 * ((1 - qq) / s0 - v(s0))            # h'(d-1)
    lp = a * (1 - qq) * powr(s0, -qq)
    th = lp / (lp - hp)
    if not (is_pos(th) and is_pos(1 - th)):
        return False, "theta range"

    def h2(sa, sb):    # lower bound of s^(q+1) H''(s) on [sa, sb]
        A_, B_ = I(sa), I(sb)
        rA, rB, vA, vB = r(A_), r(B_), v(A_), v(B_)
        return (A_ * A_ * th * rB * (w(B_) + vB * vB) - 2 * (1 - qq) * B_ * th * rA * vA
                - qq * (1 - qq) * (th * rA + (1 - th) * a))

    def low(sa, sb):   # s^(1-q) increasing, r decreasing
        return powr(I(sa), 1 - qq) * (th * r(I(sb)) + (1 - th) * a) - mu
    sbig = upper_fr(powr(mu / ((1 - th) * a), p / (p - 1))) + 1
    try:
        n1 = bisect(h2, Fr(d - 1) - delta, Fr(d - 1) + delta)
        n2 = bisect(low, lower_fr(1 / U), Fr(d - 1) - delta) + bisect(low, Fr(d - 1) + delta, sbig)
    except AssertionError as e:
        return False, str(e)
    return True, "theta in [%s, %s], convex pieces %d, intervals %d" % (
        iv.nstr(th.a, 8), iv.nstr(th.b, 8), n1, n2)


def Lam(d, p):
    return I(A(d)) if d % 2 == 0 else I(A(d - 1)) * powr(I(Fr(d, d - 1)), 1 / p)


def C(d, p):
    return 2 * powr(I(Fr(2 * d, d + 1)), 1 / p)


def Q(d, p):
    rho = powr(powr(iv.mpf(2), 1 - p) * I(Fr(d, d + 1)), 1 / p)
    return rho / (1 - rho)


# certified exponent p1(d): sign-average bound holds on [1, p1]
P1 = {5: "1.338", 6: "1.628", 7: "1.471", 8: "1.669", 9: "1.535", 10: "1.698", 11: "1.578",
      12: "1.718", 13: "1.610", 14: "1.735", 15: "1.635", 16: "1.747", 17: "1.655",
      18: "1.758", 19: "1.671", 20: "1.767", 21: "1.685", 22: "1.775"}
# left end of the new gap interval and the cap used there (C: convex-hull cap, Q: direct insertion)
LEFT = {10: ("1.6977", "Q"), 12: ("1.6187", "Q"), 13: ("1.5784", "Q"), 14: ("1.5615", "Q"),
        15: ("1.4622", "C"), 16: ("1.4002", "C"), 17: ("1.2737", "C"), 18: ("1.2474", "C"),
        19: ("1.1473", "C"), 20: ("1.1376", "C"), 21: ("1.0555", "C"), 22: ("1.0545", "C")}
# left end of the previously known interval [p'_d, 2]
PPRIME = {12: "1.774", 13: "1.759", 14: "1.746", 15: "1.734", 16: "1.724", 17: "1.714",
          18: "1.704", 19: "1.691", 20: "1.669", 21: "1.634", 22: "1.617"}

if __name__ == "__main__":
    for d in range(2, 23, 2):
        ok(is_pos(iv.mpf(10) ** -40 - abs(d * r(I(d)) - I(A(d)))), "g(%d) = A_%d = %s" % (d, d, A(d)))
    for d in range(5, 23):
        p1 = Fr(P1[d])
        good, info = (even_certificate if d % 2 == 0 else odd_certificate)(d, p1)
        lam = "A_%d" % d if d % 2 == 0 else "A_%d (%d/%d)^(1/p)" % (d - 1, d, d - 1)
        ok(good, "d=%d: M_d(x) >= mu ||x||_p at p=%s, hence lambda(l_p^%d) >= %s for 1<=p<=%s (%s)"
           % (d, P1[d], d, lam, P1[d], info))
    for d in sorted(LEFT):
        pl, cap = LEFT[d]
        p = I(Fr(pl))
        val = (C if cap == "C" else Q)(d, p)
        ok(is_pos(Lam(d, p) - val) and Fr(pl) < Fr(P1[d]),
           "d=%d: %s_{d,p} < Lambda_{d,p} at p=%s, hence on [%s, %s]" % (d, cap, pl, pl, P1[d]))
    for d in (16, 18, 20, 21, 22):
        ok(Fr(P1[d]) >= Fr(PPRIME[d]),
           "d=%d: %s >= p'_d = %s, so the gap holds on [%s, 2]" % (d, P1[d], PPRIME[d], LEFT[d][0]))
    if FAIL:
        print("RESULT: failed (%d checks)" % len(FAIL))
        sys.exit(1)
    print("RESULT: as stated")
