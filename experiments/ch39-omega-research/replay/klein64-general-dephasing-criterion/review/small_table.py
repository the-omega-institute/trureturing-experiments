#!/usr/bin/env python3
"""small_table.py: (8.3) and the table of sufficient multiples for few slots, exact rational certificates.

Part 1  (8.3): every one-variable inequality used in the four cases, by exact root counting (Sturm), plus the
        algebraic identities as polynomial identities.
Part 2  D(a, W) = (a^2+W)^4 - [nu (1 + 4 sqrt(dW)) + 6dW + 4 d^2 sqrt(dW) + d^4], d = min(a, W), nu = n^(1/4).
        For given n find the smallest a (up to 1e-6) with D(a, W) > 0 for all W >= 0, certify it exactly, and
        compare with the table in section 8 of the note.
          W <= a (d = W): D = a^8 - nu + 4(a^6 - nu) W + 6(a^4 - 1) W^2 + 4(a^2 - 1) W^3        cubic in W
          W >= a (d = a), a = r^2, W = z^2, z >= r: D = (r^4 + z^2)^4 - nu(1 + 4 r z) - 6 r^2 z^2 - 4 r^5 z - r^8
        nu is replaced by a rational upper bound, r is rational, so both are rational polynomials.
Part 3  the monotonicity statement (D increases with a on 1 <= a <= 8 when nu <= 1.4 a^(13/2)).
Part 4  a dense grid and extreme points for (8.3) in 60-digit arithmetic.
"""
import sys
from fractions import Fraction as Fr
from math import isqrt
import sympy as sp
import mpmath as mp

x = sp.symbols('x', real=True)


def R(f):
    f = Fr(f)
    return sp.Rational(f.numerator, f.denominator)


def positive_on(poly, lo, hi=None, open_lo=False):
    """exact: poly > 0 on [lo, hi] (hi None: [lo, oo)); open_lo: on (lo, ...)"""
    P = sp.Poly(sp.expand(poly), x)
    lo = R(lo)
    if hi is None:
        if P.LC() <= 0:
            return False
        roots = P.count_roots(lo, sp.oo)
        test = lo + 1
    else:
        roots = P.count_roots(lo, R(hi))
        test = (lo + R(hi)) / 2
    at_lo = P.eval(lo)
    if open_lo and at_lo == 0:
        roots -= 1
    elif at_lo <= 0:
        return False
    return roots == 0 and P.eval(test) > 0


def part1():
    s, t, a, W = sp.symbols('s t a W', positive=True)
    vs = sum(s ** k for k in range(8))
    ok = True

    def chk(name, v):
        nonlocal ok
        ok = ok and bool(v)
        print('   [%s] %s' % ('ok' if v else 'NO', name))
    # expansion (a^2 + W)^4 - (6W^2 + 4W^3 + W^4)
    chk('(a^2+W)^4 - 6W^2 - 4W^3 - W^4 = a^8 + 4a^6 W + 6(a^4-1)W^2 + 4(a^2-1)W^3',
        sp.expand((a ** 2 + W) ** 4 - 6 * W ** 2 - 4 * W ** 3 - W ** 4 -
                  (a ** 8 + 4 * a ** 6 * W + 6 * (a ** 4 - 1) * W ** 2 + 4 * (a ** 2 - 1) * W ** 3)) == 0)
    rhs = (a ** 8 + 4 * a ** 6 * W + 6 * (a ** 4 - 1) * W ** 2 + 4 * (a ** 2 - 1) * W ** 3).subs(W, t * a).subs(a, s ** 2)
    chk('right side of (8.3) in s, t: s^16 + 4 t s^14 + 6 t^2 s^4 (s-1) vs + 4 t^3 s^6 (s^4-1)',
        sp.expand(rhs - (s ** 16 + 4 * t * s ** 14 + 6 * t ** 2 * s ** 4 * (s - 1) * vs + 4 * t ** 3 * s ** 6 * (s ** 4 - 1))) == 0)
    # case 1
    chk('case 1: s^16 - s^13 - 3 s^14 (s-1) = s^13 (s-1)^3', sp.expand(s ** 16 - s ** 13 - 3 * s ** 14 * (s - 1) - s ** 13 * (s - 1) ** 3) == 0)
    # case 2: difference / (s^11 (s-1)) >= s^4 - 3 s^3 + s^2 + (27/8) vs / s^7 ; multiply by s^7
    chk('case 2: s^2 (s^2+s+1) - 4 s^3 = s^4 - 3 s^3 + s^2', sp.expand(s ** 2 * (s ** 2 + s + 1) - 4 * s ** 3 - (s ** 4 - 3 * s ** 3 + s ** 2)) == 0)
    f = x ** 7 * (x ** 4 - 3 * x ** 3 + x ** 2) + sp.Rational(27, 8) * sum(x ** k for k in range(8))
    chk('case 2: s^7 (s^4 - 3s^3 + s^2) + (27/8) vs > 0 for all s >= 1 (exact root count)', positive_on(f, 1))
    chk('case 2: s^4-3s^3+s^2 = (s-2)^2 (s^2+s+1) - 4', sp.expand((s - 2) ** 2 * (s ** 2 + s + 1) - 4 - (s ** 4 - 3 * s ** 3 + s ** 2)) == 0)
    # case 3: s <= 1.3, t >= 1
    chk('case 3: 3 vs > 2 s^10 on [1, 1.3]', positive_on(3 * sum(x ** k for k in range(8)) - 2 * x ** 10, 1, Fr(13, 10)))
    big = 3 * sum(x ** k for k in range(8)) - 2 * x ** 10
    print('        (the case 3 inequality holds up to s = %s)' % sp.nsimplify(max(r for r in sp.Poly(big, x).nroots() if abs(sp.im(r)) < 1e-12)).evalf(6))
    # case 4
    chk('case 4: 2 s^6 > 3 + 2 s^2 for s >= 1.3', positive_on(2 * x ** 6 - 3 - 2 * x ** 2, Fr(13, 10)))
    chk('case 4: 3 (s^3 - 1) > 2 s^2 for s >= 1.3', positive_on(3 * (x ** 3 - 1) - 2 * x ** 2, Fr(13, 10)))
    lam = 1 - s ** -3
    chk('case 4: (1-lam) s^16 = s^13 and 1/lam - 1 = 1/(s^3-1)', sp.simplify((1 - lam) * s ** 16 - s ** 13) == 0 and sp.simplify(1 / lam - 1 - 1 / (s ** 3 - 1)) == 0)
    return ok


def nu_up(n, digits=30):
    """rational upper bound of n^(1/4)"""
    T = 10 ** digits
    v = isqrt(isqrt(n * T ** 4))
    return Fr(v + 1, T)


def D_ok(r, nu):
    """exact: D(a, W) > 0 for all W >= 0 at a = r^2"""
    a = r * r
    p1 = R(a ** 8 - nu) + 4 * R(a ** 6 - nu) * x + 6 * R(a ** 4 - 1) * x ** 2 + 4 * R(a ** 2 - 1) * x ** 3
    if not positive_on(p1, 0, a):
        return False
    p2 = (R(a * a) + x ** 2) ** 4 - R(nu) * (1 + 4 * R(r) * x) - 6 * R(a) * x ** 2 - 4 * R(r ** 5) * x - R(a ** 4)
    return positive_on(p2, r)


def D_float(a, W, nu):
    d = min(a, W)
    return (a * a + W) ** 4 - (nu * (1 + 4 * mp.sqrt(d * W)) + 6 * d * W + 4 * d * d * mp.sqrt(d * W) + d ** 4)


def part2():
    listed = {4: 0.038, 8: 0.067, 12: 0.084, 22: 0.107, 52: 0.141, 102: 0.168, 1002: 0.265, 10 ** 4 + 2: 0.373,
              10 ** 5 + 2: 0.493, 10 ** 6 + 2: 0.626}
    ok = True
    for N, lst in listed.items():
        n = N - 1
        nu = nu_up(n)
        lo, hi = Fr(1), Fr(3, 2)
        assert D_ok(hi, nu)
        while hi - lo > Fr(1, 10 ** 7):
            mid = (lo + hi) / 2
            mid = Fr(int(mid * 10 ** 9), 10 ** 9)
            if D_ok(mid, nu):
                hi = mid
            else:
                lo = mid
        amin = hi * hi
        # certificate for the listed value: a rational r with r^2 <= 1 + listed and D_ok(r)
        target = 1 + Fr(str(lst))
        r = Fr(isqrt(target.numerator * 10 ** 24 // target.denominator), 10 ** 12)
        good = D_ok(r, nu)
        cond = nu ** 2 <= Fr(196, 100) * amin ** 13          # nu <= 1.4 a^(13/2)
        thm = mp.mpf(n) ** (mp.mpf(1) / 26)
        ok = ok and good and cond
        print('   %8d slots: smallest a with D > 0 for all W: %.6f   listed %.3f certified exactly: %s   nu <= 1.4 a^6.5: %s'
              '   n^(1/26) = %.4f' % (N, float(amin), 1 + lst, good, cond, float(thm)))
    return ok


def part3():
    # a = r^2, 1 <= r <= sqrt 8 < 2.8285:  24 r^10 + 24 r^8 > 2.8 r^11 + 6 + 10 r^2 + 4 r^4
    f = 24 * x ** 10 + 24 * x ** 8 - sp.Rational(28, 10) * x ** 11 - 6 - 10 * x ** 2 - 4 * x ** 4
    ok = positive_on(f, 1, Fr(28285, 10000))
    print('   [%s] 24a^5 + 24a^4 > 2.8 a^(11/2) + 6 + 10a + 4a^2 for 1 <= a <= 8 (exact root count)' % ('ok' if ok else 'NO'))
    # numeric check of the monotonicity itself, including the kink W = a
    mp.mp.dps = 30
    worst = mp.inf
    for i in range(0, 141):
        a = mp.mpf(1) + mp.mpf(7) * i / 140
        nu = mp.mpf('1.4') * a ** mp.mpf('6.5')
        for e in range(-60, 61):
            W = a * mp.mpf(10) ** (mp.mpf(e) / 12)
            h = mp.mpf(10) ** -9
            der = (D_float(a + h, W, nu) - D_float(a, W, nu)) / h
            worst = min(worst, der / (W + 1))
    print('   smallest difference quotient in a over the grid (scaled by 1+W), nu at its largest: %s' % mp.nstr(worst, 6))
    return ok and worst > 0


def part4():
    mp.mp.dps = 60
    worst = (mp.inf, None)
    cnt = 0

    def rel(a, W):
        d = min(a, W)
        L = a ** mp.mpf('6.5') * (1 + 4 * mp.sqrt(d * W))
        Rr = a ** 8 + 4 * a ** 6 * W + 6 * (a ** 4 - 1) * W ** 2 + 4 * (a ** 2 - 1) * W ** 3
        return Rr / L - 1
    # dense grid in log(a-1) and log(W/a)
    for i in range(-80, 81):
        am1 = mp.mpf(10) ** (mp.mpf(i) / 4)          # a - 1 from 1e-20 to 1e20
        a = 1 + am1
        for k in range(-120, 121):
            W = a * mp.mpf(10) ** (mp.mpf(k) / 6)    # W/a from 1e-20 to 1e20
            v = rel(a, W)
            cnt += 1
            q = v / min(am1, 1)
            if q < worst[0]:
                worst = (q, (a, W / a))
            if v <= 0:
                print('   VIOLATION at a - 1 = %s, W/a = %s: %s' % (mp.nstr(am1, 5), mp.nstr(W / a, 5), mp.nstr(v, 5)))
                return False
    # refine around the tight region: minimise (rhs/lhs - 1)/(a-1) for a -> 1 and rhs/lhs for large a
    print('   (8.3) at %d points: right/left - 1 > 0 everywhere; smallest (right/left - 1)/min(a-1, 1) = %s at a = %s, W/a = %s'
          % (cnt, mp.nstr(worst[0], 8), mp.nstr(worst[1][0], 8), mp.nstr(worst[1][1], 8)))
    # largest exponent constant: for large a the inequality needs nu <= C a^(13/2) with C = min (1+w)^4/(4 sqrt w)
    w = mp.mpf(1) / 7
    print('   large a: nu <= %s a^(13/2) is what (8.2) really needs (W = a^2/7), so a >= %s n^(1/26) suffices asymptotically'
          % (mp.nstr((1 + w) ** 4 / (4 * mp.sqrt(w)), 8), mp.nstr(((1 + w) ** 4 / (4 * mp.sqrt(w))) ** (-mp.mpf(2) / 13), 8)))
    return True


if __name__ == '__main__':
    print('part 1: the hand proof of (8.3)')
    r1 = part1()
    print('part 2: few slots')
    r2 = part2()
    print('part 3: monotonicity in a')
    r3 = part3()
    print('part 4: grid for (8.3)')
    r4 = part4()
    print('RESULT:', r1, r2, r3, r4)
