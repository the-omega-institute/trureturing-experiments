#!/usr/bin/env python3
"""thm8b_exact.py: Theorem 8 (b) in exact rational arithmetic, own reduction.

Family: slot 1, slot 2, cloud of m = 16/c^2 slots; p = 7/25, g = (24/25) sqrt(c), C_1k = q = c sqrt(Lam), inner c.
R = 1 (+) u u^T/ct^2, ct^2 = c^2 + (1-c^2)/m; rho_11 = Lam, v_2 = sqrt(Lam/2), v_cloud = sqrt(Lam/2) u/ct.
To stay rational: c = 1/j^2 (so sqrt(c) = 1/j), sqrt(Lam) rational, and the irrational factors are pulled out:
    v_2 = sqrt(Lam/2) V,   |v_cloud| = sqrt(Lam/2) O/ct,   y = Yt/ct        (V, O, Yt rational, V0 = O0 = 1, Yt0 = 0)
One unnormalised beat, derived from sigma^2 (h := Lam/2, k2 := ct^2, s = d + (m-1) c e the row sum of C o R_cloud):
    a'  = a^2 + h (p^2 V^2 + q^2 O^2/k2)
    al' = al^2 + h p^2 V^2 + g^2 Yt^2/k2
    V'  = p V (a + al) + q g Yt O/k2
    O'  = q O (a + s) + p g Yt V
    Yt' = g Yt (al + s) + h p q V O
    d'  = d^2 + (m-1) c^2 e^2 + (h q^2 O^2 + g^2 Yt^2)/(k2 m)
    e'  = 2 c d e + (m-2) c^2 e^2 + (h q^2 O^2 + g^2 Yt^2)/(k2 m)
Checked exactly, for many j and Lam up to the border Lam^13 <= 1.7e-5/c:
  C >= 0, rho >= 0, G(R) = 1; the table of upper bounds; the chain of lower bounds; the closing inequalities;
  the beat where slot 2 passes one half.
usage: thm8b_exact.py [number of random cases]
"""
import sys
import time
import random
from fractions import Fraction as Fr
from math import isqrt, gcd
import cloud_exact as ce

BND = Fr(17, 10 ** 6)          # 1.7e-5


def iroot(x, n):
    """floor of the n-th root of a nonnegative integer"""
    if x < 2:
        return x
    lo, hi = 0, 1 << (x.bit_length() // n + 1)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** n <= x:
            lo = mid
        else:
            hi = mid
    return lo


def sqrtLam_max(c, digits=9):
    """largest multiple of 10^-digits, r, with (r^2)^13 <= 1.7e-5/c"""
    T = 10 ** digits
    x = BND / c
    r = iroot(x.numerator * T ** 26 // x.denominator, 26)
    r = Fr(r, T)
    assert r ** 26 <= x < (r + Fr(1, T)) ** 26
    return r


class St:
    pass


def start(c, rc, rL, m):
    """c, rc = sqrt(c), rL = sqrt(Lam) rational"""
    S = St()
    S.c, S.rc, S.m = c, rc, m
    S.Lam = rL * rL
    S.p, S.g, S.q = Fr(7, 25), Fr(24, 25) * rc, c * rL
    S.h = S.Lam / 2
    S.k2 = c * c + (1 - c * c) / m
    b = 1 / (m * S.k2)
    S.a, S.al, S.V, S.O, S.Y, S.d, S.e = S.Lam, Fr(1), Fr(1), Fr(1), Fr(0), b, b
    return S


def beat(S):
    c, m, p, g, q, h, k2 = S.c, S.m, S.p, S.g, S.q, S.h, S.k2
    a, al, V, O, Y, d, e = S.a, S.al, S.V, S.O, S.Y, S.d, S.e
    s = d + (m - 1) * c * e
    f = (h * q * q * O * O + g * g * Y * Y) / (k2 * m)
    S.a = a * a + h * (p * p * V * V + q * q * O * O / k2)
    S.al = al * al + h * p * p * V * V + g * g * Y * Y / k2
    S.V = p * V * (a + al) + q * g * Y * O / k2
    S.O = q * O * (a + s) + p * g * Y * V
    S.Y = g * Y * (al + s) + h * p * q * V * O
    S.d = d * d + (m - 1) * c * c * e * e + f
    S.e = 2 * c * d * e + (m - 2) * c * c * e * e + f


def selftest():
    """the pulled-out model equals the seven-variable model of cloud_exact.py (which equals full matrices)"""
    # m = 10, c = 1/4: ct^2 m = 25/16 is a square; Lam = 2 t^2
    n = 0
    for t in (Fr(3, 2), Fr(5, 4), Fr(7, 3)):
        m, c = 10, Fr(1, 4)
        S = St()
        S.c, S.rc, S.m = c, Fr(1, 2), m
        S.Lam = 2 * t * t
        S.p, S.g, S.q = Fr(1, 5), Fr(2, 5), Fr(1, 7)
        S.h = t * t
        S.k2 = c * c + (1 - c * c) / m
        root = Fr(5, 4)                       # sqrt(ct^2 m)
        assert root ** 2 == S.k2 * m
        b = 1 / (m * S.k2)
        S.a, S.al, S.V, S.O, S.Y, S.d, S.e = S.Lam, Fr(1), Fr(1), Fr(1), Fr(0), b, b
        cc = ce.common(S.p, S.q, S.g, S.c)
        st = ce.common(S.a, S.al, t, t / root, Fr(0), b, b)
        for _ in range(4):
            beat(S)
            st = ce.beat(m, cc, st)
            got = [Fr(v, st[0]) for v in st[1:]]
            want = [S.a, S.al, t * S.V, t * S.O / root, S.Y / root, S.d, S.e]
            assert got == want
            n += 1
    return n


def check_case(j, rL, verbose=False, maxbeat=9):
    c = Fr(1, j * j)
    m = 16 * j ** 4
    rc = Fr(1, j)
    S = start(c, rc, rL, m)
    L = S.Lam
    assert c <= BND and L >= 1 and L ** 13 <= BND / c
    # C >= 0: exact minors of the 3x3 block (valid for every m), and the determinant formula of the note
    ok, _, det = ce.C_psd(m, S.p, S.q, S.g, c)
    assert ok and det == S.q * (Fr(336, 625) * rc - S.q) and det > 0
    assert all(0 < v < 1 for v in (S.p, S.q, S.g, c))
    # rho >= 0: v^T R^+ v = v_2^2 + ct^2 |v_cloud|^2 = Lam/2 + Lam/2 = a, so rho >= 0 (on the border)
    assert S.h + S.k2 * (S.h / S.k2) == S.a
    # G(R) = 1: N_0(cloud) = ct^2 Tr R_cloud = 1 and slot 2 has weight one
    assert (S.d * (1 + (m - 1) * c * c)) == 1
    assert c * c <= S.k2 <= Fr(17, 16) * c * c
    fail = []
    up_a = {1: Fr(154, 100), 2: Fr(301, 100), 3: Fr(987, 100), 4: Fr(100)}
    up_al = {1: Fr(104, 100), 2: Fr(121, 100), 3: Fr(177, 100)}
    up_w = {1: Fr(51, 100), 2: Fr(52, 100), 3: Fr(53, 100)}
    up_L = {1: Fr(10001, 10000), 2: Fr(10003, 10000), 3: Fr(10008, 10000), 4: Fr(101, 100)}
    up_y = {1: Fr(14, 100), 2: Fr(136, 1000), 3: Fr(132, 1000)}
    lo_y = {1: Fr(1358, 10000), 2: Fr(115, 1000), 3: Fr(869, 10000)}
    worst = {}

    def note(key, ratio):
        worst[key] = max(worst.get(key, Fr(0)), ratio)

    half = None
    ell0 = S.d + (m - 1) * S.e
    for k in range(1, maxbeat + 1):
        a0, al0, V0, O0, Y0, d0, e0 = S.a, S.al, S.V, S.O, S.Y, S.d, S.e
        T0 = m * d0
        s0 = d0 + (m - 1) * c * e0
        l0 = d0 + (m - 1) * e0
        # c l <= s <= 1.0001 LL/c, LL = ct^2 T
        assert c * l0 <= s0 and s0 <= Fr(10001, 10000) * S.k2 * T0 / c
        beat(S)
        LL0, LL = S.k2 * T0, S.k2 * m * S.d
        om2_0 = S.h * O0 * O0
        y2_0 = Y0 * Y0 / S.k2
        # the inequality for LL, and v_2^2 <= a al, |v_cloud|^2 <= a T
        assert LL <= LL0 ** 2 + S.k2 * S.g ** 2 * y2_0 + S.q ** 2 * om2_0
        assert S.h * S.V ** 2 <= S.a * S.al and S.h * S.O ** 2 / S.k2 <= S.a * m * S.d
        l1 = S.d + (m - 1) * S.e
        assert l1 >= s0 * s0
        assert c * c * l1 >= Fr(16, 17) ** (2 ** k)
        if k <= 4:
            note('a%d' % k, S.a / L ** (2 ** k) / up_a[k])
            note('L%d' % k, LL / up_L[k])
        if k <= 3:
            note('al%d' % k, S.al / L ** (2 ** k - 1) / up_al[k])
            note('om%d' % k, S.h * S.O ** 2 / L ** (k + 1) / up_w[k])
            # y^2 c^(k-1)/Lam^3
            y2 = S.Y ** 2 / S.k2
            note('y%d' % k, y2 * c ** (k - 1) / L ** 3 / up_y[k] ** 2)
            note('y%d-low' % k, lo_y[k] ** 2 / (y2 * c ** (k - 1) / L ** 3))
        if k == 4:
            note('al4-low', Fr(69, 10000) * L ** 3 / c / S.al)
            r, h = S.a / S.al, LL / S.al
            note('r4<=1/4', 4 * r)
            note('Lam h4<=1/4', 4 * L * h)
        if k >= 5:
            r, h = S.a / S.al, LL / S.al
            r0, h0 = a0 / al0, LL0 / al0
            assert r <= r0 * (r0 + S.p ** 2 + L * h0) and h <= h0 ** 2 + S.k2 + S.q ** 2 * r0 * h0
            assert r < Fr(3, 5) * r0 and L * h <= Fr(1, 4)
        T = S.a + S.al + m * S.d
        if verbose:
            print('      beat %d: slot 1 %s  slot 2 %s  cloud %s' %
                  (k, ce.dec(S.a / T), ce.dec(S.al / T), ce.dec(m * S.d / T)))
        if half is None and 2 * S.al > T:
            half = k
        if half is not None and k >= 5:
            break
        # drop common factors now and then: Fractions do it automatically
    return worst, half


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    print('pulled-out model = seven-variable model, exact, %d beats' % selftest())
    t0 = time.time()
    rnd = random.Random(212)
    worst = {}
    halves = {}
    for case in range(N):
        if case < 6:
            j = [243, 256, 1000, 2 ** 20, 10 ** 12, 2 ** 70][case]     # c = 1/j^2; 2^20 is c = 4^-20
            f = 1.0
        else:
            j = int(10 ** rnd.uniform(2.4, 42)) + 1
            j = max(j, 243)
            f = 1.0 if rnd.random() < 0.4 else rnd.random()
        c = Fr(1, j * j)
        rm = sqrtLam_max(c)
        if f == 1.0:
            rL = max(rm, Fr(1))
        else:
            rL = 1 + (rm - 1) * Fr(int(f * 10 ** 6), 10 ** 6)
        if rL ** 26 > BND / c:
            continue
        w, half = check_case(j, rL, verbose=(case in (3,)))
        for k, v in w.items():
            if v > worst.get(k, (Fr(0), None))[0]:
                worst[k] = (v, j)
        halves[half] = halves.get(half, 0) + 1
        if case < 6:
            n1 = 16 * j ** 4
            print('   j = %-24d c = %.3g  n-1 = %.3g  Lam = %.6f  Lam/(n-1)^(1/26) = %.5f  slot 2 above one half at beat %s'
                  % (j, float(c), float(n1), float(rL * rL), float(rL * rL) / float(n1) ** (1 / 26), half))
    print('%d cases, every claim is value/bound <= 1; the largest of each:' % N)
    bad = []
    for k in sorted(worst):
        v, j = worst[k]
        print('   %-12s %.6f %s' % (k, float(v), '' if v <= 1 else '  <-- exceeds the bound (j = %d)' % j))
        if v > 1:
            bad.append(k)
    print('beat at which slot 2 passes one half:', halves)
    # constants
    x = BND / 4
    lo = Fr(386, 1000) ** 13 <= x < Fr(387, 1000) ** 13
    print('0.386 <= (1.7e-5/4)^(1/13) < 0.387: %s' % lo)
    kap = Fr(78, 1000)
    print('0.353 <= (1.7e-5*0.078)^(1/13) < 0.354: %s' % (Fr(353, 1000) ** 13 <= BND * kap < Fr(354, 1000) ** 13))
    print('smallest n - 1 with c <= 1.7e-5: %d' % (-(-(16 * 10 ** 12) // 289)), float(Fr(4) / BND) ** 2)
    print('RESULT:', 'all bounds hold' if not bad else 'violated: %s' % bad, ' %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
