#!/usr/bin/env python3
"""losers_exact.py: certified losing orbits 'slot 1, slot 2, cloud of m slots' with integer enclosures.

All parameters are rational.  One beat (formulas of cloud_exact.py, own derivation) has nonnegative coefficients, so it is
monotone in every entry: a lower state is carried with floor, an upper state with ceiling, both divided by the same power
of two after each beat.  Everything printed as True is therefore a statement about the exact orbit.

  part 1  the table in section 8 of the note 'a/G(R) = 3/2, 2, 3, 10, 100, 1000' (c = 4^-j, m = 16/c^2)
  part 2  a >= u n^(1/26) G(R), n = m + 1: u = 0.55 for m = 23/c^2 (note), and larger u found by a floating-point search (not archived)
  part 3  first row of the table for few slots (4 .. 10^6 + 2 slots): a = 1 + lead, G(R) = 1
G(R) = 1 is exact in every case: slot 2 has R_22 = 1 and no coherence with the cloud, so G(R) = max(1, G(cloud)), and
G(cloud) <= 1 follows from N_0(cloud) <= 1 (part 1, first half of part 2) or from Tr Q^k(cloud) < 1 for some k (the rest).
"""
import sys
from fractions import Fraction as Fr
from math import isqrt
from cloud_exact import beat, common, sqrt_down, psd3, dec, root_enclosure

BITS = 900


def shrink(st, up, s):
    """divide the integer state (entries 1..7) by 2^s, rounding down or up; entry 0 (scale) is dropped"""
    if s <= 0:
        return tuple(st)
    if up:
        return (st[0],) + tuple(-((-v) >> s) for v in st[1:])
    return (st[0],) + tuple(v >> s for v in st[1:])


def orbit(m, C, st, maxbeats):
    """returns (beat, winner, lower/upper weight of slot 1) at the first beat where one slot certainly has more than half"""
    lo = hi = (1,) + tuple(st[1:])
    w1max = Fr(0)
    for k in range(maxbeats + 1):
        _, A0, L0, _, _, _, D0, _ = lo
        _, A1, L1, _, _, _, D1, _ = hi
        if L0 > A1 + m * D1:
            return k, 2, Fr(A0, A0 + L1 + m * D1), Fr(A1, A1 + L0 + m * D0), Fr(L0, A1 + L0 + m * D1)
        if A0 > L1 + m * D1:
            return k, 1, Fr(A0, A0 + L1 + m * D1), Fr(A1, A1 + L0 + m * D0), Fr(L0, A1 + L0 + m * D1)
        lo, hi = beat(m, C, lo), beat(m, C, hi)
        s = max(v.bit_length() for v in hi[1:]) - BITS
        lo, hi = shrink(lo, False, s), shrink(hi, True, s)
        lo, hi = (1,) + lo[1:], (1,) + hi[1:]
    return None


def rho_ok(m, a, alpha, v2, vk, b, e):
    """rho = (a; v2, vk; alpha + cloud(b, e)) >= 0 exactly"""
    ok, _ = psd3([[a, v2, vk], [v2, alpha, Fr(0)], [vk, Fr(0), (b + (m - 1) * e) / m]])
    return ok and b >= e >= 0


def C_ok(m, p, q, g, c):
    ok, _ = psd3([[1, p, q], [p, 1, g], [q, g, c + (1 - c) / m]])
    return ok and 0 < min(p, q, g, c) and max(p, q, g, c) < 1


def show(tag, ok, res):
    k, who, w0, w1, l0 = res
    print('%s; C >= 0, rho >= 0, 0 < C_jk < 1, G(R) = 1: %s; slot %d has more than half at beat %d; slot 1 weight in [%s, %s], slot 2 >= %s'
          % (tag, ok, who, k, dec(w0, 6), dec(w1, 6), dec(l0, 6)), flush=True)
    return ok and who == 2


def cloud_G_below_one(m, c, b, e, maxk=200):
    """True if Tr Q^k(cloud) < 1 for some k (upper enclosure), which gives G(cloud) < 1"""
    C = common(Fr(0), Fr(0), Fr(0), c)
    B, E = Fr(b), Fr(e)
    P = 700
    hi = [-(-B.numerator * 2 ** P // B.denominator), -(-E.numerator * 2 ** P // E.denominator)]   # over 2^P
    cn, cd = c.numerator, c.denominator
    for k in range(maxk):
        if m * hi[0] < 2 ** P:
            return k
        D, X = hi
        # D' = D^2 + (m-1) c^2 X^2, X' = 2 D c X + (m-2) c^2 X^2, everything over 2^(2P) cd^2, rounded up
        D1 = D * D * cd * cd + (m - 1) * cn * cn * X * X
        X1 = 2 * D * cn * cd * X + (m - 2) * cn * cn * X * X
        q = cd * cd * 2 ** P
        hi = [-(-D1 // q), -(-X1 // q)]
    return None


def cloud_G_upper(m, c, n=90):
    """rational upper bound of G for the cloud with all entries 1 (b = e = 1): upper enclosure of (Tr Q^n)^(1/2^n) with mpmath-free
    arithmetic: keep value = mantissa * 2^expo exactly in integers, take the 2^n-th root through repeated isqrt with rounding up"""
    P = 700
    D, X, ex = 2 ** P, 2 ** P, -P * 1                      # value = D * 2^ex
    cn, cd = c.numerator, c.denominator
    exps = []
    for k in range(n):
        D1 = -(-(D * D * cd * cd + (m - 1) * cn * cn * X * X) // (cd * cd))
        X1 = -(-(2 * D * cn * cd * X + (m - 2) * cn * cn * X * X) // (cd * cd))
        s = max(D1.bit_length() - P, 0)
        D, X = -(-D1 >> s), -(-X1 >> s)
        ex = 2 * ex + s
    # value of the trace: m * D * 2^ex ; the root: exponent handled exactly
    v = m * D
    # (v * 2^ex)^(1/2^n): log2 upper bound = (log2 v + ex)/2^n with a rational upper bound of log2 v
    import mpmath as mp
    mp.mp.prec = 400
    r = mp.mpf(2) ** ((mp.log(mp.mpf(v), 2) + ex) / mp.mpf(2) ** n)
    return Fr(int(mp.ceil(r * mp.mpf(2) ** 200)), 2 ** 200)   # proposal only: certified afterwards by cloud_G_below_one


def part1():
    print('part 1: a = Lambda G(R), c = 4^-j, m = 16/c^2, C_12 = 7/25, C_2k = (24/25) sqrt(c), v_2^2 = 3a/5')
    good = True
    for Lam, j, kap in ((Fr(3, 2), 8, Fr(3, 5)), (Fr(2), 11, Fr(3, 5)), (Fr(3), 15, Fr(3, 5)), (Fr(10), 27, Fr(1)),
                        (Fr(100), 50, Fr(6, 5)), (Fr(1000), 73, Fr(3, 2))):
        c, m = Fr(1, 4 ** j), 16 * 16 ** j
        p, g, q = Fr(7, 25), Fr(24, 25) / 2 ** j, kap * c
        b = 1 / (m * (c * c + (1 - c * c) / m))
        v2, vk = sqrt_down(Lam * Fr(3, 5), 40), sqrt_down(Lam * Fr(2, 5) * b, 140)
        ok = C_ok(m, p, q, g, c) and rho_ok(m, Lam, Fr(1), v2, vk, b, b) and b * (1 + (m - 1) * c * c) <= 1
        res = orbit(m, common(p, q, g, c), common(Lam, Fr(1), v2, vk, Fr(0), b, b), 40)
        good &= show('  a = %s G(R), %.3g slots (c = 4^-%d)' % (Lam, m + 2, j), ok, res)
    return good


def nroot_up(x, k, digits):
    """smallest multiple of 10^-digits whose k-th power is >= x (x a positive rational)"""
    T = 10 ** digits
    lo, hi = 0, 1
    while Fr(hi, T) ** k < x:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fr(mid, T) ** k < x:
            lo = mid
        else:
            hi = mid
    return Fr(hi, T)


def case2(u, m, c, theta, p, x, f, digits=60, full=False):
    """a >= u n^(1/26), n = m + 1; C_2k = theta sqrt(c + (1-c)/m) rounded down, C_1k = x c, cloud b J.
    full = False: N_0(cloud) = 1;  full = True: b is the largest multiple of 10^-40-ish with Tr Q^k(cloud) < 1 for some k."""
    n = m + 1
    a = nroot_up(u ** 26 * n, 26, 30)
    ce = c + (1 - c) / m
    g, q = sqrt_down(theta * theta * ce, digits + 40), x * c
    b = 1 / (m * (c * c + (1 - c * c) / m))
    okG = True
    if full:
        U = cloud_G_upper(m, c, 160)
        b = Fr(int(10 ** 40 / U), 10 ** 40)
        okG = cloud_G_below_one(m, c, b, b) is not None
    v2, vk = sqrt_down(a * f, digits), sqrt_down(a * (1 - f) * b, digits + len(str(m)))
    ok = okG and C_ok(m, p, q, g, c) and rho_ok(m, a, Fr(1), v2, vk, b, b) and a ** 26 >= u ** 26 * n
    res = orbit(m, common(p, q, g, c), common(a, Fr(1), v2, vk, Fr(0), b, b), 60)
    return a, ok, res


def part2():
    print('part 2: a >= u n^(1/26) G(R), n = m + 1 other slots')
    good = True
    F = Fr
    for j, th, p, x, f in ((10, 920, 370, F(7, 8), 890), (20, 870, 480, F(168, 100), 950), (40, 860, 490, F(41, 10), 991),
                           (60, 860, 500, F(99, 10), 998)):
        c, m = F(1, 10 ** j), 23 * 10 ** (2 * j)
        a0 = nroot_up(F(55, 100) ** 26 * (m + 1), 26, 30)
        a, ok, res = case2(F(55, 100), m, c, F(th, 1000), F(p, 1000), x * sqrt_down(a0, 30), F(f, 1000))
        good &= show('  u = 0.55, m = 23/c^2, c = 1e-%d, a = %s' % (j, dec(a, 6)), ok, res)
    # better members, parameters rounded from the output of a floating-point search (not archived)
    for u, lm, cs, th, p, x, f in ((F(65, 100), 15, '1.738', '0.9456', '0.3157', '1.012', '0.8489'),
                                   (F(63, 100), 20, '1.761', '0.9360', '0.3520', '1.518', '0.8763'),
                                   (F(59, 100), 30, '2.945', '0.9432', '0.3321', '3.346', '0.9174'),
                                   (F(58, 100), 40, '2.785', '0.9377', '0.3471', '3.308', '0.7574'),
                                   (F(59, 100), 60, '2.872', '0.9315', '0.3617', '13.46', '0.9062'),
                                   (F(60, 100), 100, '2.504', '0.9277', '0.3730', '69.36', '0.8799')):
        m = 10 ** lm
        c = F(cs) * (F(1, 10 ** (lm // 2)) if lm % 2 == 0 else sqrt_down(F(1, 10 ** lm), lm // 2 + 30))
        a, ok, res = case2(u, m, c, F(th), F(p), F(x), F(f), 60, True)
        good &= show('  u = %.3f, m = 1e%d, a = %s' % (float(u), lm, dec(a, 6)), ok, res)
    return good


TABLE = [   # m, c, C_2k, C_12, C_1k, cloud (b, e) or None for a rank-one cloud with G just below 1, v_2, v_k, lead
    (2, (41, 50), (9539, 10000), (1, 50), (9539, 500000), (Fr(25, 41), Fr(1000, 1681)), Fr(1, 2 ** 105), Fr(1, 2 ** 108), Fr(1, 2 ** 236)),
    (6, (14, 25), (3979, 5000), (1, 500), (1, 1000), None, Fr(9, 100), Fr(1, 50), Fr(5, 10 ** 11)),
    (10, (9, 20), (71, 100), (47, 5000), (9, 1250), None, Fr(163, 500), Fr(259, 5000), Fr(6, 10 ** 8)),
    (20, (1, 3), (121, 200), (187, 10000), (133, 10000), None, Fr(37, 40), Fr(15071, 100000), Fr(7, 10 ** 6)),
    (50, (2, 9), (487, 1000), (507, 10000), (229, 10000), None, Fr(118, 125), Fr(9721, 50000), Fr(26, 10 ** 5)),
    (100, (3, 20), (199, 500), (39, 500), (261, 10000), None, Fr(949, 1000), Fr(616, 3125), Fr(87, 10 ** 5)),
    (1000, (1, 20), (9, 40), (73, 500), (179, 10000), None, Fr(941, 1000), Fr(21869, 100000), Fr(13, 1000)),
    (10 ** 4, (1, 50), (1407, 10000), (179, 1000), (43, 5000), None, Fr(118, 125), Fr(49827, 250000), Fr(53, 1000)),
    (10 ** 5, (1, 200), (697, 10000), (207, 1000), (123, 50000), None, Fr(477, 500), Fr(136967, 500000), Fr(103, 1000)),
    (10 ** 6, (1, 500), (437, 10000), (117, 500), (111, 100000), None, Fr(983, 1000), Fr(9343, 40000), Fr(185, 1000))]


def part3():
    global BITS
    print('part 3: few slots, a = 1 + lead (parameters of the states: recheck.py phase D; everything recomputed here)')
    good = True
    for m, c, g, p, q, blk, v2, vk, lead in TABLE:
        c, g, p, q = Fr(*c), Fr(*g), Fr(*p), Fr(*q)
        if blk is None:
            U = cloud_G_upper(m, c)
            T = 10 ** 13 if m < 1000 else 10 ** 9
            b = e = Fr(int(T / U), T)
            kk = cloud_G_below_one(m, c, b, e)
            gtxt = 'Tr Q^%s(cloud) < 1' % kk
            okG = kk is not None
        else:
            b, e = blk                                       # closed frame: Q = identity on it, so G(cloud) = 1
            D1 = b * b + (m - 1) * (c * e) ** 2
            E1 = 2 * b * c * e + (m - 2) * (c * e) ** 2
            okG = (D1, E1) == (b, e)
            gtxt = 'the cloud block is a closed frame, G = 1'
        a = 1 + lead
        ok = okG and C_ok(m, p, q, g, c) and rho_ok(m, a, Fr(1), v2, vk, b, e)
        BITS = 1800 if m == 2 else 900
        res = orbit(m, common(p, q, g, c), common(a, Fr(1), v2, vk, Fr(0), b, e), 400)
        good &= show('  %d slots, lead %.3g (%s)' % (m + 2, float(lead), gtxt), ok, res)
    BITS = 900
    return good


def main():
    parts = sys.argv[1:] or ['1', '2', '3']
    ok = True
    for x in parts:
        ok &= {'1': part1, '2': part2, '3': part3}[x]()
    print('all cases certified as losing:', ok)


if __name__ == '__main__':
    main()
