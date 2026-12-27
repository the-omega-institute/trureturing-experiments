#!/usr/bin/env python3
"""revision_checks.py -- the sentences that were added or changed in klein64-general-dephasing-criterion.md when the two
reviews were worked in.  Python standard library only; no code is shared with recheck.py or with the readers' programs.

usage: python3 revision_checks.py          all parts, one after the other
       python3 revision_checks.py 1 4      only the named parts

Arithmetic.  "exact" = integers or fractions, nothing is rounded.  "bounds" = integers rounded down and up: all numbers
are non-negative and one beat has non-negative coefficients, so a lower state stays below and an upper state stays above
the exact orbit; a comparison is printed as true only if it holds between the outer bounds.

Slots: 1, 2 and a group B of m equivalent slots.  C_12 = p, C_1k = q, C_2k = g, C_kl = c (k, l in B, k != l).
A state that is invariant under permutations of B is a tuple
    (rho_11, rho_22, rho_12, rho_1k, rho_2k, rho_kk, rho_kl).

Parts
  1  one beat in these seven numbers against the full matrix, exact
  2  section 7: the 52-slot example that can be checked by hand, and the 28- and 103-slot examples, exact
  3  section 7: eight slots with three retention factors; four, five and six slots with leads 2^-200, 2^-80, 2^-53, bounds
  4  section 8: the constants in the lower bounds of Theorem 8(b), and the range of the smallest sufficient multiple, exact
  5  section 8: the family of Theorem 8(b) refutes N_4 and S_5 by itself (exact rungs, bounds for the orbit)
  6  section 8: N_4 and S_5 fail for smaller groups, and one example refutes both, exact
  7  section 11: inequality (*) fails for three bits in the middle range, exact
  8  sections 6 and 8 for complex Hermitian matrices: the identities and inequalities that change, exact (Gaussian rationals)
"""
import sys
import time
import random
from fractions import Fraction as F
from math import gcd, isqrt, lcm

OK = []


def say(cond, text):
    cond = bool(cond)
    OK.append(cond)
    print('  [%s] %s' % ('ok' if cond else 'FAILED', text), flush=True)
    return cond


def dec(x, k=9):
    """truncated decimal string of a non-negative rational"""
    x = F(x)
    t = x.numerator * 10 ** k // x.denominator
    return '%d.%0*d' % (t // 10 ** k, k, t % 10 ** k)


# ------------------------------------------------------------------------------------------------ the seven numbers
def sigma_beat(m, s):
    """square of the matrix whose seven numbers are s = (A, L, X, Z, Y, D, E): slot 1, slot 2, 1-2, 1-B, 2-B, B diagonal, B off"""
    A, L, X, Z, Y, D, E = s
    return (A * A + X * X + m * Z * Z,
            L * L + X * X + m * Y * Y,
            X * (A + L) + m * Z * Y,
            Z * (A + D + (m - 1) * E) + X * Y,
            Y * (L + D + (m - 1) * E) + X * Z,
            Z * Z + Y * Y + D * D + (m - 1) * E * E,
            Z * Z + Y * Y + 2 * D * E + (m - 2) * E * E)


class Family:
    """retention factors p, q, g, c as integers over a common denominator K"""

    def __init__(self, m, p, q, g, c):
        self.m = m
        self.p, self.q, self.g, self.c = [F(x) for x in (p, q, g, c)]
        self.K = lcm(*[x.denominator for x in (self.p, self.q, self.g, self.c)])
        self.w = (self.K, self.K) + tuple(int(x * self.K) for x in (self.p, self.q, self.g)) + (self.K, int(self.c * self.K))

    def beat(self, s):
        """one beat, unnormalised, multiplied by K^2"""
        return sigma_beat(self.m, [a * b for a, b in zip(self.w, s)])

    def c_ok(self):
        """C positive semidefinite (compression to e_1, e_2 and the uniform vector of B; complement: 1 - c), entries in (0, 1)"""
        ok = psd3(1, 1, (1 + (self.m - 1) * self.c) / self.m, self.p, self.q, self.g)
        return ok and all(0 < x < 1 for x in (self.p, self.q, self.g, self.c))


def psd3(a, b, c, x, y, z):
    """[[a, x, y], [x, b, z], [y, z, c]] is positive semidefinite: all principal minors >= 0"""
    return min(a, b, c, a * b - x * x, a * c - y * y, b * c - z * z,
               a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x) >= 0


def rho_ok(m, s):
    A, L, X, Z, Y, D, E = [F(v) for v in s]
    return psd3(A, L, (D + (m - 1) * E) / m, X, Z, Y) and D >= E and min(A, L, X, Z, Y, D, E) >= 0


def integral(s):
    d = lcm(*[F(v).denominator for v in s])
    return tuple(int(F(v) * d) for v in s)


def exact_orbit(f, s, beats):
    """exact integers; (beat, winner, weight of slot 1, weight of slot 2) at the first beat where a slot has more than half"""
    s = integral(s)
    for k in range(beats + 1):
        t = s[0] + s[1] + f.m * s[5]
        if 2 * s[0] > t or 2 * s[1] > t:
            return k, 1 if 2 * s[0] > t else 2, F(s[0], t), F(s[1], t)
        s = f.beat(s)
    return None


def bound_orbit(f, s, bits, beats):
    """the same with lower and upper integers of about the given number of bits; weights are (lower, upper) pairs"""
    d = lcm(*[F(v).denominator for v in s])
    s = [int(F(v) * d) for v in s]
    e = bits - max(v.bit_length() for v in s)
    lo = [v << e if e >= 0 else v >> -e for v in s]
    hi = [v << e if e >= 0 else -((-v) >> -e) for v in s]
    m = f.m
    for k in range(beats + 1):
        for j, o in ((0, 1), (1, 0)):
            if lo[j] > hi[o] + m * hi[5]:
                w = [(F(lo[i], lo[i] + hi[1 - i] + m * hi[5]), F(hi[i], hi[i] + lo[1 - i] + m * lo[5])) for i in (0, 1)]
                return k, j + 1, w[0], w[1]
        lo, hi = f.beat(lo), f.beat(hi)
        e = max(v.bit_length() for v in hi) - bits
        if e > 0:
            lo, hi = [v >> e for v in lo], [-((-v) >> e) for v in hi]
    return None


def closed(f, D, E):
    """1 (+) (D, E) is a normalised closed frame: Q(R) = R exactly"""
    r = (F(0), F(1), F(0), F(0), F(0), F(D), F(E))
    return tuple(F(v, f.K ** 2) for v in f.beat(r)) == r


def rungs(f, D, E, top):
    """R = 1 (+) (D, E) alone: exact values of N_0(Q^k(R)) and S_0(Q^k(R)) = lambda_max, k = 0..top, with G(R) = 1 the reference"""
    d = lcm(F(D).denominator, F(E).denominator)
    s, scale = (0, d, 0, 0, 0, int(F(D) * d), int(F(E) * d)), d
    out = []
    g2, c2 = f.g * f.g, f.c * f.c
    for k in range(top + 1):
        assert s[4] == 0 and s[0] == 0 and s[1] == scale             # slot 2 stays 1 and never meets B
        d_, e_ = F(s[5], scale), F(s[6], scale)
        n0 = max(1 + f.m * g2 * d_, g2 + d_ * (1 + (f.m - 1) * c2))
        out.append((n0, max(F(1), d_ + (f.m - 1) * e_)))
        s, scale = f.beat(s), (f.K * scale) ** 2
        h = gcd(scale, *s)                                            # keep the integers short, without rounding
        s, scale = tuple(v // h for v in s), scale // h
    return out


def root_down(x, n, digits):
    """largest multiple of 10^-digits whose n-th power is <= x"""
    T = 10 ** digits
    x = F(x)
    lo, hi = 0, 1
    N = x.numerator * T ** n // x.denominator
    while hi ** n <= N:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if mid ** n <= N else (lo, mid)
    return F(lo, T)


def sqrt_down(x, digits):
    x = F(x)
    T = 10 ** digits
    return F(isqrt(x.numerator * T * T // x.denominator), T)


# ------------------------------------------------------------------------------------------------------------ parts
def part1():
    print('part 1: seven numbers against the full matrix (exact)')
    rnd = random.Random(11)
    same = 0
    for _ in range(50):
        m = rnd.randint(2, 5)
        r = lambda: F(rnd.randint(1, 30), rnd.randint(1, 30))
        f = Family(m, r(), r(), r(), r())
        s = [r() for _ in range(7)]
        n = m + 2
        pos = lambda i, j: (0 if i == 0 else 1 if i == 1 else 5) if i == j else (
            2 if {i, j} == {0, 1} else 3 if 0 in (i, j) else 4 if 1 in (i, j) else 6)
        S = [[F(f.w[pos(i, j)], f.K) * s[pos(i, j)] for j in range(n)] for i in range(n)]
        full = [[sum(S[i][k] * S[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        red = [F(v, f.K ** 2) for v in f.beat(s)]
        same += all(full[i][j] == red[pos(i, j)] for i in range(n) for j in range(n))
    say(same == 50, 'one beat in the seven numbers = the full matrix beat on %d of 50 random rational states, m = 2..5' % same)


def show_half(res):
    k, who, w1, w2 = res
    return 'slot %d passes one half at beat %d; weights slot 1 %s, slot 2 %s' % (who, k, dec(w1), dec(w2))


HALF = {   # m, p, q, g, c, (D, E), rho_12, rho_1k, lead that loses, lead that wins, beat
    '28 slots': (26, F(1, 40), F(1, 80), F(9, 16), F(5, 17), (F(1, 2), F(17, 50)), F(4, 5), F(4, 25), F(1, 60000), F(1, 50000), 16),
    '52 slots': (50, F(1, 20), F(1, 40), F(49, 100), F(7, 31), (F(1, 2), F(31, 98)), F(4, 5), F(4, 25), F(1, 5000), F(1, 4000), 13),
    '103 slots': (101, F(1, 12), F(5, 144), F(5, 12), F(20, 119), (F(1, 2), F(119, 400)), F(4, 5), F(2, 15), F(1, 1000), F(1, 900), 12)}


def part2():
    print('part 2: examples whose whole orbit is computed with integers (exact)')
    # the arithmetic printed in the note for 52 slots
    c, e = F(7, 31), F(31, 98)
    say(c * e == F(1, 14) and F(1, 4) + 49 * F(1, 14) ** 2 == F(1, 2) and 2 * F(1, 2) * F(1, 14) + 48 * F(1, 14) ** 2 == e,
        '52 slots: c rho_kl = 1/14, 1/4 + 49/196 = 1/2, 1/14 + 48/196 = 31/98, so Q(R) = R; Tr R = %s' % (1 + 50 * F(1, 2)))
    say(1 + 49 * c == F(374, 31) and F(1, 2) + 49 * e == 16 and F(1, 2) + 49 * F(1, 14) == 4,
        '52 slots: B has eigenvalues 374/31 (C), 16 (R), 4 (C o R) on the uniform vector')
    a = 1 + F(1, 5000)
    say(a - F(4, 5) ** 2 - 50 * F(4, 25) ** 2 / 16 == F(2802, 10000), '52 slots: Schur complement of R in rho = 1.0002 - 0.64 - 0.08 = 0.2802 > 0')
    f = Family(*HALF['52 slots'][:5])
    s_ = 1 + 49 * f.c                                                      # unit uniform vector of B: entry s_, entries sqrt(50) q and sqrt(50) g
    two = s_ - 50 * f.g ** 2
    det = two - f.p ** 2 * s_ + 50 * (2 * f.p * f.g * f.q - f.q ** 2)
    say(two > 0 and det == F(46, 775) and c < 1, '52 slots: C is positive definite; on slot 2 and the unit uniform vector of B the determinant is %s, on slot 1, slot 2 and that vector %s = %s'
        % (dec(two, 6), det, dec(det, 6)))
    say(f.g * (1 + 4) == F(245, 100), '52 slots: the coherence between slot 2 and B is multiplied by 0.49 (1 + 4) = 2.45 per beat to first order')
    for name, (m, p, q, g, c, (D, E), v2, vk, lead, big, beat) in HALF.items():
        f = Family(m, p, q, g, c)
        s = (1 + lead, F(1), v2, vk, F(0), D, E)
        t = (1 + big,) + s[1:]
        ok = f.c_ok() and rho_ok(m, s) and rho_ok(m, t) and closed(f, D, E)
        r = exact_orbit(f, s, 40)
        say(ok and r[:2] == (beat, 2), '%s, lead %s: C >= 0, rho >= 0, Q(R) = R, G(R) = 1; %s' % (name, lead, show_half(r)))
        r = exact_orbit(f, t, 40)
        say(r[1] == 1, '%s, lead %s: %s' % (name, big, show_half(r)))
    # R is a closed frame, so N_k(R) = N_0(R)^(1/2^k) and S_k(R) = lambda_max(R)^(1/2^k)
    N0, S0 = 1 + 50 * F(49, 100) ** 2 / 2, F(16)
    f = Family(*HALF['52 slots'][:5])
    assert rungs(f, F(1, 2), F(31, 98), 1)[0] == (N0, S0)
    lev = [next(k for k in range(40) if z < a ** (2 ** k)) for z in (N0, S0)]
    say(lev == [14, 14], '52 slots: N_0(R) = %s, S_0(R) = %s; N_k(R) < rho_11 from k = %d on, S_k(R) < rho_11 from k = %d on' % (float(N0), S0, *lev))


def part3():
    print('part 3: few slots (static facts exact, orbits with lower and upper bounds)')
    f = Family(6, F(1, 64), F(1, 64), F(51, 64), F(9, 16))
    D, E = F(4, 9), F(32, 81)
    for lead, who, beat in ((F(1, 10 ** 11), 2, 31), (F(4, 10 ** 11), 1, None)):
        s = (1 + lead, F(1), F(1, 81), F(1, 729), F(0), D, E)
        r = bound_orbit(f, s, 256, 80)
        say(f.c_ok() and rho_ok(6, s) and closed(f, D, E) and r[1] == who and beat in (None, r[0]),
            '8 slots, retention factors 1/64, 51/64, 9/16, lead %s: slot %d passes one half at beat %d, weights slot 1 %s, slot 2 %s'
            % (lead, r[1], r[0], dec(r[2][0]), dec(r[3][0])))
    rows = ((2, F(61, 72), (F(36, 61), F(2160, 3721)), F(961046, 10 ** 6), F(1, 2000), F(1, 2 ** 80), F(1, 2 ** 84), 200, 194),
            (3, F(11, 15), (F(50, 99), F(175, 363)), F(90676, 10 ** 5), F(1, 1000), F(12, 10 ** 8), F(11, 10 ** 9), 80, 75),
            (4, F(13, 20), (F(25, 52), F(75, 169)), F(85877, 10 ** 5), F(1, 1000), F(7, 10 ** 4), F(7, 10 ** 5), 53, 48))
    for m, c, (D, E), g, p, v2, vk, lb, beat in rows:
        f = Family(m, p, p * g, g, c)
        s = (1 + F(1, 2 ** lb), F(1), v2, vk, F(0), D, E)
        r = bound_orbit(f, s, 600, 300)
        mu = g * (1 + D + (m - 1) * c * E)
        say(f.c_ok() and rho_ok(m, s) and closed(f, D, E) and r[:2] == (beat, 2) and mu > 2,
            '%d slots, C_1k = C_12 C_2k, multiplier %s, lead 2^-%d: slot 2 passes one half at beat %d with weight %s'
            % (m + 2, dec(mu, 6), lb, r[0], dec(r[3][0])))


BND = F(17, 10 ** 6)


def part4():
    print('part 4: Theorem 8(b), constants (exact)')
    x = F(16, 17)
    say(F(96, 100) * F(1358, 10000) * x ** 2 >= F(1154, 10000), '0.96 * 0.1358 * (16/17)^2 = %s >= 0.1154' % dec(F(96, 100) * F(1358, 10000) * x ** 2, 6))
    say(F(96, 100) * F(1154, 10000) * x ** 4 >= F(869, 10000), '0.96 * 0.1154 * (16/17)^4 = %s >= 0.0869' % dec(F(96, 100) * F(1154, 10000) * x ** 4, 6))
    say(F(96, 100) * F(115, 1000) * x ** 4 < F(869, 10000), 'with 0.115 in place of 0.1154 one gets only %s < 0.0869' % dec(F(96, 100) * F(115, 1000) * x ** 4, 6))
    say(F(24, 25) ** 2 * F(869, 10000) ** 2 >= F(69, 10000), '(24/25)^2 * 0.0869^2 = %s >= 0.0069' % dec(F(24, 25) ** 2 * F(869, 10000) ** 2, 6))
    k = BND / 4
    say(F(386, 1000) ** 13 < k < F(3862, 10000) ** 13, '(1.7e-5/4)^(1/13) = %s' % dec(root_down(k, 13, 8), 8))
    n1 = -(-16 * BND.denominator ** 2 // BND.numerator ** 2)         # smallest n - 1 with 4/sqrt(n-1) <= 1.7e-5
    say(16 <= BND ** 2 * n1 and 16 > BND ** 2 * (n1 - 1), '4/sqrt(n-1) <= 1.7e-5 exactly from n - 1 = %d on' % n1)
    say(F(386, 1000) ** 26 * (n1 - 1) < 1, '0.386 (n-1)^(1/26) < 1 for every smaller n')


def part5():
    print('part 5: the family of Theorem 8(b) refutes N_4 and S_5 (exact rungs; orbits with lower and upper bounds)')
    say(F(576, 625) + F(784, 10000) == 1, '1 + (576/625)/c < 1/c exactly for c < 1 - 576/625 = 49/625 = 0.0784')
    # (1.7e-5/c)^(1/13) > (1/c)^(1/16)  <=>  c^3 < (1.7e-5)^16
    say(F(36, 10 ** 27) ** 3 < BND ** 16 < F(37, 10 ** 27) ** 3, '(1.7e-5/c)^(1/13) > (1/c)^(1/16) for c <= 3.6e-26 (and no longer for 3.7e-26)')
    n1 = 124 * 10 ** 50
    say(F(16, n1) <= F(36, 10 ** 27) ** 2, 'c = 4/sqrt(n-1) <= 3.6e-26 for n - 1 >= 1.24e52')
    for j in (43, 44, 50, 70):
        c, m = F(1, 4 ** j), 16 * 16 ** j
        lam = root_down(BND / c, 13, 30)
        r = sqrt_down(lam, 25)
        lam = r * r                                                   # rational square just below the value of the theorem
        f = Family(m, F(7, 25), c * r, F(24, 25) / 2 ** j, c)
        ct2 = c * c + (1 - c * c) / m
        b = 1 / (m * ct2)
        v2, vk = sqrt_down(lam / 2, 40), sqrt_down(lam / 2 * b, 2 * j + 60)
        s = (lam, F(1), v2, vk, F(0), b, b)
        val = rungs(f, b, b, 5)
        N4, S5 = val[4][0], val[5][1]                                 # N_4(R)^16 and S_5(R)^32
        ok = f.c_ok() and rho_ok(m, s) and b * (1 + (m - 1) * c * c) == 1
        ok = ok and N4 <= 1 + F(576, 625) / c < 1 / c and S5 <= (1 / c) ** 2 and N4 < lam ** 16 and S5 < lam ** 32
        # one rung earlier both are at least of the order c^(-1/8), above the lead: N_3(R)^8 and S_4(R)^16
        x = F(16, 17) ** 8 / c
        ok = ok and val[3][0] >= F(576, 625) * x and val[4][1] >= x ** 2 and val[3][0] > lam ** 8 and val[4][1] > lam ** 16
        z = bound_orbit(f, s, 1200, 40)
        say(ok and z[1] == 2, 'c = 4^-%d, n - 1 = %.3g: rho_11 = %s > N_4(R) = %s and > S_5(R) = %s, yet slot 2 passes one half at beat %d'
            % (j, float(m), dec(lam, 6), dec(root_down(N4, 16, 9), 6), dec(root_down(S5, 32, 9), 6), z[0]))


def part6():
    print('part 6: smaller groups for which N_4 and S_5 fail (exact)')
    rows = (('S_5', 36 * 10 ** 19, F(3075315, 10 ** 17), F(9527, 10000), F(2812, 10000), F(4922, 10000), F(860147, 10 ** 6), F(9342, 10000), F(10001, 10000), 8),
            ('N_4', 57 * 10 ** 22, F(4092805, 10 ** 18), F(944, 1000), F(3297, 10000), F(2118, 1000), F(258949, 10 ** 6), F(8598, 10000), F(12115, 10000), 6),
            ('both', 10 ** 25, F(1, 10 ** 12), F(94, 100), F(34, 100), F(25, 10), F(25, 100), F(85, 100), F(13, 10), 5))
    for which, m, c, th, p, x, t, fr, a, beat in rows:
        g = sqrt_down(th * th * c, 25)
        f = Family(m, p, x * c, g, c)
        b = t / (1 + (m - 1) * c * c)
        v2, vk = sqrt_down(fr * a, 25), sqrt_down((1 - fr) * a * b, 40)
        s = (a, F(1), v2, vk, F(0), b, b)
        val = rungs(f, b, b, 5)
        N4, S5 = val[4][0], val[5][1]
        bad = {'S_5': S5 < a ** 32, 'N_4': N4 < a ** 16, 'both': S5 < a ** 32 and N4 < a ** 16}[which]
        r = exact_orbit(f, s, 12)
        say(f.c_ok() and rho_ok(m, s) and t < 1 and bad and r[:2] == (beat, 2),
            'm = %.3g, a = %s, G(R) = 1: N_4(R) = %s, S_5(R) = %s; fails: %s; slot 2 passes one half at beat %d (weights %s, %s)'
            % (float(m), dec(a, 4), dec(root_down(N4, 16, 9), 8), dec(root_down(S5, 32, 9), 8), which, r[0], dec(r[2], 6), dec(r[3], 6)))


STAR = (   # c_1, c_2, c_3, A, Omega: integer symmetric 8 x 8 matrices found by a floating search of the second reader
    ((F(3, 10), F(3, 10), F(9, 10)),
     [[0, 0, -1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0, 0, 0], [-1, 1, 2, 1, -1, -1, 1, 1], [0, 0, 1, 0, 0, 0, 0, 0],
      [0, 0, -1, 0, 0, 0, 0, 0], [0, 0, -1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0, 1, 0], [0, 0, 1, 0, 0, 0, 0, 0]],
     [[0, 0, 1, 0, 0, 0, -1, 0], [0, 0, -1, 0, 0, 0, 1, 0], [1, -1, -1, -1, 1, 1, 0, -1], [0, 0, -1, 0, 0, 0, 1, 0],
      [0, 0, 1, 0, 0, 0, -1, 0], [0, 0, 1, 0, 0, 0, -1, 0], [-1, 1, 0, 1, -1, -1, 2, 1], [0, 0, -1, 0, 0, 0, 1, 0]]),
    ((F(1, 10), F(3, 10), F(6, 10)),
     [[0, 0, 0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 4, 0, 0, 0], [0, 0, 0, 0, -4, 0, 0, 0], [0, 0, 0, 0, -4, 0, 0, 0],
      [1, 4, -4, -4, 15, 4, -4, 4], [0, 0, 0, 0, 4, 0, 0, 0], [0, 0, 0, 0, -4, 0, 0, 0], [0, 0, 0, 0, 4, 0, 0, 0]],
     [[-15, -4, 4, 4, -1, -4, 4, -4], [-4, 0, 0, 0, 0, 0, 0, 0], [4, 0, 0, 0, 0, 0, 0, 0], [4, 0, 0, 0, 0, 0, 0, 0],
      [-1, 0, 0, 0, -1, 0, 0, 0], [-4, 0, 0, 0, 0, 0, 0, 0], [4, 0, 0, 0, 0, 0, 0, 0], [-4, 0, 0, 0, 0, 0, 0, 0]]),
    ((F(1), F(3, 10), F(3, 10)),
     [[0, 0, 0, 0, 0, 0, 1, 3], [0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, -1], [0, 0, 0, 0, 0, 0, -1, -3],
      [0, 0, 0, 0, 0, 0, -1, -3], [0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, -1, -1, 0, 1, 2], [3, 0, -1, -3, -3, 0, 2, -2]],
     [[0, 0, 0, 0, 0, 0, -2, 0], [0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 0, 1, 0],
      [0, 0, 0, 0, 0, 0, 2, 0], [0, 0, 0, 0, 0, 0, 0, 0], [-2, 0, 1, 1, 2, 0, -3, 1], [0, 0, 0, 0, 0, 0, 1, -1]]))


def part7():
    print('part 7: sum_jk C_jk M_jk^2 <= Tr(A^2 (C o Omega^2)), M = (A Omega + Omega A)/2, fails for three bits (exact)')
    n = 8
    for bits, A, W in STAR:
        assert all(A[i][j] == A[j][i] and W[i][j] == W[j][i] for i in range(n) for j in range(n))
        C = [[F(1)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                for b in range(3):
                    if (i ^ j) >> b & 1:
                        C[i][j] *= bits[b]
        mul = lambda U, V: [[sum(U[i][k] * V[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        AW, A2, W2 = mul(A, W), mul(A, A), mul(W, W)
        left = sum(C[i][j] * F(AW[i][j] + AW[j][i], 2) ** 2 for i in range(n) for j in range(n))
        right = sum(A2[i][j] * C[i][j] * W2[i][j] for i in range(n) for j in range(n))
        cond = (1 + bits[0]) * (1 + bits[1]) * (1 + bits[2]) + 4 * (1 - bits[0]) * (1 - bits[1]) * (1 - bits[2])
        say(left > right and cond < 4, 'retention factors %s (condition of Theorem 3: %s < 4): %s > %s'
            % (', '.join(str(b) for b in bits), dec(cond, 3), left, right))


# ------------------------------------------------------------------------------------------------ Gaussian rationals
class G:
    __slots__ = ('r', 'i')

    def __init__(self, r, i=0):
        self.r, self.i = F(r), F(i)

    def __add__(self, o):
        return G(self.r + o.r, self.i + o.i)

    def __sub__(self, o):
        return G(self.r - o.r, self.i - o.i)

    def __mul__(self, o):
        if isinstance(o, G):
            return G(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
        return G(self.r * o, self.i * o)

    def bar(self):
        return G(self.r, -self.i)

    def sq(self):
        return self.r * self.r + self.i * self.i

    def __eq__(self, o):
        return self.r == o.r and self.i == o.i


ZERO = G(0)


def gmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), ZERO) for j in range(len(B[0]))] for i in range(len(A))]


def adj(A):
    return [[A[i][j].bar() for i in range(len(A))] for j in range(len(A[0]))]


def gsub(A, B):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(A, B)]


def norm2(A):
    return sum(z.sq() for r in A for z in r)


def tr(A):
    return sum((A[i][i] for i in range(len(A))), ZERO)


def herm(rnd, n, k=4):
    A = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = G(rnd.randint(-k, k))
        for j in range(i):
            A[i][j] = G(rnd.randint(-k, k), rnd.randint(-k, k))
            A[j][i] = A[i][j].bar()
    return A


def part8():
    print('part 8: complex Hermitian matrices, C real (exact, Gaussian rationals)')
    rnd = random.Random(8)
    ident = diag = bound = star = 0
    tight = F(0)
    N = 300
    for _ in range(N):
        n = rnd.randint(2, 5)
        A, W = herm(rnd, n), herm(rnd, n)
        AW, WA, A2, W2 = gmul(A, W), gmul(W, A), gmul(A, A), gmul(W, W)
        Xi = gsub(WA, AW)
        M = [[(AW[i][j] + WA[i][j]) * F(1, 2) for j in range(n)] for i in range(n)]

        def defect(lab):
            """Tr(A^2 (P o Omega^2)) - |P o M|^2 for the partition lab"""
            return sum((A2[i][j] * W2[j][i]).r - M[i][j].sq() for i in range(n) for j in range(n) if lab[i] == lab[j])
        labs = [[rnd.randrange(n) for _ in range(n)] for _ in range(3)] + [list(range(n)), [0] * n]
        good = True
        for lab in labs:
            s = F(0)
            for u in set(lab):
                P = [[G(int(i == j and lab[i] == u)) for j in range(n)] for i in range(n)]
                Z = gmul(gmul(W, P), A)
                s += norm2(gsub(Z, adj(Z)))
            good &= defect(lab) == s / 2 - sum(Xi[i][j].sq() for i in range(n) for j in range(n) if lab[i] == lab[j]) / 4
            r = len(set(lab))
            good &= defect(lab) >= -(1 - F(2, r)) * norm2(Xi) / 4
        ident += good
        # P = I: the right side is sum t_j
        t = []
        for j in range(n):
            a2, w2 = sum(A[i][j].sq() for i in range(n)), sum(W[i][j].sq() for i in range(n))
            ip = sum((A[i][j].bar() * W[i][j] for i in range(n)), ZERO)
            t.append(a2 * w2 - ip.r ** 2)
            good &= Xi[j][j] == G(0, -2 * ip.i) and t[-1] >= ip.i ** 2
        diag += good and defect(list(range(n))) == sum(t)
        bound += norm2(Xi) <= 2 * n * sum(t)
        if sum(t):
            tight = max(tight, norm2(Xi) / (2 * n * sum(t)))
        # (*) on the boundary of the weight condition
        parts = [(F(rnd.randint(0, 6)), lab) for lab in labs[:3] if 1 < len(set(lab)) < n]
        wI = F(rnd.randint(0, 6))
        wJ = sum(w * (1 - F(2, len(set(lab)))) for w, lab in parts) - F(2, n) * wI
        star += wJ * defect([0] * n) + wI * defect(list(range(n))) + sum(w * defect(lab) for w, lab in parts) >= 0
    say(ident == N, 'Theorem 3: the partition identity and the bound -(1 - 2/r)|Xi|^2/4, %d of %d pairs (A, Omega), five partitions each' % (ident, N))
    say(diag == N, 'Theorem 3, P = I: diagonal of Xi = -2i y_j, right side = sum t_j, t_j >= y_j^2: %d of %d' % (diag, N))
    say(bound == N, 'Theorem 3, P = I: |Xi|^2 <= 2 n_0 sum t_j: %d of %d, largest ratio %s' % (bound, N, dec(tight, 4)))
    say(star == N, 'inequality (*) on the boundary of the weight condition: %d of %d' % (star, N))
    # an example that attains the constant: two slots
    A, W = [[G(1), G(0)], [G(0), G(-1)]], [[G(0), G(0, 1)], [G(0, -1), G(0)]]
    Xi = gsub(gmul(W, A), gmul(A, W))
    t = [sum(A[i][j].sq() for i in range(2)) * sum(W[i][j].sq() for i in range(2)) - sum((A[i][j].bar() * W[i][j] for i in range(2)), ZERO).r ** 2 for j in range(2)]
    say(norm2(Xi) == 4 * sum(t), 'the constant 2 n_0 is attained for two slots by a complex pair')

    def unit(k):
        while True:
            v = [rnd.randint(0, 3) for _ in range(k - 1)]
            s = sum(x * x for x in v)
            if s:
                return [F(2 * x, 1 + s) for x in v] + [F(abs(1 - s), 1 + s)]
    ok = okd = 0
    differs = 0
    for _ in range(120):
        n, r = rnd.randint(2, 4), rnd.randint(2, 3)
        H = [unit(r) for _ in range(n)]
        C = [[sum(x * y for x, y in zip(H[i], H[j])) for j in range(n)] for i in range(n)]
        L = [[G(rnd.randint(-3, 3), rnd.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
        X = gmul(L, adj(L))
        P = [[X[i][j] * C[i][j] for j in range(n)] for i in range(n)]
        u = [G(rnd.randint(-3, 3), rnd.randint(-3, 3)) for _ in range(n)]
        A = [[u[i] * u[j].bar() * C[i][j] for j in range(n)] for i in range(n)]
        # K = H^T diag(conj u) P diag(u) H
        K = [[sum((u[k].bar() * P[k][l] * u[l] * (H[k][a] * H[l][b]) for k in range(n) for l in range(n)), ZERO) for b in range(r)] for a in range(r)]
        PA = gmul(P, A)
        kk = tr(gmul(K, K))
        good = kk == tr(gmul(PA, PA)) and kk.i == 0

        def form(conj):
            """u^* ((H K' H^T) o P) u with K' = conj(K) or K"""
            s = ZERO
            for k in range(n):
                for l in range(n):
                    y = sum(((K[a][b].bar() if conj else K[a][b]) * (H[k][a] * H[l][b]) for a in range(r) for b in range(r)), ZERO)
                    s = s + u[k].bar() * y * P[k][l] * u[l]
            return s
        good &= form(True) == kk                                     # kappa = Tr(Xi K), multiplied by kappa
        differs += not form(False) == kk
        # S = (conj(Xi) (x) I) J, T = (I (x) P) J : the three products, with Xi replaced by K
        Kb = [[K[a][b].bar() for b in range(r)] for a in range(r)]
        S = [[sum((Kb[a][b] * H[k][b] for b in range(r)), ZERO) if j == k else ZERO for k in range(n)] for a in range(r) for j in range(n)]
        T = [[P[j][k] * H[k][a] for k in range(n)] for a in range(r) for j in range(n)]
        ST, TT, SS = gmul(adj(S), T), gmul(adj(T), T), gmul(adj(S), S)
        P2, K2 = gmul(P, P), gmul(K, K)
        good &= all(ST[k][l] == sum((Kb[a][b] * (H[k][a] * H[l][b]) for a in range(r) for b in range(r)), ZERO) * P[k][l] for k in range(n) for l in range(n))
        good &= all(TT[k][l] == P2[k][l] * C[k][l] for k in range(n) for l in range(n))
        good &= all(SS[k][l] == (sum((K2[a][b] * (H[k][a] * H[k][b]) for a in range(r) for b in range(r)), ZERO) if k == l else ZERO) for k in range(n) for l in range(n))
        ok += good
        # (d): column b of C o (P (C o u u^*)) is conj(u_b) D_b P D_b u
        PB = gmul(P, A)
        okd += all(PB[k][b] * C[k][b] == u[b].bar() * sum((P[k][l] * u[l] * (C[l][b] * C[k][b]) for l in range(n)), ZERO) for k in range(n) for b in range(n))
    say(ok == 120, 'Lemma 5 (c) with the complex conjugate of Xi in Y and in S: the five identities, %d of 120 random cases' % ok)
    say(differs > 0, 'without the conjugate the identity kappa = u^*(Y o P)u fails (%d of the 120 cases)' % differs)
    say(okd == 120, 'Lemma 5 (d): the columns, %d of 120' % okd)


def main():
    parts = {'1': part1, '2': part2, '3': part3, '4': part4, '5': part5, '6': part6, '7': part7, '8': part8}
    for k in sys.argv[1:] or sorted(parts):
        t = time.time()
        parts[k]()
        print('  (part %s: %.1f s)' % (k, time.time() - t), flush=True)
    print('checks passed: %d of %d' % (sum(OK), len(OK)))
    print('RESULT: ' + ('as stated' if all(OK) else 'SOMETHING FAILED'))
    sys.exit(0 if all(OK) else 1)


if __name__ == '__main__':
    main()
