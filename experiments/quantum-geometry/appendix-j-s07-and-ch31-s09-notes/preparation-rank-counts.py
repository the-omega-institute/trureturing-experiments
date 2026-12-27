"""Exact counts and local densities for rational preparation ranks (Appendix J.7 of the book).

An output of the two-sheet channel has rational coordinates (X, Z) = (a/D, b/D) with
gcd(a, b, D) = 1.  For retention p/q its pulled-back radial defect is C / (pD)^2 with

    C = (pD)^2 - (qa)^2 - (pb)^2.

An interior point needs preparation rank two exactly when C is not a sum of three integer
squares, that is, when C = 4^j (8v + 7).  The program

  Part 1  compares that criterion with a list of all sums of three squares
  Part 2  recounts the tables for exact input and output denominators
  Part 3  recounts the open and closed ellipse at D = 10 and the pooled counts up to D = 192
  Part 4  evaluates the recurrence F(h, t) and every limit derived from it
  Part 5  bounds the local densities by counting residues modulo powers of two, without
          using the recurrence

Parts 1 to 3 are exact integer enumerations.  Part 4 is exact rational arithmetic.  Part 5
encloses each density between two rational numbers.  The passage from these densities to the
limits is proved in the book and is not checked here.  Standard library only, no input.

Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/preparation-rank-counts.py
"""

import sys
from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0


def check(label, got, expected=True):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print(f"FAIL {label}: got {got}, expected {expected}")


def forbidden(n):
    """n > 0 has the form 4^j (8v + 7)."""
    while n % 4 == 0:
        n //= 4
    return n % 8 == 7


def three_square_mask(limit):
    """Integer whose bit n is set exactly when n <= limit is a sum of three squares."""
    full = (1 << (limit + 1)) - 1
    mask = 1
    for _ in range(3):
        mask, old = 0, mask
        for c in range(isqrt(limit) + 1):
            mask |= (old << (c * c)) & full
    return mask


LIMIT = 1024 * 1024
MASK = three_square_mask(LIMIT).to_bytes(LIMIT // 8 + 1, "little")


def representable(n):
    return MASK[n >> 3] >> (n & 7) & 1


def signs(a, b):
    return (2 if a else 1) * (2 if b else 1)


def counts(p, q, D, closed=False, by_squares=False, keep=None):
    """(rank-two points, all points) of exact denominator D in the ellipse with retention p/q."""
    two = total = 0
    for a in range(p * D // q + 1):
        rest = (p * D) ** 2 - (q * a) ** 2
        g = gcd(a, D)
        for b in range(D + 1):
            C = rest - (p * b) ** 2
            if C < 0 or (C == 0 and not closed):
                break
            if gcd(g, b) != 1 or (keep and not keep(a, b)):
                continue
            w = signs(a, b)
            total += w
            if C and (not representable(C) if by_squares else forbidden(C)):
                two += w
    return two, total


# Part 1 ------------------------------------------------------------------------------------
check(f"n is not a sum of three squares exactly when n = 4^j(8v+7), 1 <= n <= {LIMIT}",
      all(bool(representable(n)) != forbidden(n) for n in range(1, LIMIT + 1)))

# Part 2 ------------------------------------------------------------------------------------
check("exact input denominators 2..65: both rank tests agree",
      all(counts(1, 1, D) == counts(1, 1, D, by_squares=True) for D in range(2, 66)))
for D, expected in ((63, (3552, 10856)), (64, (3192, 9644)), (65, (4176, 12652)),
                    (315, (86908, 260580)), (1001, (1013068, 3040072)),
                    (1024, (823448, 2470624))):
    check(f"input disk, exact denominator {D}: rank two / all = {expected[0]}/{expected[1]}",
          counts(1, 1, D), expected)
for D, expected, ratio in ((511, (33292, 401712), Q(8323, 100428)),
                           (514, (164096, 311172), Q(41024, 77793)),
                           (516, (116080, 278644), Q(29020, 69661))):
    check(f"output ellipse r^n = 1/2, exact denominator {D}: {expected[0]}/{expected[1]}",
          counts(1, 2, D), expected)
    check(f"output ellipse r^n = 1/2, exact denominator {D}: same count from sums of squares",
          counts(1, 2, D, by_squares=True), expected)
    check(f"output ellipse r^n = 1/2, exact denominator {D}: ratio {ratio}", Q(*expected), ratio)

# Part 3 ------------------------------------------------------------------------------------
check("D = 10, open ellipse r^n = 1/2: 52 of 108", counts(1, 2, 10), (52, 108))
check("D = 10, closed ellipse r^n = 1/2: 52 of 112", counts(1, 2, 10, closed=True), (52, 112))
check("D = 10: the boundary points are (+-3, +-8)",
      [(a, b) for a in range(6) for b in range(11)
       if 4 * a * a + b * b == 100 and gcd(gcd(a, b), 10) == 1], [(3, 8)])

ranks = {1: [0, 0], 2: [0, 0]}          # rank -> [points with P <= 5/32, all points]
for D in range(1, 193):
    for a in range(D // 2 + 1):
        g = gcd(a, D)
        for b in range(D + 1):
            C = D * D - 4 * a * a - b * b
            if C <= 0:
                break
            if gcd(g, b) == 1:
                w = signs(a, b)
                cell = ranks[2 if forbidden(C) else 1]
                cell[1] += w
                if 4 * (a * a + b * b) <= D * D:      # P = (1+X^2+Z^2)/8 <= 5/32
                    cell[0] += w
check("r^n = 1/2, D <= 192, rank one: 1163085 of 2328357 have P <= 5/32",
      tuple(ranks[1]), (1163085, 2328357))
check("r^n = 1/2, D <= 192, rank two: 387530 of 772586 have P <= 5/32",
      tuple(ranks[2]), (387530, 772586))


# Part 4 ------------------------------------------------------------------------------------
def F(h, t):
    if h == 0:
        return Q(1, 3)
    if t == 0:
        return Q(1, 12) if h == 1 else Q(1, 24)
    extra = Q(1, 4) if h == 1 else (Q(0) if t == 1 else Q(1, 2))
    return F(h - 1, t - 1) / 2 + extra


def L(h, t):
    return F(h, 0) if t == 0 else (4 * F(h, t) - F(h, t - 1)) / 3


TOP = 12
check(f"F(h,t) = 1 - 7/(6*2^h) for t >= h, h <= {TOP}",
      all(F(h, t) == 1 - Q(7, 6 * 2 ** h) for h in range(1, TOP + 1) for t in range(h, h + 6)))
check(f"F(h,t) = 1 - (2 - F(h-t,0))/2^t for 1 <= t < h <= {TOP}",
      all(F(h, t) == 1 - (2 - F(h - t, 0)) / 2 ** t for h in range(2, TOP + 1) for t in range(1, h)))
check("h = 1: the three limits are 1/12, 19/36, 5/12",
      [L(1, t) for t in range(4)], [Q(1, 12), Q(19, 36), Q(5, 12), Q(5, 12)])
check("q = 4: 1/24, 1/24, 67/72, 17/24, 17/24",
      [L(2, t) for t in range(5)], [Q(1, 24), Q(1, 24), Q(67, 72), Q(17, 24), Q(17, 24)])
check("q = 8: 1/24, 1/72, 11/16, 139/144, 41/48",
      [L(3, t) for t in range(5)], [Q(1, 24), Q(1, 72), Q(11, 16), Q(139, 144), Q(41, 48)])
check(f"number of distinct limits: 3, 3, then h + 2, for h <= {TOP}",
      [len({L(h, t) for t in range(h + 8)}) for h in range(1, TOP + 1)],
      [3, 3] + [h + 2 for h in range(3, TOP + 1)])
check(f"3 <= h <= {TOP}: L_h(t) = 1 - 47/(36*2^t) for 2 <= t <= h-2",
      all(L(h, t) == 1 - Q(47, 36 * 2 ** t) for h in range(3, TOP + 1) for t in range(2, h - 1)))
check(f"3 <= h <= {TOP}: the last three values and their order",
      all([L(h, h - 1), L(h, h + 1), L(h, h)]
          == [1 - Q(5, 2 * 2 ** h), 1 - Q(7, 6 * 2 ** h), 1 - Q(5, 18 * 2 ** h)]
          and max(L(h, t) for t in range(h - 1)) < L(h, h - 1) < L(h, h + 1) < L(h, h)
          for h in range(3, TOP + 1)))


def pooled(h):
    """Sum of 2^(-s-1) F(h, s); the terms with s >= h form a geometric series."""
    return sum(F(h, s) / 2 ** (s + 1) for s in range(h)) + F(h, h) / 2 ** h


weights = [Q(4, 7)] + [Q(3, 7 * 2 ** s) for s in range(1, 60)]
check("weights 4/7 and 3/(7*2^s): the first 60 miss total 1 by exactly 3/(7*2^59)",
      1 - sum(weights), Q(3, 7 * 2 ** 59))
check(f"sum of w_s L_h(s) = sum of 2^(-s-1) F(h,s), exactly, h <= {TOP}",
      all(sum(weights[s] * L(h, s) for s in range(h + 1)) + L(h, h + 1) * Q(3, 7 * 2 ** h)
          == pooled(h) for h in range(1, TOP + 1)))
check(f"pooled limit 7/36 + 1/(18*4^(h-1)), h <= {TOP}",
      all(pooled(h) == Q(7, 36) + Q(1, 18 * 4 ** (h - 1)) for h in range(1, TOP + 1)))
check("pooled limits at 1/2, 1/4, 1/8 are 1/4, 5/24, 19/96",
      [pooled(h) for h in (1, 2, 3)], [Q(1, 4), Q(5, 24), Q(19, 96)])
check(f"pooled recurrence M_h = 1/48 + M_(h-1)/4 + 1/8, 2 <= h <= {TOP}",
      all(pooled(h) == Q(1, 48) + pooled(h - 1) / 4 + Q(1, 8) for h in range(2, TOP + 1)))
check("odd q: 1/5, 2/5, 4/5 give 1/3, 5/12, 17/24",
      [Q(1, 3), 1 - Q(7, 12), 1 - Q(7, 24)], [Q(1, 3), Q(5, 12), Q(17, 24)])
check("matrix-entry height, (L + c)/2 in the three cases",
      (Q(1, 3) + Q(1, 6)) / 2 == Q(1, 4)
      and all((1 - Q(7, 6 * 2 ** h) + 1 - Q(5, 6 * 2 ** h)) / 2 == 1 - Q(1, 2 ** h)
              and (pooled(h) + Q(1, 12)) / 2 == Q(5, 36) + Q(1, 9 * 4 ** h)
              for h in range(1, TOP + 1)))


def dfact(n):
    return 1 if n <= 0 else n * dfact(n - 2)


def disk_moment(i, j):
    """E[U^(2i) V^(2j)] for (U, V) uniform in the unit disk: the squared radius is uniform."""
    return Q(1, i + j + 1) * Q(dfact(2 * i - 1) * dfact(2 * j - 1), dfact(2 * i + 2 * j))


check("disk moments E[U^2] = 1/4, E[U^4] = 1/8, E[U^2 V^2] = 1/24",
      [disk_moment(1, 0), disk_moment(2, 0), disk_moment(1, 1)], [Q(1, 4), Q(1, 8), Q(1, 24)])
purity_ok = True
for m in (Q(1, 2), Q(1, 3), Q(2, 3), Q(1)):
    mean = (1 + m ** 2 * disk_moment(1, 0) + disk_moment(0, 1)) / 8
    second = (1 + m ** 4 * disk_moment(2, 0) + disk_moment(0, 2) + 2 * m ** 2 * disk_moment(1, 1)
              + 2 * m ** 2 * disk_moment(1, 0) + 2 * disk_moment(0, 1)) / 64
    purity_ok &= mean == (5 + m ** 2) / 32 and second - mean ** 2 == (3 * m ** 4 - 2 * m ** 2 + 3) / 3072
check("purity mean (5+m^2)/32 and variance (3m^4-2m^2+3)/3072 at m = 1/2, 1/3, 2/3, 1", purity_ok)
check("m = 1/2: conditional mean 21/128; G(1/4) = (1/4)/(1/2) = 1/2",
      [(5 + Q(1, 4)) / 32, Q(1, 4) / Q(1, 2)], [Q(21, 128), Q(1, 2)])


# Part 5 ------------------------------------------------------------------------------------
def decide(c, bits):
    """c modulo 2^bits: 1 forbidden, 0 representable, None if the residue does not decide."""
    if c == 0:
        return None
    v = (c & -c).bit_length() - 1
    if v > bits - 3:
        return None
    return int(v % 2 == 0 and (c >> v) % 8 == 7)


def density(p, q, D, bits=13, keep=lambda a, b: True):
    """Enclosure of the density of the forbidden form over the kept residue pairs (a, b).

    keep may depend only on the parities of a and b."""
    size = 1 << bits
    rows = Counter(((q * a) ** 2 % size, a % 2) for a in range(size))
    cols = Counter(((p * b) ** 2 % size, b % 2) for b in range(size))
    verdict = [decide(c, bits) for c in range(size)]
    yes = unknown = total = 0
    for (x, a), m in rows.items():
        rest = (p * D) ** 2 - x
        for (y, b), n in cols.items():
            if keep(a, b):
                total += m * n
                d = verdict[(rest - y) % size]
                if d is None:
                    unknown += m * n
                elif d:
                    yes += m * n
    return Q(yes, total), Q(yes + unknown, total)


def inside(value, interval, width=Q(1, 100)):
    return interval[0] <= value <= interval[1] and interval[1] - interval[0] < width


for h in range(0, 4):
    for t in range(0, 6):
        box = density(3, 5 * 2 ** h, 7 * 2 ** t)
        check(f"p = 3, q = 5*2^{h}, D = 7*2^{t}: F = {F(h, t)} lies in the residue enclosure",
              inside(F(h, t), box))
for s in range(0, 4):
    value = Q(1, 3) if s == 0 else 1 - Q(7, 6 * 2 ** s)
    for t in range(0, 4):
        check(f"p = 3*2^{s}, q = 25, D = 7*2^{t}: {value} lies in the residue enclosure",
              inside(value, density(3 * 2 ** s, 25, 7 * 2 ** t)))
for p, q, c in ((3, 5, Q(1, 6)), (3, 10, Q(1, 12)), (3, 20, Q(1, 12)), (6, 25, 1 - Q(5, 12)),
                (12, 25, 1 - Q(5, 24))):
    check(f"p/q = {p}/{q}, class D, b odd and a even: {c} lies in the residue enclosure",
          inside(c, density(p, q, 7, keep=lambda a, b: a % 2 == 0 and b % 2 == 1)))
primitive = lambda a, b: a % 2 == 1 or b % 2 == 1
for p, q, h in ((3, 5, 0), (3, 10, 1), (6, 25, 1), (3, 20, 2), (12, 25, 2)):
    value = Q(1, 3) if h == 0 else 1 - Q(7, 6 * 2 ** h)
    check(f"dyadic output grid, p/q = {p}/{q}: {value} lies in the residue enclosure",
          inside(value, density(p, q, 256, keep=primitive)))

print(f"{'FAIL' if FAILURES else 'PASS'} {CHECKS} checks" + (f", {FAILURES} failures" if FAILURES else ""))
sys.exit(1 if FAILURES else 0)
