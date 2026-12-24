#!/usr/bin/env python3
"""Replay of the finite evidence for height-capped-bell-angles.md.

Notation of the note
  ray (s,t)     coprime integers s, t >= 0, angle theta = 2 arctan(t/s), height max(s,t)
  P_k, H_k      Pell numbers and H_k = P_k + P_(k-1)
  theta0        target angle, tau = tan(theta0/2) = (p + q sqrt d)/r, tau' its conjugate
  u             theta - theta0
  alpha, rho    alpha = t - s tau, rho = alpha/alpha'
  deficit       N cos theta0 - sum of the N cosines, for N angles with sum >= N theta0

Sections
  A  Theorem 1: Pell identities, positions of the rays, the constants of the proof, all caps
  B  Theorem 1 for the caps M = 1 and M = 2
  C  Theorem 2: caps on the denominator of cosine and sine
  D  Theorem 3: the chained quantity with six angles, the relaxed maximum and its realisability
  E  Theorem 4: identities, the companion ray, cancellation of four positions
  F  Theorem 4(a): complete searches for four angles and six targets
  G  Theorem 4(b): the construction behind the upper bound

How the searches work.  The deficit is sin(theta0) * (sum of the u_i) + sum of the g(u_i), where
g(u) = cos(theta0) - cos(theta0 + u) - sin(theta0) u is nonnegative.  A ray with g(u) larger than
the deficit of a known admissible choice is therefore useless for this cap and for all larger caps.
For fixed s the function g is monotone in t on both sides of s tau as long as t <= s, and it has a
positive lower bound for t > s.  So the rays that can matter are found completely by moving away
from s tau in both directions until g is too large.  All choices of N such rays are then compared
by a meet-in-the-middle search.

Angles are integers in units of 2^-160, and all accumulated errors stay below 2^-140.  Comparisons
that are closer than this are decided exactly, in the integers or in Z[sqrt d].

Standard library only, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/height-capped-bell-angles.py
"""

import itertools
import sys
from bisect import bisect_left
from fractions import Fraction as Fr
from math import gcd, isqrt

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print("FAIL %s: got %s, expected %s" % (claim, got, expected), flush=True)


# ---------------------------------------------------------------- fixed-point arctangent
BITS = 160
ONE = 1 << BITS
EPS = 1 << 20                      # 2^-140 in units of 2^-160


def fx(q):
    """A rational number in units of 2^-160, rounded down."""
    q = Fr(q)
    return (q.numerator << BITS) // q.denominator


def atan_series(y):
    """arctan(y/ONE) in fixed point, for small |y|."""
    square = y * y >> BITS
    power, total, k = y, 0, 1
    while power not in (0, -1):
        total += power // k if k % 4 == 1 else -(power // k)
        power = power * square >> BITS
        k += 2
    return total


PI = 16 * atan_series(ONE // 5) - 4 * atan_series(ONE // 239)
TABLE = [0]
for j in range(1, 257):            # arctan(j/256) = arctan((j-1)/256) + arctan(256/(65536+j(j-1)))
    TABLE.append(TABLE[-1] + atan_series((256 << BITS) // (65536 + j * (j - 1))))


def atan_unit(x):
    """arctan(x/ONE) for 0 <= x <= ONE."""
    j = x >> (BITS - 8)
    return TABLE[j] + atan_series(((256 * x - j * ONE) << BITS) // (256 * ONE + j * x))


def angle(ray):
    """2 arctan(t/s)."""
    s, t = ray
    if t <= s:
        return 2 * atan_unit((t << BITS) // s)
    return PI - 2 * atan_unit((s << BITS) // t)


def cosine(ray):
    s, t = ray
    return Fr(s * s - t * t, s * s + t * t)


def ring_sign(a, b, d):
    """Sign of a + b sqrt(d) for integers a, b and d > 1 not a square."""
    if a >= 0 and b >= 0:
        return 1 if a or b else 0
    if a <= 0 and b <= 0:
        return -1
    size = a * a - d * b * b
    return (1 if size > 0 else -1) * (1 if a > 0 else -1)


# ---------------------------------------------------------------- targets and searches
class Target:
    """Target angle theta0 = 2 arctan((p + q sqrt d)/r)."""

    def __init__(self, p, q, d, r):
        self.p, self.q, self.d, self.r = p, q, d, r
        root = isqrt(d << (2 * BITS))
        self.root = root
        self.tau = (p * ONE + q * root) // r
        self.conj = (p * ONE - q * root) // r
        square = self.tau * self.tau >> BITS
        self.cos = ((ONE - square) << BITS) // (ONE + square)
        self.sin = (2 * self.tau << BITS) // (ONE + square)
        self.theta = 2 * atan_unit(self.tau)
        # lower bound of g on the rays with t > s: g rises, then falls, so an end point decides
        self.far = min(self.g(PI // 2 - self.theta, 0), self.g(PI - self.theta, -ONE)) - EPS

    def g(self, u, cos_theta):
        return self.cos - cos_theta - (self.sin * u >> BITS)

    def entry(self, ray):
        """(g, u, cos theta0 - cos theta, ray)."""
        s, t = ray
        u = angle(ray) - self.theta
        c = ((s * s - t * t) << BITS) // (s * s + t * t)
        return self.g(u, c), u, self.cos - c, ray

    def useful(self, M, bound):
        """All rays of height M with g <= bound, by the monotonicity of g."""
        if bound is None or bound >= self.far:
            for s in range(M):
                if gcd(s, M) == 1:
                    e = self.entry((s, M))
                    if bound is None or e[0] <= bound:
                        yield e
        low = self.tau * M >> BITS
        for start, step in ((min(low, M), -1), (low + 1, 1)):
            t = start
            while 0 <= t <= M:
                e = self.entry((M, t))
                if bound is not None and e[0] > bound:
                    break
                if gcd(M, t) == 1:
                    yield e
                t += step

    def excess_sign(self, rays):
        """Exact sign of (sum of the angles) - N theta0, for a sum close to N theta0."""
        d = self.d
        re, im = (1, 0), (0, 0)                     # elements a + b sqrt d of Z[sqrt d]

        def times(re, im, x, y):                    # multiply by x + i y

            def m(v, w):
                return v[0] * w[0] + d * v[1] * w[1], v[0] * w[1] + v[1] * w[0]
            a, b, c, e = m(re, x), m(im, y), m(re, y), m(im, x)
            return (a[0] - b[0], a[1] - b[1]), (c[0] + e[0], c[1] + e[1])
        for s, t in rays:
            re, im = times(re, im, (s, 0), (t, 0))
            re, im = times(re, im, (self.r, 0), (-self.p, -self.q))
        return ring_sign(im[0], im[1], d)


def best_choices(target, pool, N, bound):
    """Least deficit of N rays from the pool with sum of angles >= N theta0, and all optimal choices."""
    half = []
    for combo in itertools.combinations_with_replacement(range(len(pool)), N // 2):
        if bound is None or sum(pool[i][0] for i in combo) <= bound + EPS:
            half.append((sum(pool[i][1] for i in combo), sum(pool[i][2] for i in combo), combo))
    half.sort()
    keys = [h[0] for h in half]
    suffix = [None] * len(half)
    low = None
    for i in range(len(half) - 1, -1, -1):
        low = half[i][1] if low is None or half[i][1] < low else low
        suffix[i] = low
    least, first = None, []
    for u, cost, combo in half:
        p = bisect_left(keys, -u - EPS)
        if p < len(half):
            value = cost + suffix[p]
            first.append((value, p, u, cost, combo))
            least = value if least is None or value < least else least
    if least is None:
        return None, []
    window = EPS
    while True:                                     # exact comparison of everything near the minimum
        found = {}
        for value, p, u, cost, combo in first:
            if value <= least + window:
                for j in range(p, len(half)):
                    if cost + half[j][1] <= least + window:
                        rays = tuple(sorted(pool[i][3] for i in combo + half[j][2]))
                        excess = u + half[j][0]
                        if rays not in found and (excess > EPS or target.excess_sign(rays) >= 0):
                            found[rays] = sum(cosine(z) for z in rays)
        if found:
            break
        if window > 16 * ONE:                       # every deficit is smaller: no admissible choice at all
            return None, []
        window *= 1 << 20
    top = max(found.values())
    return top, sorted(rays for rays, value in found.items() if value == top)


def optima(target, N, last, source=None):
    """For every cap 1..last: (cap, best sum of cosines, all optimal choices)."""
    pool, bound, top, rays = [], None, None, []
    for M in range(1, last + 1):
        if source is None:
            new = list(target.useful(M, bound))
        else:
            new = [e for e in map(target.entry, source.get(M, ())) if bound is None or e[0] <= bound]
        if new:
            pool = [e for e in pool + new if bound is None or e[0] <= bound]
            top, rays = best_choices(target, pool, N, bound)
            if top is not None:
                bound = N * target.cos - fx(top) + EPS
        yield M, top, rays


def jumps(rows):
    """Caps at which the best sum of cosines is larger than for the cap before."""
    out, before = [], None
    for M, top, _ in rows:
        if before is not None and top > before:
            out.append(M)
        before = top
    return out


def gauss(rays):
    """Product of the numbers s + i t."""
    x, y = 1, 0
    for s, t in rays:
        x, y = x * s - y * t, x * t + y * s
    return x, y


def all_rays(M):
    return [(s, t) for s in range(M + 1) for t in range(M + 1) if gcd(s, t) == 1]


P = [0, 1]
while len(P) < 80:
    P.append(2 * P[-1] + P[-2])
H = [None] + [P[k] + P[k - 1] for k in range(1, 80)]
QUARTER = Target(-1, 1, 2, 1)       # theta0 = pi/4
SIXTH = Target(2, -1, 3, 1)         # theta0 = pi/6


# ---------------------------------------------------------------- A
def section_a():
    check("A: H_n^2 - 2 P_n^2 = (-1)^n and P_(2n-1) = P_n^2 + P_(n-1)^2 for n <= 39",
          all(H[n] ** 2 - 2 * P[n] ** 2 == (-1) ** n and P[2 * n - 1] == P[n] ** 2 + P[n - 1] ** 2
              for n in range(1, 40)))
    check("A: the angles of (P_k,P_(k-1)) and (H_k,H_(k-1)) add up to a right angle, 2 <= k <= 39",
          all(z[0] == z[1] > 0 for z in (gauss([(P[k], P[k - 1]), (H[k], H[k - 1])])
                                         for k in range(2, 40))))
    count, basis, positive, inside, beyond = 0, True, True, True, True
    for k in range(2, 7):
        p, q = P[k], P[k - 1]
        det = p * (p - q) - q * (p + q)
        for s, t in all_rays(H[k + 1] - 1):
            x, y = det * (s * (p - q) - t * (p + q)), det * (p * t - q * s)
            basis &= det in (1, -1) and (x * p + y * (p + q), x * q + y * (p - q)) == (s, t)
            positive &= ring_sign(x, y, 2) > 0
            if x > 0 and y > 0:
                inside &= (x, y) == (1, 1)
            if y < 0:
                beyond &= x <= -4 * y and x * x > 2 * y * y
            count += 1
    check("A: Lemma 3 on all rays of height < H_(k+1), 2 <= k <= 6: coordinates (x,y) in the basis e1, e2",
          (count, basis, positive), (41541, True, True))
    check("A: Lemma 3(ii) on the same rays: only w = e1 + e2 lies strictly between e1 and e2", inside)
    check("A: Lemma 3(iv) on the same rays: y < 0 implies sqrt2 |y| < x <= 4 |y|", beyond)

    # constants of Section 5.4, with the bound delta < 0.1419
    d = Fr(1419, 10000)
    tangent = 5 * isqrt(2 << (2 * BITS)) - 7 * ONE
    check("A: delta = 2 arctan(5 sqrt2 - 7) < 0.1419 for k = 2", 2 * atan_unit(tangent) + EPS < fx(d))

    def lower(kappa):
        v = kappa * d
        return kappa ** 2 / 2 * (1 - v / 3 - v * v / 12)
    values = [lower(Fr(n, 100)) for n in (100, 144, 154, 188, 207)]
    bounds = [Fr(475, 1000), Fr(96, 100), Fr(109, 100), Fr(159, 100), Fr(191, 100)]
    check("A: (9) Pi(1) > 0.475, Pi(1.44) > 0.96, Pi(1.54) > 1.09, Pi(1.88) > 1.59, Pi(2.07) > 1.91",
          all(v > b for v, b in zip(values, bounds)))
    check("A: the three contradictions: 1.91+0.96, 1.59+2*0.475 and 1.09+2*0.475 exceed 2",
          bounds[4] + bounds[1] > 2 and bounds[3] + 2 * bounds[0] > 2 and bounds[2] + 2 * bounds[0] > 2)
    root = isqrt(2 << (2 * BITS))
    end = ONE + root - 3 * PI // 4
    check("A: G(3 pi/4) = 1 + sqrt2 - 3 pi/4 > 0.058 > 2 delta^2",
          end - EPS > fx(Fr(58, 1000)) > fx(2 * d * d))
    far = ((4 * ONE + root) << BITS) // (4 * ONE - root)
    product = tangent * far >> BITS
    reach = far - (far * (product * product >> BITS) >> BITS) // 3
    check("A: X0 (1 - (T X0)^2/3) > 2.07 with X0 = (4+sqrt2)/(4-sqrt2), T = 5 sqrt2 - 7",
          reach - EPS > fx(Fr(207, 100)))
    omega2 = 3 * ONE - 2 * root
    top = (omega2 * tangent) // atan_unit(tangent)
    check("A: the normalised position of w lies between 0.1715 and 0.172",
          fx(Fr(1715, 10000)) < omega2 - EPS and top + EPS < fx(Fr(172, 1000)))

    last, good, rungs, before = 60000, True, [], None
    k = 2
    for M, top, rays in optima(QUARTER, 4, last):
        if M < 3:
            continue
        if M == H[k + 1]:
            k += 1
        e1, e2 = (P[k], P[k - 1]), (H[k], H[k - 1])
        ok = (H[k] <= M < H[k + 1] and rays == [tuple(sorted([e1, e1, e2, e2]))]
              and top == Fr(2 * H[2 * k - 1], P[2 * k - 1])
              and 8 - top ** 2 == Fr(4, P[2 * k - 1] ** 2))
        good &= ok and QUARTER.excess_sign(rays[0]) == 0
        if rays != before:
            rungs.append(M)
        before = rays
    check("A: Theorem 1 by complete search for every cap 3 <= M <= %d: value, unique optimum, gap" % last, good)
    check("A: Theorem 1: caps 3 <= M <= %d at which the optimal choice changes" % last, rungs,
          [3, 7, 17, 41, 99, 239, 577, 1393, 3363, 8119, 19601, 47321])
    check("A: Section 5.5: 29/289 <= P_(2k-1)/M^2 <= 29/49 at both ends of H_k <= M < H_(k+1), 2 <= k <= 39",
          all(Fr(29, 289) < Fr(P[2 * k - 1], (H[k + 1] - 1) ** 2) and Fr(P[2 * k - 1], H[k] ** 2) <= Fr(29, 49)
              for k in range(2, 40)))


# ---------------------------------------------------------------- B
def section_b():
    for M, expected in ((1, Fr(2)), (2, Fr(12, 5))):
        top = max(sum(cosine(z) for z in rays)
                  for rays in itertools.combinations_with_replacement(all_rays(M), 4)
                  if sum(angle(z) for z in rays) >= PI - EPS)
        check("B: M = %d: largest sum of four cosines with angle sum >= pi" % M, top, expected)
    # b0 = (3,3,sqrt7)/5, b1 = (3,-3,sqrt7)/5, a0 = (1,0,0), a1 = (0,1,0)
    unit = Fr(9 + 9 + 7, 25)
    table = (Fr(3, 5), Fr(3, 5), Fr(3, 5), Fr(-3, 5))
    check("B: M = 2: unit vectors in dimension 3 reach 12/5",
          (unit, table[0] + table[1] + table[2] - table[3]), (1, Fr(12, 5)))
    turns = {(1, 0): Fr(1), (3, 4): Fr(3, 5), (0, 1): Fr(0), (-3, 4): Fr(-3, 5), (-1, 0): Fr(-1)}

    def compose(z, w):
        x, y = z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]
        n = gcd(x, y)
        return x // n, y // n
    signed = [(x, y) for x, y in turns] + [(x, -y) for x, y in turns if y]
    best = None
    for b0, b1, step in itertools.product(signed, repeat=3):
        a1 = compose(b0, step)
        x, y = compose(a1, (b1[0], -b1[1]))
        if (x, abs(y)) in turns:
            value = turns[b0[0], abs(b0[1])] + turns[b1[0], abs(b1[1])] + turns[step[0], abs(step[1])] - turns[x, abs(y)]
            best = value if best is None or value > best else best
    check("B: M = 2: in the plane the maximum is only 2", best, 2)


# ---------------------------------------------------------------- C
def section_c():
    last = 60000
    source, side = {}, isqrt(2 * last)
    for s in range(side + 1):
        for t in range(isqrt(2 * last - s * s) + 1):
            if gcd(s, t) == 1:
                c = s * s + t * t
                c = c // 2 if s % 2 and t % 2 else c
                if c <= last:
                    source.setdefault(c, []).append((s, t))
    # imbalance |a - b|/c of a = s^2 - t^2, b = 2 s t, reduced
    best, good, k = Fr(1), True, 1
    for c in range(1, last + 1):
        for s, t in source.get(c, ()):
            a, b, n = s * s - t * t, 2 * s * t, s * s + t * t
            best = min(best, Fr(abs(a - b), n))
        if c == P[2 * k + 1]:
            k += 1
        good &= best == Fr(1, P[2 * k - 1])
    check("C: the least |a-b|/c over all angles with denominator <= C is 1/P_(2k-1), 1 <= C <= %d" % last, good)
    good, k = True, 2
    for C, top, rays in optima(QUARTER, 4, last, source):
        if C < 5:
            continue
        if C == P[2 * k + 1]:
            k += 1
        e1, e2 = (P[k], P[k - 1]), (H[k], H[k - 1])
        good &= rays == [tuple(sorted([e1, e1, e2, e2]))] and top == Fr(2 * H[2 * k - 1], P[2 * k - 1])
    check("C: Theorem 2 by complete search for every cap 5 <= C <= %d: value and unique optimum" % last, good)
    check("C: 2 is not a square modulo 3 or 5", all(x * x % m != 2 for m in (3, 5) for x in range(m)))
    check("C: P_(2k+1) = 6 P_(2k-1) - P_(2k-3) for 2 <= k <= 38",
          all(P[2 * k + 1] == 6 * P[2 * k - 1] - P[2 * k - 3] for k in range(2, 39)))


# ---------------------------------------------------------------- D
def totient(n):
    out, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            out -= out // p
            while m % p == 0:
                m //= p
        p += 1
    return out - out // m if m > 1 else out


def realised(rays):
    """The conditions of Lemma 2 with the largest of the angles as the supplement of the closing pair."""
    a = sorted(angle(z) for z in rays)
    return a[-1] + a[-2] <= PI - EPS and sum(a[:-1]) <= PI - EPS and sum(a) >= PI + EPS


def section_d(last):
    check("D: phi(2n) = 2 only for n = 2, 3 among 2 <= n <= 2000",
          [n for n in range(2, 2001) if totient(2 * n) == 2], [2, 3])
    check("D: tan(pi/8) = sqrt2 - 1 and tan(pi/12) = 2 - sqrt3",
          abs(QUARTER.theta - PI // 4) < EPS and abs(SIXTH.theta - PI // 6) < EPS)

    # the two caps of Theorem 3(2)
    A, B = angle((4, 1)), angle((3, 1))
    c0, c1 = fx(Fr(15, 17)), fx(Fr(4, 5))

    def above(ray):                                # chord through (A, 15/17), (B, 4/5) minus the cosine
        return c0 - (c0 - c1) * (angle(ray) - A) // (B - A) - fx(cosine(ray))
    order = [(1, 0), (4, 1), (3, 1), (2, 1), (3, 2), (4, 3), (1, 1), (3, 4), (2, 3), (1, 2), (1, 3), (1, 4), (0, 1)]
    listed = [145, 0, 0, 47, 129, 174, 302, 430, 475, 557, 605, 605, 460]
    check("D: height <= 4: the 13 rays and their distances to the chord, in thousandths rounded down",
          (sorted(order) == sorted(all_rays(4)), [(above(z) + EPS) * 1000 >> BITS for z in order]), (True, listed))
    extra = [(5, 1), (5, 2), (5, 3), (5, 4)]
    check("D: height 5: distances of (5,1), (5,2), (5,3), (5,4) in units of 10^-4, rounded down",
          [above(z) * 10000 >> BITS for z in extra], [103, 128, 948, 2018])
    check("D: height <= 5: the distance is never negative, is 0 only for (4,1) and (3,1), exceeds 0.40 for t > s",
          sorted(z for z in all_rays(5) if above(z) < EPS) == [(3, 1), (4, 1)]
          and all(above(z) > (fx(Fr(2, 5)) if z[1] > z[0] else -EPS) for z in all_rays(5)))
    for M, top, choice in ((4, Fr(436, 85), ((3, 1),) * 2 + ((4, 1),) * 4),
                           (5, Fr(5713, 1105), ((3, 1),) * 2 + ((4, 1),) * 3 + ((5, 1),))):
        table = [(angle(z), cosine(z), z) for z in sorted(all_rays(M))]
        best, where = None, []
        for combo in itertools.combinations_with_replacement(table, 6):
            total = sum(e[0] for e in combo)
            if total > PI - EPS and (total > PI + EPS or SIXTH.excess_sign([e[2] for e in combo]) >= 0):
                value = sum(e[1] for e in combo)
                if best is None or value > best:
                    best, where = value, []
                if value == best:
                    where.append(tuple(e[2] for e in combo))
        check("D: M = %d: all choices of six rays: maximum %s, attained by one multiset" % (M, top),
              (best, where), (top, [choice]))
        check("D: M = %d: this choice satisfies the conditions of Lemma 2, least I_3 = %s" % (M, 3 - top / 2),
              realised(choice))
    check("D: (4+i)^3 (3+i)^2 (5+i) = -18 + 3574 i", gauss([(4, 1)] * 3 + [(3, 1)] * 2 + [(5, 1)]), (-18, 3574))

    # convergents of 2 - sqrt3 = [0; 3, 1, 2, 1, 2, ...]
    conv, terms = [(0, 1), (1, 0)], [0, 3] + [1, 2] * 30          # pairs (numerator, denominator)
    middle = set()
    for a in terms:
        middle |= {(conv[-2][0] + i * conv[-1][0], conv[-2][1] + i * conv[-1][1]) for i in range(1, a)}
        conv.append((conv[-2][0] + a * conv[-1][0], conv[-2][1] + a * conv[-1][1]))
    conv = conv[2:]
    norms = {t * t - 4 * s * t + s * s for t, s in conv} | {t * t - 4 * s * t + s * s for t, s in middle}
    check("D: heights of the convergents of 2 - sqrt3 up to 600", [s for t, s in conv if 1 < s <= 600],
          [3, 4, 11, 15, 41, 56, 153, 209, 571])
    check("D: heights of its intermediate convergents, 3 <= s <= 600", sorted(s for t, s in middle if 3 <= s <= 600),
          [7, 26, 97, 362])
    check("D: t^2 - 4st + s^2 for 62 convergents and all intermediate ones between them", sorted(norms), [-3, -2, 1])

    rows = list(optima(SIXTH, 6, last))
    table = [(1, 4), (2, Fr(22, 5)), (3, 5), (4, Fr(436, 85)), (5, Fr(5713, 1105)), (7, Fr(23329, 4505)),
             (9, Fr(23356, 4505)), (11, Fr(33146869, 6383585)), (15, Fr(73317551, 14114165))]
    check("D: S_3* for M = 1, 2, 3, 4, 5, 7, 9, 11, 15", [(M, rows[M - 1][1]) for M, _ in table], table)
    found = [j for j in jumps(rows) if j >= 3]
    check("D: six angles, complete search for every cap M <= %d: jumps from 3 on" % last, found,
          [3, 4, 5, 7, 9, 11, 15, 19, 23, 26, 34, 37, 41, 48, 49, 67, 71, 86, 89, 100, 101, 115, 116, 131, 138, 153,
           179, 183, 220, 235, 250, 265, 321, 362, 515, 668, 780, 933, 1295, 1310])
    check("D: for 3 <= M <= %d the optimal choice is unique" % last, all(len(c) == 1 for M, _, c in rows if M >= 3))
    special = {s for t, s in conv} | {s for t, s in middle}
    check("D: the jumps from 3 on at heights of convergents or intermediate convergents",
          [j for j in found if j in special], [3, 4, 7, 11, 15, 26, 41, 153, 362, 780])
    check("D: convergent and intermediate heights from 3 to %d without a jump" % last,
          [s for s in sorted(special) if 3 <= s <= last and s not in found], [56, 97, 209, 571, 1351])
    check("D: every optimal choice for 3 <= M <= %d satisfies the conditions of Lemma 2" % last,
          all(realised(c) for M, top, rays in rows if M >= 3 for c in rays))
    near = {(s, t) for t, s in conv} | {(s, t) for t, s in middle}
    check("D: caps 3 <= M <= %d with an optimal choice made only of convergents and intermediate ones" % last,
          [M for M, top, rays in rows if M >= 3 and any(set(c) <= near for c in rays)],
          [3, 4, 7, 8, 15, 16, 17, 18])
    scaled = [(M, 6 * SIXTH.cos - fx(top)) for M, top, rays in rows if M >= 20]
    check("D: for 20 <= M <= %d: deficit * M^(11/5) < 0.76" % last,
          all((v * 100) ** 5 * M ** 11 < (76 * ONE) ** 5 for M, v in scaled))
    check("D: for 20 <= M <= %d: 14 < deficit * M^(24/7) < 99 and deficit * M^(26/7) > 44" % last,
          all((14 * ONE) ** 7 < v ** 7 * M ** 24 < (99 * ONE) ** 7 and v ** 7 * M ** 26 > (44 * ONE) ** 7
              for M, v in scaled))


# ---------------------------------------------------------------- E
class Quad:
    """a + b sqrt d with rational a, b."""

    __slots__ = ("a", "b", "d")

    def __init__(self, a, b, d):
        self.a, self.b, self.d = Fr(a), Fr(b), d

    def __add__(self, o):
        return Quad(self.a + o.a, self.b + o.b, self.d)

    def __sub__(self, o):
        return Quad(self.a - o.a, self.b - o.b, self.d)

    def __mul__(self, o):
        return Quad(self.a * o.a + self.d * self.b * o.b, self.a * o.b + self.b * o.a, self.d)

    def __truediv__(self, o):
        n = o.a ** 2 - self.d * o.b ** 2
        return self * Quad(o.a / n, -o.b / n, self.d)

    def bar(self):
        return Quad(self.a, -self.b, self.d)

    def key(self):
        return self.a, self.b

    def sign(self):
        m = self.a.denominator * self.b.denominator
        return ring_sign(int(self.a * m), int(self.b * m), self.d)


def tau_of(T):
    return Quad(Fr(T.p, T.r), Fr(T.q, T.r), T.d)


def rho_of(T, ray):
    s, t = ray
    alpha = Quad(t, 0, T.d) - Quad(s, 0, T.d) * tau_of(T)
    return alpha / alpha.bar()


def companion(T, ray):
    """The ray whose alpha is proportional to sqrt(d) alpha; None if it has a negative coordinate."""
    s, t = ray
    s1 = Fr(-(T.r * t - s * T.p), T.q)
    t1 = s1 * Fr(T.p, T.r) - Fr(s * T.q * T.d, T.r)
    m = s1.denominator * t1.denominator
    x, y = int(s1 * m), int(t1 * m)
    n = gcd(x, y)
    x, y = x // n, y // n
    if x < 0 or (x == 0 and y < 0):
        x, y = -x, -y
    return (x, y) if y >= 0 else None


TARGETS = [
    ("sqrt5-2", Target(-2, 1, 5, 1), 0),
    ("(sqrt3-1)/2", Target(-1, 1, 3, 2), 1),
    ("(sqrt6-2)/2", Target(-2, 1, 6, 2), 1),
    ("(sqrt13-3)/2", Target(-3, 1, 13, 2), 0),
    ("(5+sqrt5)/20", Target(5, 1, 5, 20), 1),
    ("(sqrt7-1)/5", Target(-1, 1, 7, 5), 1),
]


def section_e():
    one = {d: Quad(1, 0, d) for d in (2, 3, 5, 6, 7, 13)}
    family = [("sqrt2-1", QUARTER, 0), ("2-sqrt3", SIXTH, -1)] + TARGETS
    signs, identity, involution, sums = [], True, True, True
    for name, T, _ in family:
        tau, unit = tau_of(T), one[T.d]
        D = tau.bar() - tau
        a = (Quad(0, 0, T.d) - D) / (unit + tau * tau)
        b = (unit + tau * tau.bar()) / (unit + tau * tau)
        signs.append((a * b).sign())
        for s, t in all_rays(12):
            rho = rho_of(T, (s, t))
            left = (Quad(t, 0, T.d) - Quad(s, 0, T.d) * tau) * (unit - b * rho)
            right = a * rho * (Quad(s, 0, T.d) + Quad(t, 0, T.d) * tau)
            identity &= left.key() == right.key() and (rho * rho.bar()).key() == (1, 0)
            star = companion(T, (s, t))
            if star:
                involution &= (rho_of(T, star) + rho).key() == (0, 0) and companion(T, star) == (s, t)
        for s in range(20, 400):
            t = (T.tau * s >> BITS) + s % 2
            star = companion(T, (s, t)) if gcd(s, t) == 1 else None
            if star:
                sums &= T.excess_sign([(s, t), star]) == signs[-1]
    check("E: (10) tan(u/2) = a rho/(1 - b rho) and rho rho' = 1, all rays of height <= 12, eight targets", identity)
    check("E: signs of ab for tau = sqrt2-1, 2-sqrt3 and the six targets of section F", signs,
          [0, -1] + [c for _, _, c in TARGETS])
    check("E: the companion ray has the opposite rho and is an involution, same rays", involution)
    check("E: (15) u(z) + u(z*) has the sign of ab, rays next to s tau with 20 <= s < 400, eight targets", sums)
    good, count = True, 0
    for name, T, _ in family:
        rays = [(s, t) for s, t in all_rays(9)]
        rho = {z: rho_of(T, z) for z in rays}
        seen = {}
        for pair in itertools.combinations_with_replacement(rays, 2):
            seen.setdefault((rho[pair[0]] + rho[pair[1]]).key(), []).append(pair)
            count += 1
        good &= all(len(v) == 1 for key, v in seen.items() if key != (0, 0))
        good &= all(companion(T, x) == y for x, y in seen.get((0, 0), []))
    check("E: rho1 + rho2 = rho3 + rho4 != 0 forces equal pairs, and a zero sum a companion pair: %d pairs" % count, good)
    for name, T, _ in family:                      # condition (3)
        good = ONE + T.cos - ((PI - T.theta) * T.sin >> BITS) > EPS
        if not good:
            break
    check("E: condition (3) holds for the eight targets", good)
    edge = []
    for tau in (Fr(42897, 100000), Fr(42898, 100000)):
        c, s = (1 - tau ** 2) / (1 + tau ** 2), 2 * tau / (1 + tau ** 2)
        theta = 2 * atan_unit(fx(tau))
        edge.append((ONE + fx(c) - ((PI - theta) * fx(s) >> BITS) > 0, theta * 180 * 100 // PI))
    check("E: condition (3) changes at theta0 = 46.44 degrees (sign, angle in hundredths, rounded down)",
          edge, [(True, 4643), (False, 4643)])


# ---------------------------------------------------------------- F
def predicted(T, last):
    """For every cap: the pair (z, z*) with least |rho| among those with both heights <= cap."""
    found = []
    for s in range(1, last + 1):
        t0 = T.tau * s >> BITS
        for t in range(max(0, t0 - 2), min(s, t0 + 3) + 1):
            if gcd(s, t) == 1:
                star = companion(T, (s, t))
                if star and max(star) <= last:
                    rho = ((t * ONE - s * T.tau) << BITS) // (t * ONE - s * T.conj)
                    found.append((max(s, *star), abs(rho), (s, t), star))
    found.sort()
    out, best, i = [None], None, 0
    for M in range(1, last + 1):
        while i < len(found) and found[i][0] <= M:
            if best is None or found[i][1] < best[1] - EPS:
                best = found[i]
            i += 1
        # A ray with t <= s that was not listed has |t - s tau| > 2, hence |rho| > 2/((1+|tau'|) M).
        # A ray with t > s has |rho| > (1-tau)/(1+|tau'|), which is larger for M >= 4 since tau < 1/2.
        sure = best is not None and best[1] * M * (ONE + abs(T.conj)) < 2 * ONE * ONE
        out.append(tuple(sorted([best[2], best[3]] * 2)) if sure else None)
    return out


def section_f():
    expect = {"sqrt5-2": (60000, 38, 18), "(sqrt3-1)/2": (60000, 14, 4), "(sqrt6-2)/2": (20000, 17, None),
              "(sqrt13-3)/2": (20000, 274, None), "(5+sqrt5)/20": (20000, 340, None),
              "(sqrt7-1)/5": (20000, None, None)}
    for name, T, _ in TARGETS:
        last, start, trace = expect[name]
        rows = list(optima(T, 4, last))
        guess = predicted(T, last)
        wrong = [M for M, top, rays in rows if rays != [guess[M]]]
        if start:
            check("F: tau = %s: (z,z,z*,z*) is the only optimum for every cap %d <= M <= %d, not for M = %d"
                  % (name, start, last, start - 1), max(wrong), start - 1)
        else:
            late = [M for M in wrong if M > 1354]
            check("F: tau = %s: caps 1354 < M <= %d at which (z,z,z*,z*) is not the optimum: first, last, number"
                  % (name, last), (max(M for M in wrong if M <= 1354), late[0], late[-1], len(late)),
                  (1354, 10041, 10119, 79))
            special = ((1753, 577), (6693, 2203), (9643, 3174), (10041, 3305))
            total = Quad(0, 0, 7)
            for z in special:
                total = total + rho_of(T, z)
            check("F: tau = %s: the optimum there is %s, and its rho do not cancel" % (name, special),
                  (rows[10040][2], rows[10118][2], total.sign() != 0, T.excess_sign(special)),
                  ([special], [special], True, 1))
            size = [(4 * T.cos - fx(sum(cosine(z) for z in c))) * 10041 ** 4 >> BITS for c in (special, guess[10041])]
            check("F: tau = %s: deficit * M^4 at M = 10041, for this choice and for (z,z,z*,z*), rounded down" % name,
                  (guess[10041], size), (((2470, 813),) * 2 + ((6535, 2151),) * 2, [8108, 17593]))
        if trace:
            found = [j for j in jumps(rows)]
            if name == "sqrt5-2":
                check("F: tau = sqrt5-2: jumps up to %d" % last, found,
                      [2, 3, 4, 5, 9, 21, 29, 33, 38, 123, 161, 521, 682, 2207, 2889, 9349, 12238, 39603, 51841])
                check("F: tau = sqrt5-2: maximum 4 cos theta0 cos(theta(z) - theta0), theta0 = arctan(1/2), at the jumps from 38 on",
                      all(rows[j - 1][1] == closed_form(guess[j][0]) for j in found if j >= 38))
            else:
                check("F: tau = (sqrt3-1)/2: jumps up to %d" % last, found,
                      [2, 3, 5, 11, 14, 19, 52, 71, 194, 265, 724, 989, 2702, 3691, 10084, 13775, 37634, 51409])
            tail = [j for j in found if j >= start and j != 33]
            step = 4 if trace == 18 else 2
            tail = [29] + tail if trace == 18 else tail
            tail = sorted(tail)
            check("F: tau = %s: from %d on the jumps form %d sequences with h'' = %d h' - h" % (name, tail[0], step, trace),
                  all(tail[i + 2 * step] == trace * tail[i + step] - tail[i] for i in range(len(tail) - 2 * step)))


def closed_form(z):
    """4 cos theta0 cos(theta(z) - theta0) for tan theta0 = 1/2, that is (8/5)(2 cos theta + sin theta)."""
    s, t = z
    return Fr(8, 5) * (2 * (s * s - t * t) + 2 * s * t) / (s * s + t * t)


# ---------------------------------------------------------------- G
def section_g():
    T = SIXTH                          # J is the number X of Section 9
    rows, good, unlike = [], True, True
    for J in (20, 40, 80, 160, 320):
        numbers = []
        for n in range(3, J + 1):
            m = -((n * T.conj) >> BITS) + 1        # m + n tau' in [1,2), beta = m + n tau
            if not ONE <= m * ONE + n * T.conj < 2 * ONE:
                m -= 1
            good &= ONE <= m * ONE + n * T.conj < 2 * ONE
            if gcd(m, n) == 1:
                r = ((m * ONE + n * T.tau) << BITS) // (m * ONE + n * T.conj)
                numbers.append((abs(r), m, n))
        pairs = sorted((x[0] + y[0], x, y) for x, y in itertools.combinations_with_replacement(numbers, 2))
        gap, one, two = min((b[0] - a[0], a, b) for a, b in zip(pairs, pairs[1:]))
        unlike &= gap > EPS and 2 * len(numbers) >= J
        rows.append((J, len(numbers), gap, one, two))
    check("G: tau = 2-sqrt3: integers m with 1 <= m + n tau' < 2 for 3 <= n <= 320", good)
    check("G: at least X/2 of them are coprime to n, and different pairs have different sums, X = 20, ..., 320", unlike)
    table = []
    for J, size, gap, one, two in rows:
        best = None
        for sign in (0, 1):
            plus, minus = (one, two) if sign else (two, one)
            for k in range(1, 60):                 # multiply by eta^-k with eta = 2 + sqrt3
                rays = []
                for _, m, n in plus[1:]:
                    rays.append(scale(m, n, k))
                for _, m, n in minus[1:]:
                    rays.append(companion(T, scale(m, n, k)))
                rays += [rays[0], companion(T, rays[0])]
                if None in rays:
                    continue
                total = sum(angle(z) for z in rays) - 6 * T.theta
                if abs(total) < ONE >> 4 and T.excess_sign(rays) >= 0:
                    M = max(max(z) for z in rays)
                    value = 6 * T.cos - fx(sum(cosine(z) for z in rays))
                    if best is None or M < best[0]:
                        best = (M, value)
                    break
        table.append((J, best))
    check("G: the construction gives admissible choices of six angles at these pairs (X, cap M)",
          [(J, M) for J, (M, v) in table], [(20, 2411), (40, 2411), (80, 125326), (160, 451246), (320, 451246)])
    check("G: deficit * M^(11/5) for these choices is below 0.056, 0.056, 0.0011, 0.00013, 0.00013",
          all((v * 100000) ** 5 * M ** 11 < (bound * ONE) ** 5
              for bound, (J, (M, v)) in zip((5600, 5600, 110, 13, 13), table)))


def scale(m, n, k):
    """The ray of eta^-k (m + n tau), tau = 2 - sqrt3, eta^-1 = 2 - sqrt3 = tau, tau^2 = 4 tau - 1."""
    for _ in range(k):
        m, n = -n, m + 4 * n
    s, t = -n, m
    if s < 0 or (s == 0 and t < 0):
        s, t = -s, -t
    return (s, t) if t >= 0 else None


def main():
    section_a()
    section_b()
    section_c()
    section_d(1500)
    section_e()
    section_f()
    section_g()
    print("%d checks, %d failures" % (CHECKS, FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
