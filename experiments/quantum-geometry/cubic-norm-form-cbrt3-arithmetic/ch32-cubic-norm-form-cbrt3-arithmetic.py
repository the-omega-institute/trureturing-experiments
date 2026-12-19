#!/usr/bin/env python3
"""Arithmetic of the norm form of Q(cbrt 3).

Nm(x, y, z) = x^3 + 3 y^3 + 9 z^3 - 9 x y z is the norm of x + y t + z t^2 with
t^3 = 3.  The program checks the following, in exact integer or rational
arithmetic unless stated otherwise.

  A. The data used in the proofs that Z[t] is the maximal order of Q(t), that
     its class number is one and that eps = 4 + 3 t + 2 t^2 is the fundamental
     unit.
  B. For every n <= 343: the solutions of Nm = n in nonnegative integers
     outside the cone 2x <= 3y, 2y <= 3z, 2z <= x are as many as the ideals of
     norm n given by the splitting law of primes.
  C. For every prime below 10^6: the splitting type against the two classes of
     binary quadratic forms of discriminant -243.
  D. The number of ideals of norm at most X for X <= 10^6.  Floating point
     enters only through the constant 2 pi log(eps) / sqrt(243).
  E. The prime race S(x) = sum over p <= x of (r(p) - 1) log p up to 10^8,
     r(p) the number of roots of x^3 = 3 modulo p.  The prime counts are
     exact; the sums of logarithms are floating point.
  F. The signature of the Hessian of Nm at integer points.
  G. The L-function L(s) = zeta_K(s) / zeta(s) in floating point: the theta
     inversion behind its functional equation, L(1) against the class number
     formula, and L(1/2).
  H. The identity -Hess log|Nm| (u, v) = Tr(u v / x^2) at integer points, the
     translation by which eps acts in the logarithmic coordinates (floating
     point), the signature of the Hessian of the determinant of n x n
     matrices for n = 2, 3, and the symmetry test of flatness for the
     determinant of 2 x 2 matrices.

The program needs about 130 MB of memory, most of it for the sieve of part E.
"""

import cmath
import math
from fractions import Fraction as Fr
from itertools import compress

EPS = (4, 3, 2)
EPS_INV = (-2, 0, 1)
ORBIT_LIMIT = 343
PRIME_LIMIT = 10 ** 6
COUNT_LIMIT = 10 ** 6
RACE_LIMIT = 10 ** 8
RACE_START = 1000


def nm(x, y, z):
    return x ** 3 + 3 * y ** 3 + 9 * z ** 3 - 9 * x * y * z


def mul(u, v):
    a, b, c = u
    d, e, f = v
    return (a * d + 3 * (b * f + c * e), a * e + b * d + 3 * c * f, a * f + b * e + c * d)


def primes_up_to(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytes(len(range(i * i, limit + 1, i)))
    return [i for i in range(limit + 1) if sieve[i]]


def prime_type(p):
    """Splitting of p in Z[t]: ramified, mixed (degrees 1 and 2), split or inert."""
    if p == 3:
        return "ramified"
    if p % 3 == 2:
        return "mixed"
    return "split" if pow(3, (p - 1) // 3, p) == 1 else "inert"


def local_count(kind, k):
    """Number of ideals of norm p^k."""
    if kind == "ramified":
        return 1
    if kind == "mixed":
        return k // 2 + 1
    if kind == "split":
        return (k + 1) * (k + 2) // 2
    return 1 if k % 3 == 0 else 0


def ideal_counts(limit):
    """a[n] = number of ideals of norm n, from the splitting law."""
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    kinds = {}
    a = [0] * (limit + 1)
    a[1] = 1
    for n in range(2, limit + 1):
        p = spf[n]
        m, k = n, 0
        while m % p == 0:
            m //= p
            k += 1
        kind = kinds.get(p)
        if kind is None:
            kind = kinds[p] = prime_type(p)
        a[n] = a[m] * local_count(kind, k)
    return a


def inertia(matrix):
    n = len(matrix)
    a = [[Fr(v) for v in row] for row in matrix]
    pos = neg = 0
    idx = list(range(n))
    while idx:
        p = next((i for i in idx if a[i][i] != 0), None)
        if p is None:
            pair = next(((i, j) for i in idx for j in idx if i < j and a[i][j] != 0), None)
            if pair is None:
                break
            i, j = pair
            for k in range(n):
                a[j][k] += a[i][k]
            for k in range(n):
                a[k][j] += a[k][i]
            continue
        d = a[p][p]
        pos += d > 0
        neg += d < 0
        for i in idx:
            if i == p:
                continue
            f = a[i][p] / d
            for k in range(n):
                a[i][k] -= f * a[p][k]
            for k in range(n):
                a[k][i] -= f * a[k][p]
        idx.remove(p)
    return pos, neg


# ---------------------------------------------------------------- part A

T_LO, T_HI = Fr(14422, 10000), Fr(14423, 10000)
EPS_LO = 4 + 3 * T_LO + 2 * T_LO ** 2
EPS_HI = 4 + 3 * T_HI + 2 * T_HI ** 2


def part_a():
    print("A. field data")
    assert T_LO ** 3 < 3 < T_HI ** 3
    # multiplicativity of the norm on a grid
    grid = [(a, b, c) for a in range(-3, 4) for b in range(-3, 4) for c in range(-3, 4)]
    for u in grid[::7]:
        for v in grid[::11]:
            assert nm(*mul(u, v)) == nm(*u) * nm(*v)
    # discriminant of x^3 + p x + q is -4 p^3 - 27 q^2
    disc = -4 * 0 ** 3 - 27 * (-3) ** 2
    assert disc == -243 == -(3 ** 5)
    print("   discriminant of x^3 - 3: %d = -3^5; x^3 - 3 is Eisenstein at 3" % disc)
    # Minkowski bound (3!/3^3)(4/pi) sqrt(243) lies in (4, 5):
    # its square is 192 / pi^2, and 3.14 < pi < 3.15
    assert Fr(192) / Fr(315, 100) ** 2 > 16 and Fr(192) / Fr(314, 100) ** 2 < 25
    minkowski = 6 / 27 * 4 / math.pi * math.sqrt(243)
    print("   Minkowski bound %.4f: ideals of norm at most 4 decide the class group" % minkowski)
    roots2 = [x for x in range(2) if (x ** 3 - 3) % 2 == 0]
    assert roots2 == [1]
    assert nm(-1, 1, 0) == 2 and nm(0, 1, 0) == 3
    print("   Nm(t - 1) = 2, Nm(t) = 3: the primes above 2 and 3 are principal")
    assert nm(*EPS) == 1 and mul(EPS, EPS_INV) == (1, 0, 0)
    # A unit eta with 1 < eta < eps has norm 1 and complex absolute value below 1,
    # so 3|x|, 3 t |y|, 3 t^2 |z| < eps + 2.  The sign of the real embedding of an
    # element is the sign of its norm, which decides 1 < eta < eps exactly.
    bx = math.ceil((EPS_HI + 2) / 3) - 1
    by = math.ceil((EPS_HI + 2) / (3 * T_LO)) - 1
    bz = math.ceil((EPS_HI + 2) / (3 * T_LO ** 2)) - 1
    assert (bx, by, bz) == (4, 3, 2)
    units = [(x, y, z)
             for x in range(-bx, bx + 1) for y in range(-by, by + 1) for z in range(-bz, bz + 1)
             if nm(x, y, z) == 1]
    between = [u for u in units
               if nm(u[0] - 1, u[1], u[2]) > 0 and nm(u[0] - EPS[0], u[1] - EPS[1], u[2] - EPS[2]) < 0]
    assert sorted(units) == [(-2, 0, 1), (1, 0, 0), (4, 3, 2)] and between == []
    t = 3 ** (1 / 3)
    eps = 4 + 3 * t + 2 * t * t
    assert float(EPS_LO) < eps < float(EPS_HI)
    print("   eps = 4 + 3 t + 2 t^2 = 1/(t^2 - 2) = %.6f, Nm(eps) = 1, log eps = %.6f"
          % (eps, math.log(eps)))
    print("   units of norm 1 with |x| <= %d, |y| <= %d, |z| <= %d: %s; none lies strictly between 1 and eps"
          % (bx, by, bz, sorted(units)))
    return eps


# ---------------------------------------------------------------- part B

def reduced(x, y, z):
    """x, y, z >= 0 and (x, y, z) / eps has a negative coordinate."""
    return min(x, y, z) >= 0 and not (2 * x <= 3 * y and 2 * y <= 3 * z and 2 * z <= x)


def part_b():
    print("B. reduced solutions of Nm = n, n <= %d" % ORBIT_LIMIT)
    assert mul((1, 0, 0), EPS_INV) == (-2, 0, 1) and mul((0, 1, 0), EPS_INV) == (3, -2, 0)
    assert mul((0, 0, 1), EPS_INV) == (0, 3, -2)
    # a reduced solution has x + y t + z t^2 < (C^2 n)^(1/3) with C = 2 (t^2 + 2) eps
    c_hi = 2 * (T_HI ** 2 + 2) * EPS_HI
    bound = 1
    while bound ** 3 < c_hi ** 2 * ORBIT_LIMIT:
        bound += 1
    found = {}
    points = 0
    for x in range(bound + 1):
        ymax = math.floor((bound - x) / T_LO)
        for y in range(ymax + 1):
            zmax = math.floor((bound - x - y * T_LO) / T_LO ** 2)
            for z in range(zmax + 1):
                points += 1
                if not reduced(x, y, z):
                    continue
                n = nm(x, y, z)
                if 1 <= n <= ORBIT_LIMIT:
                    found.setdefault(n, []).append((x, y, z))
    a = ideal_counts(ORBIT_LIMIT)
    for n in range(1, ORBIT_LIMIT + 1):
        assert len(found.get(n, [])) == a[n], (n, found.get(n), a[n])
    represented = [n for n in range(1, ORBIT_LIMIT + 1) if a[n]]
    print("   C < %.3f; search region x + y t + z t^2 < %d with %d points; reduced solutions: %d"
          % (float(c_hi), bound, points, sum(len(v) for v in found.values())))
    print("   the number of reduced solutions equals the number of ideals for every n")
    print("   represented n <= %d: %d; largest number of reduced solutions: %d at n = %s"
          % (ORBIT_LIMIT, len(represented), max(a),
             [n for n in range(1, ORBIT_LIMIT + 1) if a[n] == max(a)]))
    assert len(represented) == 204 and sum(a) == 350 and max(a) == 6
    missing = [n for n in range(1, 61) if not a[n]]
    print("   n <= 60 without solution:", missing)
    assert missing == [7, 13, 14, 19, 21, 26, 28, 31, 35, 37, 38, 39, 42, 43, 49, 52, 56, 57]
    print("   reduced solutions for the primes below 100:")
    table = {}
    for p in primes_up_to(100):
        if a[p]:
            table[p] = sorted(found[p])
            print("      %2d  %-8s %s" % (p, prime_type(p), " ".join(str(s) for s in table[p])))
    assert sorted(table) == [2, 3, 5, 11, 17, 23, 29, 41, 47, 53, 59, 61, 67, 71, 73, 83, 89]
    assert table[2] == [(2, 1, 1)] and table[3] == [(0, 1, 0)] and table[23] == [(8, 5, 4)]
    assert table[61] == [(1, 2, 2), (10, 8, 5), (13, 8, 6)]
    assert table[67] == [(4, 1, 0), (4, 1, 2), (4, 4, 3)]
    assert table[73] == [(1, 0, 2), (4, 0, 1), (10, 6, 5)]
    assert sum(len(v) for v in found.values()) == 350 and points == 207931 and bound == 153


# ---------------------------------------------------------------- part C

def form_values(a, b, c, limit):
    """Marks the integers up to limit represented by a u^2 + b u v + c v^2."""
    disc = b * b - 4 * a * c
    assert disc < 0
    marks = bytearray(limit + 1)
    vmax = math.isqrt(4 * a * limit // -disc)
    for v in range(-vmax, vmax + 1):
        rest = 4 * a * limit + disc * v * v
        if rest < 0:
            continue
        s = math.isqrt(rest)
        lo = -((s + b * v) // (2 * a)) - 1
        hi = (s - b * v) // (2 * a) + 1
        for u in range(lo, hi + 1):
            q = a * u * u + b * u * v + c * v * v
            if 0 <= q <= limit:
                marks[q] = 1
    return marks


def part_c():
    print("C. splitting law against the forms of discriminant -243, primes below %d" % PRIME_LIMIT)
    principal = form_values(1, 1, 61, PRIME_LIMIT)
    other = form_values(7, 3, 9, PRIME_LIMIT)
    counts = {"ramified": 0, "mixed": 0, "split": 0, "inert": 0}
    for p in primes_up_to(PRIME_LIMIT):
        kind = prime_type(p)
        counts[kind] += 1
        expected = {"split": (1, 0), "inert": (0, 1)}.get(kind, (0, 0))
        assert (principal[p], other[p]) == expected, (p, kind)
        if p < 2000:
            roots = sum(1 for x in range(p) if (x ** 3 - 3) % p == 0)
            assert roots == {"ramified": 1, "mixed": 1, "split": 3, "inert": 0}[kind]
    print("   split  <=> p = u^2 + u v + 61 v^2;  inert <=> p = 7 u^2 + 3 u v + 9 v^2;  no exception")
    print("   counts:", counts)
    assert counts == {"ramified": 1, "mixed": 39266, "split": 13044, "inert": 26187}
    inert = [p for p in primes_up_to(200) if prime_type(p) == "inert"]
    print("   inert primes below 200:", inert)
    assert inert == [7, 13, 19, 31, 37, 43, 79, 97, 109, 127, 139, 157, 163, 181, 199]


# ---------------------------------------------------------------- part D

def part_d(eps):
    print("D. number of ideals of norm at most X")
    a = ideal_counts(COUNT_LIMIT)
    rho = 2 * math.pi * math.log(eps) / math.sqrt(243)
    print("   residue rho = 2 pi log(eps) / sqrt(243) = %.6f" % rho)
    marks = {64: 66, 1000: 1013, 10 ** 4: 10192, 10 ** 5: 101821, 10 ** 6: 1017744}
    total = 0
    worst = 0.0
    worst_at = 0
    for n in range(1, COUNT_LIMIT + 1):
        total += a[n]
        scaled = (total - rho * n) / n ** (1 / 3)
        if n >= 1000 and abs(scaled) > worst:
            worst, worst_at = abs(scaled), n
        if n in marks:
            print("   X = %-8d ideals = %-8d ideals/X = %.6f   (ideals - rho X)/X^(1/3) = %+.3f"
                  % (n, total, total / n, scaled))
            assert total == marks[n], (n, total)
    print("   max of |ideals - rho X| / X^(1/3) for 10^3 <= X <= 10^6: %.3f at X = %d"
          % (worst, worst_at))
    assert abs(rho - 1.017615) < 1e-6 and worst_at == 34947 and abs(worst - 2.9845) < 1e-3


# ---------------------------------------------------------------- part E

def part_e():
    print("E. prime race for x^3 = 3: S(x) = sum over p <= x of (r(p) - 1) log p")
    half = (RACE_LIMIT - 1) // 2
    sieve = bytearray(b"\x01") * (half + 1)
    sieve[0] = 0
    i = 1
    while (2 * i + 1) ** 2 <= RACE_LIMIT:
        if sieve[i]:
            p = 2 * i + 1
            start = (p * p - 1) // 2
            sieve[start::p] = bytes(len(range(start, half + 1, p)))
        i += 1
    checkpoints = sorted(c for k in range(3, 9) for c in (10 ** k, 3 * 10 ** k) if c <= RACE_LIMIT)
    rows = []
    s = 0.0
    split = inert = 0
    mixed = 1                       # the prime 2
    integral = 0.0
    low, high = float("inf"), float("-inf")
    prev = None
    ci = 0
    for p in compress(range(3, 2 * half + 2, 2), memoryview(sieve)[1:]):
        while ci < len(checkpoints) and checkpoints[ci] < p:
            rows.append((checkpoints[ci], s / math.sqrt(checkpoints[ci]), split, inert, mixed))
            ci += 1
        if prev is not None and p > RACE_START:
            left = max(prev, RACE_START)
            integral += s * 2 * (left ** -0.5 - p ** -0.5)
            for value in (s / math.sqrt(left), s / math.sqrt(p)):
                low = min(low, value)
                high = max(high, value)
        if p % 3 == 1:
            if pow(3, (p - 1) // 3, p) == 1:
                s += 2 * math.log(p)
                split += 1
            else:
                s -= math.log(p)
                inert += 1
        elif p != 3:
            mixed += 1
        prev = p
    while ci < len(checkpoints):
        rows.append((checkpoints[ci], s / math.sqrt(checkpoints[ci]), split, inert, mixed))
        ci += 1
    integral += s * 2 * (prev ** -0.5 - RACE_LIMIT ** -0.5)
    mean = integral / math.log(RACE_LIMIT / RACE_START)
    expected = {
        10 ** 3: (0.2165, 26, 54, 87), 3 * 10 ** 3: (-1.6804, 64, 143, 222),
        10 ** 4: (-2.9932, 191, 420, 617), 3 * 10 ** 4: (2.2409, 547, 1063, 1634),
        10 ** 5: (-1.0236, 1582, 3202, 4807), 3 * 10 ** 5: (-0.4839, 4312, 8658, 13026),
        10 ** 6: (-1.1289, 13044, 26187, 39266), 3 * 10 ** 6: (-0.4903, 36084, 72255, 108476),
        10 ** 7: (-0.3855, 110695, 221499, 332384), 3 * 10 ** 7: (-2.2737, 309318, 619421, 929119),
        10 ** 8: (-1.0694, 959949, 1920568, 2880937),
    }
    for x, value, n_split, n_inert, n_mixed in rows:
        print("   x = %-10d S/sqrt(x) = %+8.4f   split %8d   inert %8d   p = 2 mod 3 %8d   2 split - inert = %+d"
              % (x, value, n_split, n_inert, n_mixed, 2 * n_split - n_inert))
        want = expected[x]
        assert (n_split, n_inert, n_mixed) == want[1:], (x, n_split, n_inert, n_mixed)
        assert abs(value - want[0]) < 2e-3, (x, value)
    print("   logarithmic mean of S/sqrt(x) on [10^3, 10^8]: %+.4f; minimum %+.4f; maximum %+.4f"
          % (mean, low, high))
    assert abs(mean + 1.0735) < 2e-3 and abs(low + 4.6319) < 2e-3 and abs(high - 2.2414) < 2e-3


# ---------------------------------------------------------------- part F

def part_f():
    print("F. signature of the Hessian of Nm")
    seen = {1: 0, -1: 0}
    for x in range(-4, 5):
        for y in range(-4, 5):
            for z in range(-4, 5):
                n = nm(x, y, z)
                if n == 0:
                    continue
                hessian = [[6 * x, -9 * z, -9 * y], [-9 * z, 18 * y, -9 * x], [-9 * y, -9 * x, 54 * z]]
                want = (2, 1) if n > 0 else (1, 2)
                assert inertia(hessian) == want, (x, y, z)
                seen[1 if n > 0 else -1] += 1
    print("   (2, 1) at %d integer points with Nm > 0 and (1, 2) at %d points with Nm < 0"
          % (seen[1], seen[-1]))
    assert seen[1] == seen[-1] == 364


# ---------------------------------------------------------------- part G

def l_local(kind, k):
    """Coefficient of p^(-k s) in the Euler factor of zeta_K / zeta."""
    if kind == "ramified":
        return 1 if k == 0 else 0
    if kind == "mixed":
        return 1 if k % 2 == 0 else 0
    if kind == "split":
        return k + 1
    return (1, -1, 0)[k % 3]


def l_coefficients(limit):
    b = [0] * (limit + 1)
    b[1] = 1
    for n in range(2, limit + 1):
        p = 2
        while n % p:
            p += 1
        m, k = n, 0
        while m % p == 0:
            m //= p
            k += 1
        b[n] = b[m] * l_local(prime_type(p), k)
    return b


def exp_integral(x):
    """E_1(x) for x > 0: power series below 1, continued fraction above."""
    if x < 1:
        total = -0.5772156649015329 - math.log(x)
        term = 1.0
        for k in range(1, 60):
            term *= -x / k
            total -= term / k
        return total
    f = 0.0
    for k in range(200, 0, -1):
        f = k / (1 + k / (x + f))
    return math.exp(-x) / (x + f)


def part_g(eps):
    print("G. L(s) = zeta_K(s) / zeta(s), completed by (sqrt(243) / 2 pi)^s Gamma(s)")
    limit = 400
    b = l_coefficients(limit)
    a = ideal_counts(limit)
    for n in range(1, limit + 1):
        assert sum(b[d] for d in range(1, n + 1) if n % d == 0) == a[n]
    c = 2 * math.pi / math.sqrt(243)
    # Terms beyond the limit, with |b(n)| <= n: the weights of the two L-values
    # are at most 2 exp(-c n); those of the theta sums, where t and 1/t are at
    # least 1/2, are at most exp(-c n / 2).
    assert 2 * sum(n * math.exp(-c * n) for n in range(limit + 1, 6 * limit)) < 1e-60
    assert sum(n * math.exp(-c * n / 2) for n in range(limit + 1, 6 * limit)) < 1e-30
    worst = 0.0
    for t in (0.6, 1.0, 1.3, 2.0):
        theta = sum(b[n] * math.exp(-c * n * t) for n in range(1, limit + 1))
        dual = sum(b[n] * math.exp(-c * n / t) for n in range(1, limit + 1))
        worst = max(worst, abs(dual / (t * theta) - 1))
    print("   theta(1/t) = t theta(t) for theta(t) = sum b(n) exp(-2 pi n t / sqrt(243)):"
          " largest relative defect %.1e at t = 0.6, 1, 1.3, 2" % worst)
    assert worst < 1e-12
    at_one = sum(b[n] * (math.exp(-c * n) / n + c * exp_integral(c * n)) for n in range(1, limit + 1))
    rho = 2 * math.pi * math.log(eps) / math.sqrt(243)
    print("   L(1) = %.13f, 2 pi log(eps) / sqrt(243) = %.13f" % (at_one, rho))
    assert abs(at_one - rho) < 1e-12
    at_half = 2 * sum(b[n] / math.sqrt(n) * math.erfc(math.sqrt(c * n)) for n in range(1, limit + 1))
    print("   L(1/2) = %.10f" % at_half)
    assert abs(at_half - 0.7972813154) < 1e-9


# ---------------------------------------------------------------- part H

def adjoint(x, y, z):
    """The element a with (x + y t + z t^2) a = Nm(x, y, z)."""
    return (x * x - 3 * y * z, 3 * z * z - x * y, y * y - x * z)


def matrix_e2_signature(n):
    """Inertia of e2(u, v) = (tr u tr v - tr uv) / 2 on the n x n matrices, in the basis E_ab."""
    units = [(a, b) for a in range(n) for b in range(n)]
    gram = [[Fr(int(a == b and c == d) - int(b == c and d == a), 2) for c, d in units] for a, b in units]
    return inertia(gram)


def inverse_matrix(matrix):
    n = len(matrix)
    a = [[Fr(v) for v in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(matrix)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[pivot] = a[pivot], a[c]
        d = a[c][c]
        a[c] = [v / d for v in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [v - f * w for v, w in zip(a[r], a[c])]
    return [row[n:] for row in a]


def quadratic_asymmetry(h, x):
    """For N = x^T h x / 2 and g = -Hess log|N|: the pairs (i < j, r < c) at which T_i g^-1 T_j is not symmetric.

    T_i is the derivative of g in the direction i.  Returns (asymmetric pairs, all pairs).
    """
    n = len(x)
    rng = range(n)
    grad = [sum(h[i][k] * x[k] for k in rng) for i in rng]
    value = sum(grad[i] * x[i] for i in rng) / Fr(2)
    g = [[grad[i] * grad[j] / value ** 2 - h[i][j] / value for j in rng] for i in rng]
    t = [[[(h[r][i] * grad[c] + grad[r] * h[c][i] + grad[i] * h[r][c]) / value ** 2
           - 2 * grad[i] * grad[r] * grad[c] / value ** 3 for c in rng] for r in rng] for i in rng]
    g_inv = inverse_matrix(g)
    count = total = 0
    for i in rng:
        left = [[sum(t[i][r][k] * g_inv[k][c] for k in rng) for c in rng] for r in rng]
        for j in range(i + 1, n):
            prod = [[sum(left[r][k] * t[j][k][c] for k in rng) for c in rng] for r in rng]
            for r in rng:
                for c in range(r + 1, n):
                    total += 1
                    count += prod[r][c] != prod[c][r]
    return count, total


def part_h(eps):
    print("H. trace form, logarithmic coordinates and matrix algebras")
    powers = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    checked = 0
    for x in range(-3, 4):
        for y in range(-3, 4):
            for z in range(-3, 4):
                n = nm(x, y, z)
                if n == 0:
                    continue
                a = adjoint(x, y, z)
                assert mul((x, y, z), a) == (n, 0, 0)
                a2 = mul(a, a)
                gradient = (3 * x * x - 9 * y * z, 9 * y * y - 9 * x * z, 27 * z * z - 9 * x * y)
                hessian = [[6 * x, -9 * z, -9 * y], [-9 * z, 18 * y, -9 * x], [-9 * y, -9 * x, 54 * z]]
                for i in range(3):
                    for j in range(3):
                        trace = 3 * mul(a2, mul(powers[i], powers[j]))[0]
                        assert trace == gradient[i] * gradient[j] - n * hessian[i][j]
                checked += 1
    print("   Nm^2 * (-Hess log|Nm|)(t^i, t^j) = Tr(adj(x)^2 t^(i+j)) at %d integer points" % checked)
    assert checked == 342
    t = 3 ** (1 / 3)
    w = cmath.exp(2j * math.pi / 3)
    conjugate = 4 + 3 * w * t + 2 * w * w * t * t
    vector = (math.log(eps), math.log(abs(conjugate)), cmath.phase(conjugate))
    print("   eps acts on (log|a_1|, log|a_2|, arg a_2) as the translation by (%.6f, %.6f, %.6f)" % vector)
    assert abs(vector[0] + 2 * vector[1]) < 1e-12
    assert abs(vector[1] + 1.262340702) < 1e-8 and abs(vector[2] - 2.606662141) < 1e-8
    for n in (2, 3):
        signature = matrix_e2_signature(n)
        print("   Hessian of det at 1 on %d x %d matrices: signature %s" % (n, n, signature))
        assert signature == (n * (n - 1) // 2 + 1, n * (n + 1) // 2 - 1)
    det2 = [[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]]
    curved = quadratic_asymmetry(det2, [Fr(1), Fr(2), Fr(3), Fr(5)])
    flat = quadratic_asymmetry([[0, 1], [1, 0]], [Fr(2), Fr(3)])
    print("   symmetry test: det of 2 x 2 matrices at (1, 2, 3, 5) fails at %d of %d pairs; x y at (2, 3) fails at %d of %d"
          % (curved + flat))
    assert curved == (30, 36) and flat == (0, 1)


def main():
    eps = part_a()
    part_b()
    part_c()
    part_d(eps)
    part_e()
    part_f()
    part_g(eps)
    part_h(eps)
    print("all checks passed")


if __name__ == "__main__":
    main()
