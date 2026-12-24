#!/usr/bin/env python3
"""Finite checks for the theorem on station loops that close under repetition
(section 38.8 of Geometric Intuition for Quantum Computing).

N >= 3 qubit states sit on the Bloch sphere at height t, -1 < t < 1, and at the
azimuths 2 pi k/N.  P_N(t) is the cyclic product of the N successive overlaps
and U_N(t) = P_N(t)/|P_N(t)| its phase.  The loop closes under repetition if
U_N(t) is a root of unity.  The note station-loop-closing-heights.md determines
all closing heights: they are tan(r pi)/tan(pi/N) with r rational, |r| < 1/N,
and the only rational ones are 0 and, for N = 3, +1/3 and -1/3.

Three kinds of arithmetic are used.
  exact    polynomials in a root of unity modulo a cyclotomic polynomial, with
           integer coefficients or with coefficients modulo the prime 2^31 - 1
           (a rank modulo a prime is a lower bound for the rational rank);
  modular  orders of elements of prime fields F_P with P = 1 mod N, which show
           that a number is not a root of unity when two primes disagree;
  decimal  60-digit decimal numbers, compared with tolerance 1e-45.
Ordinary floating point numbers only search for the closing height nearest to
theta* and select and label the random sample, which has a fixed seed.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/station-loop-closing-heights.py
"""
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
from math import comb, cos, gcd, lcm, pi, tan

getcontext().prec = 60
EPS = Decimal(10) ** -45
CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


@lru_cache(maxsize=None)
def factorization(n):
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def totient(n):
    for p in factorization(n):
        n -= n // p
    return n


# ---------------------------------------------------------------------------
# Decimal trigonometry
# ---------------------------------------------------------------------------

def atan_series(x):
    total, power, k = Decimal(0), x, 0
    while abs(power) > Decimal(10) ** -65:
        total += (power if k % 2 == 0 else -power) / (2 * k + 1)
        power *= x * x
        k += 1
    return total


PI = 16 * atan_series(Decimal(1) / 5) - 4 * atan_series(Decimal(1) / 239)


def datan(x):
    x = Decimal(x)
    for _ in range(4):
        x = x / (1 + (1 + x * x).sqrt())
    return 16 * atan_series(x)


def cos_sin(x):
    x = Decimal(x) / 8
    c, s, term, k = Decimal(0), Decimal(0), Decimal(1), 0
    while abs(term) > Decimal(10) ** -65 or k < 2:
        if k % 2 == 0:
            c += term if k % 4 == 0 else -term
        else:
            s += term if k % 4 == 1 else -term
        k += 1
        term = term * x / k
    for _ in range(3):
        c, s = c * c - s * s, 2 * c * s
    return c, s


def dtan(x):
    c, s = cos_sin(x)
    return s / c


def cmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def cpow(u, n):
    out = (Decimal(1), Decimal(0))
    while n:
        if n & 1:
            out = cmul(out, u)
        u = cmul(u, u)
        n >>= 1
    return out


def dist(u, v):
    return max(abs(u[0] - v[0]), abs(u[1] - v[1]))


def step_overlap(N, t):
    """w = (1+t)/2 + (1-t)/2 exp(2 pi i/N)."""
    c, s = cos_sin(2 * PI / N)
    return ((1 + t) / 2 + (1 - t) / 2 * c, (1 - t) / 2 * s)


def loop_phase(N, t):
    P = cpow(step_overlap(N, t), N)
    size = (P[0] * P[0] + P[1] * P[1]).sqrt()
    return (P[0] / size, P[1] / size)


def lift(N, t):
    """The angle pi - N arctan(t tan(pi/N)) in (0, 2 pi)."""
    return PI - N * datan(t * dtan(PI / N))


def fixed_point():
    x = Decimal("0.739")
    for _ in range(8):
        c, s = cos_sin(x)
        x -= (c - x) / (-s - 1)
    return x


THETA = fixed_point()


# ---------------------------------------------------------------------------
# Exact cyclotomic arithmetic: lists of coefficients modulo x^m - 1, reduced
# modulo the cyclotomic polynomial only for comparisons.
# ---------------------------------------------------------------------------

def divide(a, b):
    a, q = list(a), [0] * max(1, len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1]
        q[k] = c
        if c:
            for i, x in enumerate(b):
                a[k + i] -= c * x
    return q, a[:len(b) - 1]


@lru_cache(maxsize=None)
def cyclotomic(n):
    p = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            p, _ = divide(p, cyclotomic(d))
    return tuple(p)


def shifted(v, k, c):
    """c x^k v modulo x^m - 1."""
    m = len(v)
    return [c * v[(i - k) % m] for i in range(m)]


def added(u, v):
    return [a + b for a, b in zip(u, v)]


def projection_trace(N, p, q):
    """(2 q^2)^N Tr(Pi_0 Pi_1 ... Pi_{N-1}) for the height t = p/q.  The matrices
    are conjugated by diag(1, sqrt(1 - t^2)), which makes them rational."""
    zero, one = [0] * N, [1] + [0] * (N - 1)
    A = [[one, zero], [zero, one]]
    for k in range(N):
        B = (((0, q * q + p * q), (-k, q * q - p * p)), ((k, q * q), (0, q * q - p * q)))
        A = [[added(shifted(A[i][0], *B[0][j]), shifted(A[i][1], *B[1][j])) for j in (0, 1)]
             for i in (0, 1)]
    return added(A[0][0], A[1][1])


def overlap_power(N, p, q, scale):
    """scale (2q)^N w^N, expanded by the binomial theorem."""
    v = [0] * N
    for k in range(N + 1):
        v[k % N] += scale * comb(N, k) * (q + p) ** (N - k) * (q - p) ** k
    return v


def same_number(u, v, N):
    return not any(divide([a - b for a, b in zip(u, v)], cyclotomic(N))[1])


def loop_checks():
    heights = [(p, q) for q in range(1, 8) for p in range(-q + 1, q) if gcd(p, q) == 1]
    bad = [(N, p, q) for N in range(3, 25) for p, q in heights
           if not same_number(projection_trace(N, p, q), overlap_power(N, p, q, q ** N), N)]
    check("Lemma 1: Tr(Pi_0 ... Pi_{N-1}) = w^N exactly, N = 3..24 and all %d heights with denominator <= 7"
          % len(heights), bad, [])
    check("excluded cases: P_N = 1 at t = +1 and t = -1 for N = 3..24, and P_2 = t^2",
          ([N for N in range(3, 25) for p in (1, -1)
            if not same_number(projection_trace(N, p, 1), [2 ** N] + [0] * (N - 1), N)],
           [(p, q) for p, q in heights
            if not same_number(projection_trace(2, p, q), [4 * q * q * p * p, 0], 2)]), ([], []))
    grid = [Decimal(k) / 19 for k in range(-18, 19)] + [THETA, 2 * THETA * THETA - 1]
    worst = Decimal(0)
    inside = True
    for N in range(3, 31):
        for t in grid:
            c2, s2 = ((1 + t) / 2).sqrt(), ((1 - t) / 2).sqrt()       # cos(theta/2), sin(theta/2)
            turns = [cos_sin(2 * PI * k / N) for k in range(N)]
            P = (Decimal(1), Decimal(0))
            for k in range(N):
                a, b = turns[k], turns[(k + 1) % N]
                P = cmul(P, (c2 * c2 + s2 * s2 * (a[0] * b[0] + a[1] * b[1]),
                             s2 * s2 * (a[0] * b[1] - a[1] * b[0])))
            size = (P[0] * P[0] + P[1] * P[1]).sqrt()
            worst = max(worst, dist((P[0] / size, P[1] / size), cos_sin(lift(N, t))))
            w = step_overlap(N, t)
            inside &= w[1] > 0 and size < 1 and 0 < lift(N, t) < 2 * PI
    check("Theorem 2: phase of the product of spinor overlaps = exp(i(pi - N arctan(t tan(pi/N)))), "
          "N = 3..30, %d heights, decimal" % len(grid), worst < EPS, True)
    check("Lemma 1 and Theorem 2: Im w > 0, |P_N| < 1 and the angle lies in (0, 2 pi), same cases", inside, True)


def order_checks():
    bad = total = 0
    for N in range(3, 21):
        base = dtan(PI / N)
        for q in range(2, 25):
            for p in range(1, q):
                if gcd(p, q) == 1:
                    t = dtan(PI * (q - 2 * p) / (q * N)) / base
                    total += 1
                    bad += not (-1 < t < 1 and dist(loop_phase(N, t), cos_sin(2 * PI * p / q)) < EPS)
    check("Theorem 3: at t = tan((q-2p) pi/(qN))/tan(pi/N) the phase is exp(2 pi i p/q), "
          "N = 3..20, q = 2..24, %d heights, decimal" % total, bad, 0)
    bad = 0
    for N in range(3, 201):
        c, _ = cos_sin(PI / N)
        tau = c / (1 + c)
        bad += abs(tau - dtan(PI / (2 * N)) / dtan(PI / N)) > EPS
        for t, u in ((Decimal(0), (-1, 0)), (tau, (0, 1)), (-tau, (0, -1))):
            bad += dist(loop_phase(N, t), u) > EPS
    check("Theorem 5: U_N(0) = -1, U_N(tau_N) = i, U_N(-tau_N) = -i and "
          "tau_N = tan(pi/2N)/tan(pi/N), N = 3..200, decimal", bad, 0)
    best = min((abs(dt - float(THETA)), a, b) for b in range(1, 400) for a in range(1, (b - 1) // 12 + 1)
               if gcd(a, b) == 1 for dt in [tan(pi * a / b) / tan(pi / 12)])
    gap = abs(dtan(PI * 15 / 241) / dtan(PI / 12) - THETA)
    check("remark after Theorem 8: nearest closing height to theta* for N = 12 and denominators of r "
          "below 400 is r = 15/241, at distance 0.000106", (best[1:], "%.6f" % gap), ((15, 241), "0.000106"))


# ---------------------------------------------------------------------------
# Theorem 4: the field generated by a closing height
# ---------------------------------------------------------------------------

PRIME = 2 ** 31 - 1


def ring_mul(u, v, phi):
    d = len(phi) - 1
    w = [0] * (2 * d - 1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                w[i + j] += a * b
    for k in range(2 * d - 2, d - 1, -1):
        c = w[k] % PRIME
        if c:
            for i, x in enumerate(phi):
                w[k - d + i] -= c * x
    return [x % PRIME for x in w[:d]]


def reduced(v, phi):
    d = len(phi) - 1
    r = divide(v, phi)[1] if len(v) > d else list(v) + [0] * (d - len(v))
    return [x % PRIME for x in r]


def rank(rows):
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = pow(rows[r][c], -1, PRIME)
        rows[r] = [x * inv % PRIME for x in rows[r]]
        for i in range(r + 1, len(rows)):
            f = rows[i][c]
            if f:
                rows[i] = [(x - f * y) % PRIME for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def height_in_field(N, a, b):
    """t = tan(a pi/b)/tan(pi/N) as an element of Z[1/(2bN)][x]/Phi_L, reduced
    modulo PRIME, with L = lcm(b, N) and x = exp(2 pi i/L).  It uses
    t = (zeta-1)(omega+1)/((zeta+1)(omega-1)) and, for z^n = 1 and z != 1,
    1/(z-1) = (1/n) sum_k k z^k."""
    L = lcm(b, N)
    phi = cyclotomic(L)
    zeta, omega = a * (L // b) % L, L // N

    def element(terms):
        v = [0] * L
        for e, c in terms:
            v[e % L] += c
        return reduced(v, phi)

    inverse_omega = element([(omega * k, k * pow(N, -1, PRIME)) for k in range(N)])
    # 1/(zeta+1) = -1/(z-1) with z = -zeta, z^(2b) = 1
    inverse_zeta = element([(zeta * k, (1 if k % 2 else -1) * k * pow(2 * b, -1, PRIME)) for k in range(2 * b)])
    t = ring_mul(element([(zeta, 1), (0, -1)]), element([(omega, 1), (0, 1)]), phi)
    t = ring_mul(ring_mul(t, inverse_omega, phi), inverse_zeta, phi)
    # confirm t (zeta+1)(omega-1) = (zeta-1)(omega+1)
    left = ring_mul(ring_mul(t, element([(zeta, 1), (0, 1)]), phi), element([(omega, 1), (0, -1)]), phi)
    right = ring_mul(element([(zeta, 1), (0, -1)]), element([(omega, 1), (0, 1)]), phi)
    return t, element([(omega, 1)]), phi, left == right


def field_checks():
    bad, total, inside = [], 0, {}
    for N in range(3, 14):
        for b in range(1, 61):
            L = lcm(b, N)
            d, e = totient(L), totient(N)
            if d > 24:
                continue
            for a in range(0, (b - 1) // N + 1):
                if gcd(a, b) != 1 or a * N >= b:
                    continue
                t, omega, phi, ok = height_in_field(N, a, b)
                one = [1] + [0] * (d - 1)
                rows, power = [], one
                basis = [one]
                for _ in range(e - 1):
                    basis.append(ring_mul(basis[-1], omega, phi))
                for _ in range(d // e):
                    rows += [ring_mul(x, power, phi) for x in basis]
                    power = ring_mul(power, t, phi)
                total += 1
                if not ok or rank(rows) != d:
                    bad.append((N, a, b))
                if rank(basis + [t]) == e:
                    inside.setdefault(N, []).append((a, b))
    check("Theorem 4: zeta_N^i t^j with i < phi(N), j < phi(L)/phi(N) are phi(L) independent elements, "
          "%d heights with N = 3..13, b <= 60, phi(L) <= 24" % total, bad, [])
    check("Theorem 5 by linear algebra: heights t >= 0 of this list that lie in Q(zeta_N)",
          inside, {N: [(0, 1)] + ([(1, 2 * N)] if N % 2 else []) for N in range(3, 14)})
    bad = []
    for N in range(3, 41):
        found = []
        for b in range(1, 13 * N + 1):
            L = lcm(b, N)
            units = None
            for a in range(0, (b - 1) // N + 1):
                if gcd(a, b) == 1 and a * N < b:
                    if units is None:
                        units = [c for c in range(1, L + 1, N) if gcd(c, L) == 1]
                    if all(a * (c - 1) % b == 0 for c in units):
                        found.append((a, b))
        if found != [(0, 1)] + ([(1, 2 * N)] if N % 2 else []):
            bad.append(N)
    check("Theorem 5 by the Galois group of Q(zeta_L)/Q(zeta_N): all r = a/b >= 0 with b <= 13 N, N = 3..40",
          bad, [])
    degrees = []
    for N in range(3, 26):
        t, _, phi, ok = height_in_field(N, 1, 2 * N)
        power, rows = [1] + [0] * (len(phi) - 2), []
        for _ in range(len(phi) - 1):
            rows.append(power)
            power = ring_mul(power, t, phi)
        degrees.append(rank(rows) == totient(2 * N) // 2)
    check("remark after Theorem 5: tau_N has degree phi(2N)/2 over Q, N = 3..25", degrees, [True] * 23)


# ---------------------------------------------------------------------------
# Corollary 6: rational heights
# ---------------------------------------------------------------------------

def primitive(p):
    while p and p[-1] == 0:
        p.pop()
    g = gcd(*p) if p else 1
    return [x // g for x in p]


def poly_gcd(a, b):
    a, b = primitive(list(a)), primitive(list(b))
    while b:
        while len(a) >= len(b):
            f, g, k = a[-1], b[-1], len(a) - len(b)
            h = gcd(f, g)
            f, g = f // h, g // h
            a = [g * x for x in a]
            for i, x in enumerate(b):
                a[k + i] -= f * x
            while a and a[-1] == 0:
                a.pop()
            if not a:
                break
        a, b = b, primitive(a)
    return a


def value(p, u):
    out = Fraction(0)
    for c in reversed(p):
        out = out * u + c
    return out


def rational_heights(N, m):
    """All rational t in (-1,1) with (w/conj w)^m = 1.  With u = (1-t)/(1+t) the
    condition is (1+ux)^m = (1+u/x)^m for x = exp(2 pi i/N).  Reduction modulo
    Phi_N turns it into phi(N) integer polynomials in u."""
    phi = cyclotomic(N)
    d = len(phi) - 1
    table = [divide([0] * k + [1], phi)[1] if k >= d else [int(i == k) for i in range(d)] for k in range(N)]
    g = []
    for j in range(d):
        row = [comb(m, k) * (table[k % N][j] - table[-k % N][j]) for k in range(m + 1)]
        if any(row):
            g = poly_gcd(g, row) if g else primitive(row)
    while g[0] == 0:
        g = g[1:]
    if max(abs(g[0]), abs(g[-1])) > 10 ** 6:
        raise ValueError("candidate list too long")
    divisors = [[x for x in range(1, abs(c) + 1) if c % x == 0] for c in (g[0], g[-1])]
    roots = {Fraction(p, q) for p in divisors[0] for q in divisors[1] if value(g, Fraction(p, q)) == 0}
    return {(1 - u) / (1 + u) for u in roots}


@lru_cache(maxsize=None)
def split_prime(n, skip, cube=False):
    """The (skip+1)-st prime P = 1 mod n above 10^6 and an element of order n in F_P.
    With cube=True only primes for which 2 is a cube are used."""
    P = 10 ** 6 - 10 ** 6 % n + 1
    while True:
        P += n
        if factorization(P) != {P: 1} or cube and pow(2, (P - 1) // gcd(3, P - 1), P) != 1:
            continue
        if skip == 0:
            break
        skip -= 1
    g = 2
    while True:
        z = pow(g, (P - 1) // n, P)
        if all(pow(z, n // p, P) != 1 for p in factorization(n)):
            return P, z
        g += 1


def order_mod(x, P):
    o = P - 1
    for p in factorization(P - 1):
        while o % p == 0 and pow(x, o // p, P) == 1:
            o //= p
    return o


def common_order(n, z_power, height, cube=False):
    """Order of w/conj(w) in three fields F_P, or None if they disagree.
    omega = z^z_power for an element z of order n."""
    orders = set()
    for skip in range(3):
        P, z = split_prime(n, skip, cube)
        omega = pow(z, z_power, P)
        t = height(P, z)
        if t is None:
            continue
        w = (1 + t + (1 - t) * omega) % P
        v = (1 + t + (1 - t) * pow(omega, -1, P)) % P
        if w and v:
            orders.add(order_mod(w * pow(v, -1, P) % P, P))
        if len(orders) > 1:
            return None
    return orders.pop()


def rational_checks():
    def expected(N):
        return {Fraction(0)} | ({Fraction(1, 3), Fraction(-1, 3)} if N == 3 else set())

    bad = [N for N in range(3, 41) if rational_heights(N, 2 * N) != expected(N)]
    check("Corollary 6: the rational t in (-1,1) with (w/conj w)^(2N) = 1 are 0, and +-1/3 for N = 3; "
          "all rational t at once, exact, N = 3..40", bad, [])
    bad = []
    for N in range(3, 13):
        f, found = totient(N), set()
        for m in range(1, 2 * f * f + 1):      # phi(m) >= sqrt(m/2), so no order is missed
            if totient(m) <= f:
                found |= rational_heights(N, m)
        if found != expected(N):
            bad.append(N)
    check("Corollary 6 without Lemma A: the same for every order m with phi(m) <= phi(N), exact, N = 3..12",
          bad, [])
    heights = [Fraction(a, q) for q in range(2, 31) for a in range(1, q) if gcd(a, q) == 1]
    hits = [(N, str(t)) for N in range(3, 41) for t in heights
            if common_order(N, 1, lambda P, z: t.numerator * pow(t.denominator, -1, P) % P) is not None]
    check("Corollary 6: the %d rational heights 0 < t < 1 with denominator <= 30, N = 3..40, orders in "
          "prime fields" % len(heights), hits, [(3, "1/3")])
    s2, c = Fraction(8, 9), Fraction(-1, 2)                 # 1 - t^2 and cos(2 pi/3)
    check("Corollary 6: two of the three stations at height -1/3 have dot product -1/3, like a station and the pole",
          (s2 * c + Fraction(1, 9), s2 + Fraction(1, 9)), (Fraction(-1, 3), 1))


def real_field_sample_checks():
    rng = random.Random(3808)
    bad, tested, seen = [], 0, 0
    for N in range(5, 26):
        K = N // 2
        for _ in range(150):
            num, den = [0] * (K + 1), [0] * (K + 1)
            for _ in range(rng.randint(1, 3)):
                num[rng.randint(0, K)] += rng.randint(-2, 2)
            den[0] = rng.randint(1, 4)
            den[rng.randint(0, K)] += rng.randint(-1, 1)

            def real(v):
                return v[0] + sum(v[k] * 2 * cos(2 * pi * k / N) for k in range(1, K + 1))

            if not any(num) or abs(real(den)) < 1e-9 or abs(real(num)) >= abs(real(den)) * (1 - 1e-9):
                continue
            t = real(num) / real(den)

            def height(P, z, num=num, den=den):
                y = pow(z, -1, P)
                n, m = (sum(v[k] * (pow(z, k, P) + pow(y, k, P) if k else 1) for k in range(K + 1)) % P
                        for v in (num, den))
                return n * pow(m, -1, P) % P if m else None

            tested += 1
            if common_order(N, 1, height) is not None:
                seen += 1
                tau = tan(pi / (2 * N)) / tan(pi / N)
                if not (abs(t) < 1e-9 or N % 2 and abs(abs(t) - tau) < 1e-9):
                    bad.append((N, t))
    check("Theorem 5: random sample of %d heights in K_N, N = 5..25, %d of them close and all of these "
          "are 0 or +-tau_N, orders in prime fields" % (tested, seen), bad, [])


# ---------------------------------------------------------------------------
# Proposition 7 and Theorem 8
# ---------------------------------------------------------------------------

def limit_checks():
    bad = 0
    for q in range(1, 31):
        for p in range(-q + 1, q):
            if gcd(p, q) == 1:
                half = (1 - Fraction(p, q)) / 2
                least = next(m for m in range(1, 2 * q + 1) if (m * half).denominator == 1)
                bad += least != half.denominator
    check("Proposition 7: order of exp(-i pi(1-t)) = denominator of (1-t)/2, all t with denominator <= 30", bad, 0)
    shapes = []
    for t in (Decimal("0.3"), THETA, Decimal("-0.6"), Decimal(0)):
        angles = [lift(N, t) for N in range(3, 301)]
        steps = {(b > a) - (b < a) if abs(b - a) > EPS else 0 for a, b in zip(angles, angles[1:])}
        constant = PI ** 3 * t * (1 - t * t) / 3
        near = abs((PI * (1 - t) - angles[-1]) * 300 ** 2 - constant) <= Decimal("0.001")
        shapes.append((steps, near))
    check("Proposition 7: the lifted phase increases in N for t > 0, decreases for t < 0, is constant for t = 0, "
          "and N^2 times its distance to pi(1-t) is near pi^3 t(1-t^2)/3, N = 3..300, decimal",
          shapes, [({1}, True), ({1}, True), ({-1}, True), ({0}, True)])
    step = Decimal(10) ** -50
    check("Theorem 8: cos x - x changes sign within 1e-50 of the computed theta*",
          (cos_sin(THETA - step)[0] > THETA - step, cos_sin(THETA + step)[0] < THETA + step), (True, True))

    def degrees(x):
        return x * 180 / PI

    w = step_overlap(12, THETA)
    values = (THETA, degrees(THETA), w[0], w[1], degrees(datan(w[1] / w[0])), degrees(lift(12, THETA)),
              degrees(lift(3, THETA)), degrees(PI * (1 - THETA)))
    check("numbers printed in section 38.8 at t = theta*, to 8 decimals: theta*, its degrees, Re w and Im w "
          "for N = 12, arg w, phases for N = 12, N = 3 and the continuous loop",
          ["%.8f" % x for x in values],
          ["0.73908513", "42.34645883", "0.98252202", "0.06522872", "3.79823943", "45.57887321",
           "23.98753304", "46.96467602"])
    # t = 2^(-1/3): every cube root of 1/2 in F_P is the image of t under some embedding
    hits = []
    for N in range(3, 31):
        n = lcm(N, 3)

        def height(P, z):
            half = pow(2, -1, P)
            return next(x for x in cube_roots(half, P))

        if common_order(n, n // N, height, cube=True) is not None:
            hits.append(N)
    check("Theorem 8: the height 2^(-1/3) does not close for N = 3..30, orders in prime fields", hits, [])


def cube_roots(a, P):
    """All cube roots of a cube a in F_P, P = 1 mod 3."""
    # write P-1 = 3^s q with 3 not dividing q and search in the 3-part
    q, s = P - 1, 0
    while q % 3 == 0:
        q, s = q // 3, s + 1
    g = next(x for x in range(2, P) if pow(x, (P - 1) // 3, P) != 1)
    c, r = pow(g, q, P), pow(a, pow(3, -1, q), P)
    out = []
    for k in range(3 ** s):
        x = r * pow(c, k, P) % P
        if pow(x, 3, P) == a:
            out.append(x)
    return out


def main():
    loop_checks()
    order_checks()
    field_checks()
    rational_checks()
    real_field_sample_checks()
    limit_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
