#!/usr/bin/env python3
"""Replay of the finite evidence for equal-step-law-thresholds.md.

Notation of the note
  f(x)            1 - cos x, the cost of one step x
  F(x)            sum of f over the N steps, minimised at fixed total Theta of nonnegative steps
  capped model    every step is at most pi
  D_n(s)          cost of (pi, equal steps) minus cost of n equal steps, at total s
  Theta_n         the zero of D_n; Theta_2 = pi
  w, c            tan w = 2 w and c = pi - 2 w (written w* and c* in the note)
  tau_k           (k-1) pi + Theta_(N-k+1), the total at which the k-th half-turn appears
  ThetaU_N        threshold of the uncapped model below 2 pi
  alpha_(N,J)     the same threshold after J full turns; Theta = 2 pi J + alpha

Sections
  A  the constants w and c, and the tangent line that defines c
  B  the thresholds Theta_n
  C  the capped model: all minimisers on lattices, half-turn count, equal steps of a given size
  D  the uncapped model: pairs, thresholds, all minimisers on lattices, equal split
  E  the examples of the note

Arithmetic.  Angles and costs are integers in units of 2^-200, and pi, sine and cosine are computed
from their series.  All accumulated errors stay far below 2^-140.  A sign is accepted only if the
number exceeds 2^-140, so the inequalities and the printed decimals are certified, not merely
floating-point observations.

Ties on the lattice pi/12.  There 4 cos lies in Z[sqrt 2, sqrt 3].  A nonzero element
a + b sqrt 2 + c sqrt 3 + d sqrt 6 with |a|, ..., |d| <= 1000 has a norm of absolute value at least 1
and three conjugates below 6600, so it is larger than 10^-12 in absolute value.  Two costs that
agree up to 2^-100 are therefore equal, and the numbers of minimisers in sections C and D are exact.

Standard library only, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/equal-step-law-thresholds.py
"""

import sys
from fractions import Fraction as Fr
from math import comb, isqrt

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print("FAIL %s: got %s, expected %s" % (claim, got, expected), flush=True)


# ---------------------------------------------------------------- fixed-point numbers
BITS = 200
ONE = 1 << BITS
EPS = 1 << 60                      # 2^-140
TIE = 1 << 100                     # 2^-100


def atan_inverse(q):
    """arctan(1/q) for an integer q >= 2."""
    power, total, k = ONE // q, 0, 1
    while power:
        total += power // k if k % 4 == 1 else -(power // k)
        power //= q * q
        k += 2
    return total


PI = 16 * atan_inverse(5) - 4 * atan_inverse(239)
TWO_PI = 2 * PI


def series(x, first):
    """cos x for first = 0 and sin x for first = 1, by the Taylor series, 0 <= x <= pi/4."""
    square = x * x >> BITS
    term, total, k = (x if first else ONE), 0, first
    while term:
        total += term if (k - first) % 4 == 0 else -term
        term = (term * square >> BITS) // ((k + 1) * (k + 2))
        k += 2
    return total


def cos(x):
    x %= TWO_PI
    if x > PI:
        x = TWO_PI - x
    if 2 * x > PI:
        return -cos(PI - x)
    return series(x, 0) if 4 * x <= PI else series(PI // 2 - x, 1)


def sin(x):
    return cos(x - PI // 2)


def f(x):
    return ONE - cos(x)


def fx(q):
    q = Fr(q)
    return (q.numerator << BITS) // q.denominator


def sgn(v):
    """Certified sign; 0 means that the sign is not decided."""
    return 1 if v > EPS else -1 if v < -EPS else 0


def root(g, lo, hi):
    """The zero of a function with one sign change on [lo, hi], enclosed up to 2^-110."""
    slo, shi = sgn(g(lo)), sgn(g(hi))
    assert slo * shi == -1
    while hi - lo > 1 << 78:
        mid = (lo + hi) // 2
        if (g(mid) > 0) == (slo > 0):
            lo = mid
        else:
            hi = mid
    r, width = (lo + hi) // 2, 1 << 90
    assert sgn(g(r - width)) == slo and sgn(g(r + width)) == shi
    return r


def dec(x, places, unit=ONE):
    """x/unit rounded to the given number of decimals; the rounding is unambiguous."""
    scaled = Fr(x, unit) * 10 ** places
    n = (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)
    assert abs(abs(scaled - n) - Fr(1, 2)) > Fr(1, 10 ** 8)
    s = "%0*d" % (places + 1, abs(n))
    return ("-" if n < 0 else "") + s[:-places] + "." + s[-places:]


def deg(x, places):
    return dec(x * 180, places, PI)


# ---------------------------------------------------------------- A  constants
W = root(lambda w: sin(w) - (2 * w * cos(w) >> BITS), fx("0.8"), fx("1.5"))
C = PI - 2 * W


def G(c):
    """1 + cos c - (pi - c) sin c."""
    return ONE + cos(c) - ((PI - c) * sin(c) >> BITS)


def mul(a, b):
    return a * b >> BITS


check("A: pi to 30 decimals", dec(PI, 30), "3.141592653589793238462643383280")
check("A: w* and c* in radians, c* in degrees", (dec(W, 10), dec(C, 10), deg(C, 5)),
      ("1.1655611852", "0.8104702832", "46.43653"))
check("A: (pi - c*) sin(c*/2) = cos(c*/2) up to 2^-100",
      abs(mul(PI - C, sin(C // 2)) - cos(C // 2)) < TIE)
check("A: G > 0 before c*, G < 0 between c* and pi, on 999 points",
      all(sgn(G(PI * j // 1000)) == (1 if PI * j // 1000 < C else -1) for j in range(1, 1000)))
check("A: G(pi/3) < 0, that is c* < pi/3 and w* > pi/3",
      (sgn(G(PI // 3)), 3 * C < PI, 3 * W > PI), (-1, True, True))


def above_tangent(c, x):
    return f(x) - f(c) - mul(x - c, sin(c))


xs = [PI * i // 120 for i in range(121)]
check("A: Lemma 5, f lies above its tangent at c on [0, pi] for c = c* j/20, j = 1..20",
      all(above_tangent(C * j // 20, x) > -EPS for j in range(1, 21) for x in xs))
check("A: Lemma 5, for c = c* + 0.001 the graph is below the tangent at x = pi",
      sgn(above_tangent(C + fx("0.001"), PI)), -1)
TAN_C = (4 * W << BITS) // (4 * mul(W, W) - ONE)
check("A: tan c* = 4w/(4w^2 - 1)", abs(mul(TAN_C, cos(C)) - sin(C)) < TIE)
KAPPA = W // 4 + mul(mul(W, W), TAN_C) // 6
check("A: kappa = w/4 + 2w^3/(3(4w^2 - 1))", dec(KAPPA, 9), "0.529460696")


# ---------------------------------------------------------------- B  the thresholds Theta_n
def D(n, s):
    return 2 * ONE + (n - 1) * f((s - PI) // (n - 1)) - n * f(s // n)


BIG = 400
THETA = {2: PI}
for n in list(range(3, BIG + 2)) + [1000, 10 ** 4, 10 ** 5, 10 ** 6]:
    THETA[n] = root(lambda s: D(n, s), PI, n * PI // 2)

check("B: D_2(pi) = 0 and D_2 < 0 on 99 points of (pi, 2 pi)",
      (abs(D(2, PI)) < TIE, {sgn(D(2, PI + PI * j // 100)) for j in range(1, 100)}), (True, {-1}))
pattern = True
for n in range(3, 41):
    for j in range(200):
        s = PI + (n - 1) * PI * j // 200
        pattern &= sgn(D(n, s)) == (1 if s < THETA[n] else -1)
check("B: D_n > 0 before Theta_n and D_n < 0 after it, 200 points of [pi, n pi) for 3 <= n <= 40",
      pattern)
check("B: Theta_n in radians for n = 3, 4, 5, 6, 10, 20, 100, 1000",
      [dec(THETA[n], 5) for n in (3, 4, 5, 6, 10, 20, 100, 1000)],
      ["3.80920", "4.55888", "5.33565", "6.12469", "9.32600", "17.40212", "82.21791", "811.63637"])
check("B: Theta_n in degrees for the same n", [deg(THETA[n], 2) for n in (3, 4, 5, 6, 10, 20, 100, 1000)],
      ["218.25", "261.20", "305.71", "350.92", "534.34", "997.07", "4710.74", "46503.34"])
check("B: Theta_n/n in degrees for n = 2 and the same n",
      [deg(THETA[n] // n, 2) for n in (2, 3, 4, 5, 6, 10, 20, 100, 1000)],
      ["90.00", "72.75", "65.30", "61.14", "58.49", "53.43", "49.85", "47.11", "46.50"])
check("B: Lemma 6, c* n < Theta_n < c* n + 2 w* and Theta_n < n pi/2 for 3 <= n <= %d" % BIG,
      all(C * n < THETA[n] < min(C * n + 2 * W, n * PI // 2) for n in range(3, BIG + 1)))
check("B: Theta_n/n decreases strictly for 2 <= n <= %d" % BIG,
      all(THETA[n + 1] * n < THETA[n] * (n + 1) for n in range(2, BIG + 1)))
check("B: Theta_n - Theta_(n-1) < pi/2 for 3 <= n <= %d" % BIG,
      all(2 * (THETA[n] - THETA[n - 1]) < PI for n in range(3, BIG + 1)))


def second_rest(n):
    """n^2 (Theta_n - c* n - w* - kappa/n)."""
    return n * (n * (THETA[n] - C * n - W) - KAPPA)


check("B: 0 < n^2 (Theta_n - c* n - w* - kappa/n) < 1/3 for 3 <= n <= %d and n = 10^3, ..., 10^6" % BIG,
      all(0 < 3 * second_rest(n) < ONE for n in THETA if n > 2))
check("B: the same number for n = 10^4, 10^5, 10^6", [dec(second_rest(10 ** k), 3) for k in (4, 5, 6)],
      ["0.265", "0.265", "0.265"])


# ---------------------------------------------------------------- C  the capped model
def h(N, k, total):
    """Cost of k half-turns followed by N - k equal steps."""
    return 2 * k * ONE + (N - k) * f((total - k * PI) // (N - k))


def tau(N):
    return [(k - 1) * PI + THETA[N - k + 1] for k in range(1, N)] + [N * PI]


def half_turns(N, total):
    """The number j of Theorem 1 for a total that is not one of the tau_k."""
    return sum(1 for t in tau(N) if t < total)


check("C: the numbers tau_1 < ... < tau_N have gaps above pi/2, for 2 <= N <= 60",
      all(2 * (b - a) > PI for N in range(2, 61) for a, b in zip(tau(N), tau(N)[1:])))
ladder = count_law = True
for N in range(2, 25):
    for i in range(1, 40 * N):
        total = N * PI * i // (40 * N) + fx("0.001")      # avoids the ties at multiples of pi
        costs = [h(N, k, total) for k in range(N) if k * PI <= total]
        j = half_turns(N, total)
        ladder &= all(sgn(v - costs[j]) == 1 for k, v in enumerate(costs) if k != j)
        if total >= C * N:
            count_law &= abs(j * 2 * W - (total - C * N)) < 2 * W
check("C: k half-turns and equal steps are cheapest exactly for k = #{tau_k < Theta}, 2 <= N <= 24, "
      "every 4.5 degrees", ladder)
check("C: that number differs from (Theta - c* N)/(pi - c*) by less than 1", count_law)

integer_q = True
for N in range(2, 25):
    for q in range(N):
        total = q * PI + (N - q) * C                      # q half-turns and N - q steps c*
        costs = [h(N, k, total) for k in range(N) if k * PI <= total]
        integer_q &= half_turns(N, total) == q and abs(costs[q] - 2 * q * ONE - (N - q) * f(C)) < TIE
        integer_q &= all(k == q or v - costs[q] > EPS for k, v in enumerate(costs))
check("C: if (Theta - c* N)/(pi - c*) is an integer q < N, then q half-turns and N - q steps c* are "
      "cheapest, 2 <= N <= 24", integer_q)

M12 = 12                                                 # lattice pi/12
COST12 = [f(PI * i // M12) for i in range(12 * 24 + 1)]


def lattice(N, cost, size):
    """Least cost of N lattice steps with sum m, and the number of ordered minimisers, m < size."""
    best = cost[:size] + [None] * (size - len(cost[:size]))
    ways = [0 if b is None else 1 for b in best]
    for _ in range(N - 1):
        nb, nw = [None] * size, [0] * size
        for m in range(size):
            pairs = [(cost[i] + best[m - i], ways[m - i]) for i in range(min(m, len(cost) - 1) + 1)
                     if best[m - i] is not None]
            if pairs:
                low = min(pairs)[0]
                nb[m], nw[m] = low, sum(w for v, w in pairs if v - low < TIE)
        best, ways = nb, nw
    return best, ways


def capped_prediction(N, m):
    """Least cost at Theta = m pi/12 by Theorem 1, and the number of minimisers on the lattice."""
    total = m * PI // M12
    if m == N * M12:
        return 2 * N * ONE, 1
    if m == (N - 1) * M12:
        # permutations of (pi^(N-2), a, pi - a) with a = 0, ..., 12 steps
        return 2 * (N - 1) * ONE, N + 5 * N * (N - 1) + comb(N, 2)
    j = half_turns(N, total)
    return h(N, j, total), comb(N, j) if (m - j * M12) % (N - j) == 0 else 0


good, on_lattice, tuples = True, 0, 0
for N in range(2, 11):
    best, ways = lattice(N, COST12[:M12 + 1], N * M12 + 1)
    for m in range(N * M12 + 1):
        value, number = capped_prediction(N, m)
        if number:
            good &= abs(best[m] - value) < TIE and ways[m] == number
            on_lattice += 1
            tuples += ways[m]
        else:
            good &= best[m] - value > TIE
check("C: exact search over all steps in {0, 15, ..., 180} degrees, 2 <= N <= 10, every total: "
      "the minimum and the number of minimisers agree with Theorem 1", good)
check("C: totals with a minimiser on that lattice, and minimisers counted there", (on_lattice, tuples),
      (243, 6557))


def lattice_minimum(N, cost, size):
    """Least cost only."""
    best = cost[:size]
    for _ in range(N - 1):
        nb = []
        for m in range(size):
            lo, hi = max(0, m - len(best) + 1), min(m, len(cost) - 1)
            nb.append(min(map(int.__add__, cost[lo:hi + 1], best[m - hi:m - lo + 1][::-1]))
                      if lo <= hi else None)
        best = nb
    return best


def capped_minimum(N, total):
    if total >= N * PI - EPS:
        return 2 * N * ONE
    j = half_turns(N, total)
    return h(N, j, total)


def capped_fine(N, M):
    """The same recursion on the lattice pi/M, keeping only totals up to n pi after n steps."""
    cost = [f(PI * i // M) for i in range(M + 1)]
    best = cost[:]
    for n in range(2, N + 1):
        nb = []
        for m in range(n * M + 1):
            lo, hi = max(0, m - (n - 1) * M), min(m, M)
            nb.append(min(map(int.__add__, cost[lo:hi + 1], best[m - hi:m - lo + 1][::-1])))
        best = nb
        yield n, best


worst, below = 0, False
M = 90
bound = mul(PI // M, PI // M) // 8
for N, best in capped_fine(9, M):
    for m, value in enumerate(best):
        excess = value - capped_minimum(N, m * PI // M)
        below |= excess < -EPS
        worst = max(worst, Fr(excess, N * bound))
check("C: steps in multiples of 2 degrees, 2 <= N <= 9, every total: no choice is below the minimum "
      "of Theorem 1", not below)
check("C: the best choice there exceeds it by at most N h^2/8 (h = 2 degrees); largest quotient",
      (worst <= 1, dec(worst.numerator, 3, worst.denominator)), (True, "1.000"))


def multisets(N, m, top):
    """Nonincreasing N-tuples of integers in [0, top] with sum m."""
    if N == 1:
        if m <= top:
            yield (m,)
        return
    for a in range(min(m, top), (m + N - 1) // N - 1, -1):
        for rest in multisets(N - 1, m - a, a):
            yield (a,) + rest


def distance(p, q):
    return max(abs(a - b) for a, b in zip(sorted(p), sorted(q)))


M = 36
cost = [float(Fr(f(PI * i // M), ONE)) for i in range(M + 1)]
far = near = 0
for N in (3, 4, 5):
    tol = N * float(Fr(PI, ONE) / M) ** 2 / 8 + 1e-12
    for m in range(1, N * M):
        if abs(m - (N - 1) * M) <= 3:
            continue
        total = m * PI // M
        low = float(Fr(capped_minimum(N, total), ONE))
        models = []
        for k in range(N):
            if k * M <= m and float(Fr(h(N, k, total), ONE)) <= low + tol:
                models.append([M] * k + [(m - k * M) / (N - k)] * (N - k))
        for p in multisets(N, m, M):
            if sum(cost[i] for i in p) <= low + tol:
                near += 1
                far = max(far, min(distance(p, q) for q in models))
check("C: steps in multiples of 5 degrees, N = 3, 4, 5: every choice within N h^2/8 of the minimum is "
      "within 15 degrees, in each step, of a pattern of Theorem 1 (totals within 15 degrees of "
      "(N-1) pi left out)", (far <= 3, near > 400), (True, True))


def first_loss(c):
    """Least N with Theta_N <= N c, by the sign of D_N(N c)."""
    n = 2
    while not (n * c > PI and sgn(D(n, n * c)) == -1) and not (n == 2 and 2 * c >= PI):
        n += 1
    return n


check("C: N_0(c) for c = 80, 70, 60, 50, 48, 47 degrees",
      [first_loss(PI * d // 180) for d in (80, 70, 60, 50, 48, 47)], [3, 4, 6, 20, 44, 119])
check("C: N_0(c) for c = c* + 0.01 and c* + 0.001 radians",
      [first_loss(C + fx("0.01")), first_loss(C + fx("0.001"))], [118, 1167])


# ---------------------------------------------------------------- D  the uncapped model
good = True
for m in range(0, 121):                                  # pairs with sum s = m pi/12 <= 10 pi
    s = m * PI // 12
    values = [COST12[i] + COST12[m - i] for i in range(m + 1)]
    low = min(values)
    attained = [i for i in range(m + 1) if values[i] - low < TIE]
    if m % 24 == 12:                                     # s = pi modulo 2 pi: constant cost 2
        good &= attained == list(range(m + 1)) and abs(low - 2 * ONE) < TIE
    elif m < 12:                                         # the two parts as equal as possible
        good &= attained == sorted({m // 2, (m + 1) // 2})
    elif m < 24:
        good &= attained == [0, m]
    else:
        parity = 0 if cos(s // 2) > 0 else 1
        listed = [i for i in range(m + 1)
                  if (2 * i - m) % 24 == 0 and (2 * i - m) // 24 % 2 == parity]
        excess = low - (2 * ONE - 2 * abs(cos(s // 2)))
        # u - v is a multiple of 2 pi for some lattice pair exactly if m is even
        good &= (attained == listed and abs(excess) < TIE) if m % 2 == 0 else (not listed and excess > TIE)
check("D: Lemma 3 on the lattice pi/12, every sum up to 10 pi: the cheapest pairs", good)
check("D: with s = 2 pi the pair (pi, pi) has difference 0 but cost 4, the minimum is 0",
      (dec(2 * f(PI), 3), dec(f(0) + f(2 * PI), 3)), ("4.000", "0.000"))


def gU(N, J, alpha):
    return N * f(alpha // N) - (J + 1) * f((TWO_PI - alpha) // (J + 1))


def alpha_threshold(N, J):
    return PI if N == 2 else root(lambda a: gU(N, J, a), PI, TWO_PI)


THETA_U = {N: alpha_threshold(N, 0) for N in list(range(2, BIG + 1)) + [10 ** 3, 10 ** 4, 10 ** 6, 10 ** 8]}
check("D: Theta^U_N in degrees for N = 3, 4, 5, 6, 10, 20, 100, 1000",
      [deg(THETA_U[N], 2) for N in (3, 4, 5, 6, 10, 20, 100, 1000)],
      ["205.59", "222.34", "234.39", "243.61", "266.45", "291.01", "326.86", "348.95"])
check("D: Theta^U_N increases strictly for 2 <= N <= %d" % BIG,
      all(THETA_U[N] < THETA_U[N + 1] < TWO_PI for N in range(2, BIG)))


def sqrt_fx(n):
    return isqrt(n << (2 * BITS))


def rest_U(N):
    """N^(3/2) (2 pi - Theta^U_N - 2 pi/(sqrt N + 1))."""
    r = sqrt_fx(N)
    return mul(N * r, TWO_PI - THETA_U[N] - (TWO_PI << BITS) // (r + ONE))


PI3 = mul(mul(PI, PI), PI)
check("D: |2 pi - Theta^U_N - 2 pi/(sqrt N + 1)| <= pi^6/(24 N^(3/2)) for all computed N >= 3",
      all(24 * abs(rest_U(N)) <= mul(PI3, PI3) for N in THETA_U if N > 2))
check("D: N^(3/2) times that difference for N = 10^4, 10^6, 10^8, and pi^3/3",
      [dec(rest_U(N), 3) for N in (10 ** 4, 10 ** 6, 10 ** 8)] + [dec(PI3 // 3, 3)],
      ["9.935", "10.294", "10.331", "10.335"])

ALPHA = {(N, J): alpha_threshold(N, J) for N in range(2, 31) for J in range(N - 1)}
check("D: alpha_(N,J) in degrees, N = 3, 4, 5 and J = 0, ..., N-2",
      [[deg(ALPHA[N, J], 2) for J in range(N - 1)] for N in (3, 4, 5)],
      [["205.59", "195.21"], ["222.34", "207.31", "191.96"], ["234.39", "216.94", "201.54", "189.60"]])
check("D: pi < alpha_(N,J) < 2 pi and alpha_(N,J) decreases strictly in J, 3 <= N <= 30",
      all(PI < ALPHA[N, J] < TWO_PI and (J == 0 or ALPHA[N, J] < ALPHA[N, J - 1])
          for N in range(3, 31) for J in range(N - 1)))


def winner(N, J, alpha):
    """'F', 'B', 'FB' or 'all', by the table of Theorem 4; alpha in units of 2^-200."""
    at_pi, at_zero = abs(alpha - PI) < TIE, alpha < TIE
    if N == 2 and at_pi:
        return "all"
    if at_pi:
        return "FB" if J >= N - 1 else "F"
    if alpha < PI:
        return "FB" if at_zero and J == 0 else "F"       # the two sets coincide at Theta = 0
    if J >= N - 1:
        return "B"
    return "F" if alpha < ALPHA[N, J] else "B"


def uncapped_minimum(N, J, alpha):
    n = min(J + 1, N)
    return min(N * f(alpha // N), n * f((TWO_PI - alpha) // n))


good, on_lattice, tuples = True, 0, 0
for N in range(2, 9):
    turns = N + 2
    best, ways = lattice(N, COST12[:24 * turns], 24 * turns)
    for m in range(24 * turns):
        J, a = divmod(m, 24)
        win = winner(N, J, a * PI // 12)
        if win == "all":
            number = m + 1
        else:
            number = 0
            if "F" in win and a % N == 0:
                number += comb(J + N - 1, N - 1)
            if "B" in win and m:
                if J <= N - 2:
                    number += comb(N, J + 1) if m % (J + 1) == 0 else 0
                elif (24 - a) % N == 0:
                    number += comb(J, N - 1)
        value = uncapped_minimum(N, J, a * PI // 12)
        if number:
            good &= abs(best[m] - value) < TIE and ways[m] == number
            on_lattice += 1
            tuples += ways[m]
        else:
            good &= best[m] - value > TIE
check("D: exact search over all steps that are multiples of 15 degrees, 2 <= N <= 8, every total below "
      "2 pi (N+2): the minimum and the number of minimisers agree with Theorem 4", good)
check("D: totals with a minimiser on that lattice, and minimisers counted there", (on_lattice, tuples),
      (326, 70733))

K = 120
worst, below = 0, False
bound = mul(TWO_PI // K, TWO_PI // K) // 8
equal_ok, equal_seen = True, [0, 0]
for N in range(2, 7):
    size = K * (N + 2)
    cost = [f(TWO_PI * i // K) for i in range(size)]
    best = lattice_minimum(N, cost, size)
    for m in range(size):
        J, a = divmod(m, K)
        alpha = TWO_PI * a // K
        excess = best[m] - uncapped_minimum(N, J, alpha)
        below |= excess < -EPS
        worst = max(worst, Fr(excess, N * bound))
        # Corollary 5.3: is the equal split a minimiser?
        equal = N * f(TWO_PI * m // (K * N))
        total = TWO_PI * m // K
        turn = TWO_PI * N
        claimed = total <= THETA_U[N] + EPS or (total >= turn - PI - EPS and
                                               min(total % turn, turn - total % turn) <= PI + EPS)
        actual = abs(equal - uncapped_minimum(N, J, alpha)) < TIE
        equal_ok &= claimed == actual
        equal_seen[claimed] += 1
check("D: steps in multiples of 3 degrees, 2 <= N <= 6, every total below 2 pi (N+2): no choice is below "
      "the minimum of Theorem 4", not below)
check("D: the best choice there exceeds it by at most N h^2/8 (h = 3 degrees); largest quotient",
      (worst <= 1, dec(worst.numerator, 3, worst.denominator)), (True, "1.000"))
check("D: Corollary 5.3 on the same totals: the equal split has the least cost exactly on the stated "
      "intervals (numbers of totals outside and inside)", (equal_ok, equal_seen), (True, [2569, 1031]))


def forward_set(N, J, a, K):
    """Sorted tuples a/N + K k_t, in lattice units, as multisets."""
    return {tuple(sorted(Fr(a, N) + K * k for k in ks)) for ks in multisets(N, J, J)}


def backward_set(N, J, a, K):
    if J <= N - 2:
        return {tuple([Fr(0)] * (N - J - 1) + [Fr(K * J + a, J + 1)] * (J + 1))}
    return {tuple(sorted(K * k + K - Fr(K - a, N) for k in ks)) for ks in multisets(N, J + 1 - N, J + 1 - N)}


K = 48
cost = [float(Fr(f(TWO_PI * i // K), ONE)) for i in range(K * 4)]
far = near = 0
for N, turns in ((3, 4), (4, 3)):
    tol = N * float(Fr(TWO_PI, ONE) / K) ** 2 / 8 + 1e-12
    for m in range(1, K * turns):
        J, a = divmod(m, K)
        if abs(a - K // 2) <= 2 or min(a, K - a) <= 2:
            continue
        alpha = TWO_PI * a // K
        n = min(J + 1, N)
        fw, bw = (float(Fr(v, ONE)) for v in (N * f(alpha // N), n * f((TWO_PI - alpha) // n)))
        low = min(fw, bw)
        models = set()
        if fw <= low + tol:
            models |= forward_set(N, J, a, K)
        if bw <= low + tol:
            models |= backward_set(N, J, a, K)
        models = [[float(v) for v in q] for q in models]
        for p in multisets(N, m, m):
            if sum(cost[i] for i in p) <= low + tol:
                near += 1
                far = max(far, min(distance(p, q) for q in models))
check("D: steps in multiples of 7.5 degrees, N = 3, 4: every choice within N h^2/8 of the minimum is "
      "within 22.5 degrees, in each step, of a pattern of Theorem 4 (totals within 15 degrees of a "
      "multiple of 180 degrees left out)", (far <= 3, near > 400), (True, True))

# ---------------------------------------------------------------- E  examples
equal, other = 20 * f(fx("0.9")), 2 * ONE + 19 * f((fx(18) - PI) // 19)
check("E: N = 20, Theta = 18: equal steps, one half-turn and 19 equal steps, step in degrees",
      (dec(equal, 5), dec(other, 5), deg(fx("0.9"), 2)), ("7.56780", "7.51968", "51.57"))
check("E: four steps over 120 degrees: equal steps 0.5359, one jump 1.5",
      (dec(4 * f(PI // 6), 4), dec(f(2 * PI // 3), 4)), ("0.5359", "1.5000"))
check("E: four uncapped steps over 230 degrees: equal steps of 57.5 degrees cost more than one jump",
      (dec(4 * f(230 * PI // 720), 4), dec(f(230 * PI // 180), 4)), ("1.8508", "1.6428"))
check("E: four uncapped steps over 220 degrees: equal steps cost less than one jump",
      (dec(4 * f(220 * PI // 720), 4), dec(f(220 * PI // 180), 4)), ("1.7057", "1.7660"))
y = (THETA[3] - PI) // 2
check("E: N = 3 at Theta_3: equal steps and (180, y, y) have equal cost, y in degrees",
      (abs(3 * f(THETA[3] // 3) - 2 * ONE - 2 * f(y)) < TIE, deg(y, 2)), (True, "19.13"))
low = lattice(4, COST12[:13], 25)[0][24]
check("E: four steps of at most 180 degrees with total 360: among multiples of 15 degrees only "
      "(180, 60, 60, 60) is cheapest",
      [tuple(15 * i for i in p) for p in multisets(4, 24, 12) if abs(sum(COST12[i] for i in p) - low) < TIE],
      [(180, 60, 60, 60)])
check("E: tau_1 < 18 < tau_2 for N = 20", tau(20)[0] < fx(18) < tau(20)[1])

print("%d checks, %d failures" % (CHECKS, FAILS))
sys.exit(1 if FAILS else 0)
