#!/usr/bin/env python3
"""Finite checks for the theorem on the first peak of Grover search and the depth
of an address tree (section 38.29 of Geometric Intuition for Quantum Computing).

One of N items is marked.  After t steps of Grover search the marked amplitude is
A_t/N^(t+1/2) and every other amplitude is B_t/N^(t+1/2), where the integers A_t
and B_t start at (1, 1) and follow
    A_(t+1) = (N-2) A_t + 2 (N-1) B_t,      B_(t+1) = -2 A_t + (N-2) B_t.
The probability of a hit is P(t) = A_t^2/N^(2t+1).  The first peak t*(N) is the
least t with P(t+1) < P(t).  The note grover-first-peak-and-address-depth.md
proves t*(N) = floor(pi/(4 theta)) with sin(theta) = 1/sqrt(N), gives the exact
thresholds in N and compares t*(N) with ceil(log2 N).

Arithmetic.  P(t+1) < P(t) means A_(t+1)^2 < N^2 A_t^2, so every value of t*(N)
below comes from integers alone.  Statements that contain pi, sines or arcsines
are decided with enclosures: a lower and an upper bound, both integers divided by
2^240, rounded outwards.  A comparison counts as true only if the bounds prove it.
There are no floating point numbers.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/grover-first-peak-and-address-depth.py
"""
import sys
from fractions import Fraction
from math import isqrt

CHECKS = 0
FAILURES = 0
LIMIT = 20000                 # every N from 3 to LIMIT is treated


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


def runs(numbers):
    """Maximal blocks of consecutive integers in an increasing list."""
    out = []
    for n in numbers:
        if out and out[-1][1] == n - 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return [tuple(r) for r in out]


# ---------------------------------------------------------------------------
# The integer recursion
# ---------------------------------------------------------------------------

def step(N, A, B):
    return (N - 2) * A + 2 * (N - 1) * B, -2 * A + (N - 2) * B


def first_peak(N):
    """(t*, A at t*, True if P rises strictly at every earlier step)."""
    A, B, t, rising, square = 1, 1, 0, True, 1
    while True:
        A1, B1 = step(N, A, B)
        old, new = N * N * square, A1 * A1
        if new < old:
            return t, A, rising
        rising &= new > old
        A, B, t, square = A1, B1, t + 1, new


def hit(N, t):
    A, B = 1, 1
    for _ in range(t):
        A, B = step(N, A, B)
    return Fraction(A * A, N ** (2 * t + 1))


def address_depth(N):
    """Least d with 2^d >= N."""
    d = 0
    while 2 ** d < N:
        d += 1
    return d


# ---------------------------------------------------------------------------
# Enclosures: pairs of integers (lo, hi) for a number in [lo/ONE, hi/ONE]
# ---------------------------------------------------------------------------

ONE = 2 ** 240


def up(a, b):
    return -(-a // b)


def arctan_inverse(n):
    """Enclosure of arctan(1/n), n >= 2, by the alternating series."""
    lo = hi = 0
    k, power = 0, n
    while ONE // power:
        a, b = ONE // (power * (2 * k + 1)), up(ONE, power * (2 * k + 1))
        lo, hi = (lo + a, hi + b) if k % 2 == 0 else (lo - b, hi - a)
        power *= n * n
        k += 1
    return lo - 1, hi + 1     # the omitted tail is smaller than 1/ONE


def compute_pi():
    a, b = arctan_inverse(5), arctan_inverse(239)
    return 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]


PI = compute_pi()
PI2 = (PI[0] ** 2 // ONE, up(PI[1] ** 2, ONE))


def cosine(num):
    """Enclosure of cos(pi/num) for an integer num >= 2."""
    lo2, hi2 = PI2[0] // num ** 2, up(PI2[1], num ** 2)
    a = b = ONE
    lo = hi = 0
    j = 0
    while b > 1:
        lo, hi = (lo + a, hi + b) if j % 2 == 0 else (lo - b, hi - a)
        j += 1
        a = a * lo2 // (ONE * (2 * j - 1) * (2 * j))
        b = up(b * hi2, ONE * (2 * j - 1) * (2 * j))
    return lo - b, hi + b     # alternating tail, bounded by its first term


THRESHOLDS = {1: (Fraction(2), Fraction(2))}      # 1/sin(pi/4)^2 = 2


def threshold(k):
    """Enclosure of c_k = 1/sin(pi/(4k))^2 = 2/(1 - cos(pi/(2k))) by fractions."""
    if k not in THRESHOLDS:
        lo, hi = cosine(2 * k)
        THRESHOLDS[k] = Fraction(2 * ONE, ONE - lo), Fraction(2 * ONE, ONE - hi)
    return THRESHOLDS[k]


def least_above(k):
    """Least integer above c_k, or None if the enclosure does not decide it."""
    lo, hi = threshold(k)
    return lo.__floor__() + 1 if lo.__floor__() == hi.__floor__() else None


def theta_squared(N):
    """Enclosure of arcsin(1/sqrt N)^2 = (1/2) sum (4/N)^n/(n^2 C(2n, n)), N >= 2.
    The quotient of two successive terms is below 1/N."""
    a, b = ONE // N, up(ONE, N)
    lo = hi = 0
    n = 1
    while b > 1:
        lo, hi = lo + a, hi + b
        top, bottom = 2 * n * n, N * (n + 1) * (2 * n + 1)
        a, b = a * top // bottom, up(b * top, bottom)
        n += 1
    return lo, hi + 2 * b


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------

def recursion_checks():
    bad = []
    for N in range(2, 34):
        state, A, B = [1] * N, 1, 1           # amplitudes times N^(t+1/2), item 0 marked
        for t in range(25):
            if state != [A] + [B] * (N - 1) or A * A + (N - 1) * B * B != N ** (2 * t + 1):
                bad.append((N, t))
            state[0] = -state[0]
            total = sum(state)
            state = [2 * total - N * x for x in state]
            A, B = step(N, A, B)
    check("definition and Theorem 1: sign flip and reflection about the mean of all N amplitudes give "
          "(A_t, B_t), and A_t^2 + (N-1) B_t^2 = N^(2t+1), N = 2..33, t = 0..24", bad, [])
    check("Theorem 1: P(t) = 1/2 for N = 2, t = 0..199",
          [t for t in range(200) if hit(2, t) != Fraction(1, 2)], [])
    th4, th2 = theta_squared(4), theta_squared(2)
    check("enclosures: 3.14159265358979323846 < pi < 3.14159265358979323847, arcsin(1/2) = pi/6 and "
          "arcsin(1/sqrt 2) = pi/4 to 60 decimals",
          (314159265358979323846 * ONE < PI[0] * 10 ** 20, PI[1] * 10 ** 20 < 314159265358979323847 * ONE,
           max(abs(36 * x - y) for x in th4 for y in PI2) * 10 ** 60 < ONE,
           max(abs(16 * x - y) for x in th2 for y in PI2) * 10 ** 60 < ONE), (True,) * 4)


def rationality_checks():
    """2 cos(2 theta) = 2 - 4/N.  D_m(2 cos x) = 2 cos(m x), cleared of denominators."""
    found = {}
    for N in range(3, 121):
        e0, e1, power = 2, 2 * N - 4, N       # N^m D_m(2 - 4/N) for m = 0, 1
        for q in range(1, 241):
            if e1 == 2 * power:
                found.setdefault(N, []).append(q)
            e0, e1, power = e1, (2 * N - 4) * e1 - N * N * e0, power * N
    check("Lemma A: 2 q theta is a multiple of 2 pi only for N = 4 and 6 | q, N = 3..120, q = 1..240",
          found, {4: list(range(6, 241, 6))})


def peak_checks():
    peaks, falls, low, wrong, window = {}, [], [], [], []
    for N in range(3, LIMIT + 1):
        t, A, rising = first_peak(N)
        peaks[N] = t
        if not rising:
            falls.append(N)
        if not A * A > (N - 1) * N ** (2 * t):
            low.append(N)
        lo, hi = theta_squared(N)
        if not (16 * t * t * hi < PI2[0] and PI2[1] < 16 * (t + 1) ** 2 * lo):
            wrong.append(N)
        if not (hi * (5 * N - 2) < 5 * ONE and lo * (3 * N - 1) > 3 * ONE):
            window.append(N)
    span = "N = 3..%d" % LIMIT
    check("Theorem 2: P rises strictly up to t*(N), so a weak drop gives the same t*, " + span, falls, [])
    check("Theorem 2: P(t*) > 1 - 1/N, " + span, low, [])
    check("Theorem 2: t*(N) < pi/(4 theta) < t*(N) + 1, " + span, wrong, [])
    check("Theorem 3(a): N - 2/5 < 1/theta^2 < N - 1/3, " + span, window, [])
    return peaks


def threshold_checks(peaks):
    # exact expansion of the two products in Lemma B, lists of coefficients in u
    def mul(p, q):
        out = [Fraction(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                out[i + j] += a * b
        return out
    F = Fraction
    check("Lemma B: (1+2u/5)(1-u/6)^2 = 1 + u/15 - 19u^2/180 + u^3/90 and "
          "(1+u/3)(1-u/3+2u^2/45) = 1 - u^2/15 + 2u^3/135",
          (mul([F(1), F(2, 5)], mul([F(1), F(-1, 6)], [F(1), F(-1, 6)])),
           mul([F(1), F(1, 3)], [F(1), F(-1, 3), F(2, 45)])),
          ([1, F(1, 15), F(-19, 180), F(1, 90)], [1, 0, F(-1, 15), F(2, 135)]))
    lo, hi = Fraction(PI2[0], ONE), Fraction(PI2[1], ONE)
    check("Theorem 3(b): 16k^2/pi^2 + 1/3 < c_k < 16k^2/pi^2 + 2/5, k = 1..1000",
          [k for k in range(1, 1001) if not (16 * k * k / lo + Fraction(1, 3) < threshold(k)[0]
                                             and threshold(k)[1] < 16 * k * k / hi + Fraction(2, 5))], [])
    # Table 1, from 3.14 < pi < 3.1416 alone, rounded outwards to two decimals
    table = {}
    for k in range(2, 10):
        a = 16 * k * k / Fraction(98697, 10000) + Fraction(1, 3)
        b = 16 * k * k / Fraction(98596, 10000) + Fraction(2, 5)
        table[k] = ((a * 100).__floor__(), -((-b * 100).__floor__()))
    printed = {2: (681, 690), 3: (1492, 1501), 4: (2627, 2637), 5: (4086, 4097), 6: (5869, 5883),
               7: (7976, 7992), 8: (10408, 10426), 9: (13164, 13185)}
    check("Table 1: the bounds for c_2, ..., c_9 that follow from 9.8596 < pi^2 < 9.8697, "
          "3.14^2 = 9.8596 and 3.1416^2 < 9.8697", (table, Fraction(314, 100) ** 2, 31416 ** 2 < 986970000),
          (printed, Fraction(98596, 10000), True))
    check("Table 1: least N with t*(N) >= k for k = 1..9, by the recursion",
          [min(N for N in range(3, 200) if peaks[N] >= k) for k in range(1, 10)],
          [3, 7, 15, 27, 41, 59, 80, 105, 132])
    top = peaks[LIMIT]
    first = {}
    for N, t in peaks.items():
        first.setdefault(t, N)
    check("Theorem 3(b): for k = 2..%d the least N with t*(N) >= k is the least integer above c_k, "
          "all N <= %d" % (top, LIMIT), [k for k in range(2, top + 1) if first.get(k) != least_above(k)], [])
    bad = []
    for k in range(top + 1, 401):
        N = least_above(k)
        if N is None or first_peak(N)[0] != k or first_peak(N - 1)[0] != k - 1:
            bad.append(k)
    check("Theorem 3(b): t* = k at the least integer above c_k and t* = k-1 just below it, "
          "k = %d..400, N up to %d" % (top + 1, least_above(400)), bad, [])
    check("Theorem 3(c): t*(3) = 1 and t*(N+1) - t*(N) is 0 or 1, N < %d" % LIMIT,
          (peaks[3], sorted({peaks[N + 1] - peaks[N] for N in range(3, LIMIT)})), (1, [0, 1]))


def overshoot_checks(peaks):
    over, sizes, undecided = [], set(), []
    for N in range(3, LIMIT + 1):
        k, k2 = isqrt(PI2[0] * N // (16 * ONE)), isqrt(PI2[1] * N // (16 * ONE))
        if k != k2:
            undecided.append(N)
        sizes.add(k - peaks[N])
        if k > peaks[N]:
            over.append(N)
    windows = []
    for k in range(1, peaks[LIMIT] + 2):
        N = up(16 * k * k * ONE, PI2[0])
        if N < threshold(k)[0] and N <= LIMIT:
            windows.append(N)
    check("Remark 1: floor(pi sqrt(N)/4) - t*(N) is 0 or 1, and it is 1 first at N = 26 and next at N = 104",
          (undecided, sizes, over[:2]), ([], {0, 1}, [26, 104]))
    check("Remark 1: it is 1 exactly at the integers in the intervals [16k^2/pi^2, c_k), "
          "%d values of N <= %d" % (len(over), LIMIT), over, windows)


def depth_checks(peaks):
    values = [first_peak(2 ** n)[0] for n in range(2, 23)]
    check("Theorem 4: t*(2^n) for n = 2..22", values,
          [1, 2, 3, 4, 6, 8, 12, 17, 25, 35, 50, 71, 100, 142, 201, 284, 402, 568, 804, 1137, 1608])
    check("Theorem 4: t*(2^n) - n is -1 for n = 2..5, 0 for n = 6 and positive for n = 7..22",
          ([v - n for n, v in zip(range(2, 7), values)], min(v - n for n, v in zip(range(7, 23), values[5:]))),
          ([-1, -1, -1, -1, 0], 1))
    below, equal, above = [], [], []
    for N in range(3, LIMIT + 1):
        d = address_depth(N)
        (below if peaks[N] < d else equal if peaks[N] == d else above).append(N)
    check("Theorem 5: t*(N) < ceil(log2 N) exactly for N in 3..58 and 65..79, N <= %d" % LIMIT,
          runs(below), [(3, 58), (65, 79)])
    check("Theorem 5: t*(N) = ceil(log2 N) exactly for N in 59..64, 80..104, 129..131, N <= %d" % LIMIT,
          runs(equal), [(59, 64), (80, 104), (129, 131)])
    check("Theorem 5: t*(N) > ceil(log2 N) exactly for N in 105..128 and N >= 132, N <= %d" % LIMIT,
          runs(above), [(105, 128), (132, LIMIT)])
    check("Theorem 5: 34 values of N with equality, 64 is the only power of 2 among them",
          (len(equal), [N for N in equal if N & (N - 1) == 0]), (34, [64]))
    check("Theorem 5, induction: 4 * 3 >= 9 + 1, and 2(d+1)^2 - (d+2)^2 = d^2 - 2 > 0 for d = 9..200",
          (4 * 3 >= 9 + 1, all(2 * (d + 1) ** 2 - (d + 2) ** 2 == d * d - 2 > 0 for d in range(9, 201))),
          (True, True))


def certainty_checks():
    hits, mismatch = {}, []
    for N in range(3, 401):
        A, B, full = 1, 1, N
        for t in range(100):
            if (B == 0) != (A * A == full):
                mismatch.append((N, t))
            if B == 0:
                hits.setdefault(N, []).append(t)
            A, B = step(N, A, B)
            full *= N * N
    check("Theorem 6: P(t) = 1 exactly when B_t = 0, and this happens only for N = 4 and t = 1, 4, 7, ..., "
          "N = 3..400, t < 100", (mismatch, hits), ([], {4: list(range(1, 100, 3))}))
    p6, p31 = hit(64, 6), hit(64, 31)
    check("values in section 38.29: t*(64) = 6, P(6) = 133988401^2/2^54 between 0.996 and 0.997, "
          "P(7) < P(6)", (first_peak(64)[0], p6 == Fraction(133988401 ** 2, 2 ** 54),
                          Fraction(996, 1000) < p6 < Fraction(997, 1000), hit(64, 7) < p6), (6, True, True, True))
    check("values in section 38.29: t*(4096) = 50, P(12) < 0.15, P(50) > 0.9999",
          (first_peak(4096)[0], hit(4096, 12) < Fraction(15, 100), hit(4096, 50) > Fraction(9999, 10000)),
          (50, True, True))
    check("Remark 2: the first peak is not the largest value, P(31) > P(6) for N = 64 and "
          "t = 31 is the first time P exceeds P(6)",
          (p31 > p6, next(t for t in range(7, 100) if hit(64, t) > p6)), (True, 31))


def main():
    recursion_checks()
    rationality_checks()
    peaks = peak_checks()
    threshold_checks(peaks)
    overshoot_checks(peaks)
    depth_checks(peaks)
    certainty_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
