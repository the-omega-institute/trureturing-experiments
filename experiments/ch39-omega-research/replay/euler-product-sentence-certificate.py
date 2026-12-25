"""Checks for the Euler-product form of the canonical sentence in Appendix C.13.1.

Notation.  b(x) is the binary length of x, P(x) = prod_{p <= x} p/(p-1), P_K = P(2^K - 1),
ell(x) = m / 2^b(x) with m the least integer such that x^(2^b(x)) <= 2^m, and
    R_P(x, K):   isqrt(x) * |ell(x) P_K - K P(x)| <= K b(x)^3        (x >= 2, 2^K > x).
eps(y) = (21 log y + 50) / (8 sqrt y) is the bound for |log P(y) - log log y - c_0| that the text
derives for y >= 5000 from |psi(t) - t| <= (7/8) sqrt(t) log(t)^2.

Part 1 (constants for x >= 5000).  It checks eps(5000) < 41/100, 2 sinh(41/100) < (21/10)(41/100),
exp(41/100) < 8/5, 6/5 < (P_22/22) exp(-eps(2^22)) and (P_22/22) exp(eps(2^22)) < 13/10,
(13/10)(21/80) 21 log 2 < 5, (13/10)((21/80) 50 v + 1/40) <= 18 v for v >= 1,
64^2 <= 5000 (so 8/(5 sqrt x) <= 1/40), 2^12 < 5000, and v^2 - 5 v - 18 > 0 from v = 12 on.

Part 2 (finite part).  For 2 <= x < 5000 it checks R_P(x, K) for every K with 2^K > x:
directly for K <= 22, and for K >= 23 at both ends of the interval
(P_22/22) exp(-+(eps(2^22) + eps(2^23))) that contains P_K / K.  The quotient
|ell(x) P_K / K - P(x)| is convex in P_K / K and the bound b(x)^3 / isqrt(x) does not depend on K,
so the two ends suffice.  It counts the pairs it has checked, and it checks that the ratio of the
two sides stays below 116/1000 and is largest at x = 3.

Part 3 (the bounded step of the ladder, no hypothesis).  With the two lines
(2469/2000) K - 8 < P_K < (6173/5000) K + 9 of Appendix C.13.4 and the rate
|P_K'/K' - P_K/K| < (P_K/K) 173/(28 K - 173) (K' > K >= 7), which follows from the ratio inequality
of that appendix through two comparisons of rational functions of K (checked here for
7 <= K <= 4096; the text gives them for every K >= 7), it checks
|ell(x) P_K - K P(x)| < 27 K for all x >= 2 and 2^K > x: for b(x) >= 14 through the two rational
functions of b(x) in the text, which decrease, are evaluated at b(x) = 14 and tend to
(6173/5000)(201/28) < 9; for b(x) <= 13 directly for K <= 22 and at both ends of
(2469/2000 - 8/23, 6173/5000 + 9/23) for K >= 23, where the quotient stays below 6.
On the way it confirms the two lines and the rate on the primes below 2^22.

ell(x) is an exact rational; every other real number is an Arb ball and comparisons use only
certain outcomes.  Run with Python and python-flint 0.9.0:
    python euler-product-sentence-certificate.py"""
from fractions import Fraction as F
from math import isqrt

from flint import arb, ctx

ctx.prec = 200
TOP = 22
X0 = 5000


def ell(x):
    b = x.bit_length()
    q = 1 << b
    y = x**q
    m = y.bit_length() - 1
    if (1 << m) != y:
        m += 1
    return F(m, q)


def ball(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def eps(y):
    y = arb(y)
    return (21 * y.log() + 50) / (8 * y.sqrt())


def products(limit_bits, table_limit):
    """P(x) for 2 <= x < table_limit and P_K for 1 <= K <= limit_bits, as balls."""
    n = 1 << limit_bits
    sieve = bytearray([1]) * n
    sieve[0:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(sieve[i * i :: i]))
    p_of, p_k, acc = {}, {1: arb(1)}, arb(1)
    for x in range(2, n):
        if sieve[x]:
            acc *= arb(x) / arb(x - 1)
        if x < table_limit:
            p_of[x] = acc
        if (x + 1) & x == 0:
            p_k[(x + 1).bit_length() - 1] = acc
    return p_of, p_k


def constants(p_k):
    h = arb(41) / 100
    e22 = eps(1 << 22)
    r22 = p_k[22] / 22
    a_low, a_high = r22 * (-e22).exp(), r22 * e22.exp()
    checks = [
        eps(X0) < h,
        2 * h.sinh() < arb(21) / 10 * h,
        h.exp() < arb(8) / 5,
        a_low > arb(6) / 5,
        a_high < arb(13) / 10,
        arb(13) / 10 * arb(21) / 80 * 21 * arb(2).log() < 5,
        F(13, 10) * (F(21, 80) * 50 + F(1, 40)) <= 18,
        64 * 64 <= X0,
        2**12 < X0,
        12 * 12 - 5 * 12 - 18 > 0 and 2 * 12 - 5 > 0,
    ]
    print("Part 1. eps(5000) =", eps(X0).str(8), " P_22/22 =", r22.str(12), " eps(2^22) =", e22.str(8))
    print("  limit a lies in [%s, %s]" % (a_low.str(8), a_high.str(8)))
    print("  all constants as stated:", all(bool(c) for c in checks))
    return all(bool(c) for c in checks)


def finite_part(p_of, p_k):
    e22, e23 = eps(1 << 22), eps(1 << 23)
    r22 = p_k[22] / 22
    low, high = r22 * (-(e22 + e23)).exp(), r22 * (e22 + e23).exp()
    good, worst, where, pairs = True, arb(0), None, 0
    for x in range(2, X0):
        b, lam, root = x.bit_length(), ball(ell(x)), isqrt(x)
        ratios = [(K, p_k[K] / K) for K in range(b, TOP + 1)] + [(">=23 low", low), (">=23 high", high)]
        for label, r in ratios:
            lhs, rhs = root * abs(lam * r - p_of[x]), arb(b**3)
            good = good and bool(lhs <= rhs)
            pairs += 1
            if where is None or bool(lhs / rhs > worst):
                worst, where = lhs / rhs, (x, label)
    expected = sum(TOP - x.bit_length() + 3 for x in range(2, X0))
    good = good and pairs == expected and where is not None and where[0] == 3 and bool(worst < arb(116) / 1000)
    print("Part 2. for K >= 23 the ratio P_K/K lies in [%s, %s]" % (low.str(8), high.str(8)))
    print("  R_P(x, K) for 2 <= x < 5000 and all K:", good, " pairs", pairs, " largest ratio", worst.str(6), "at (x, K) =", where)
    return good


def bounded_step(p_of, p_k):
    lower, upper, rate = F(2469, 2000), F(6173, 5000), lambda k: F(173, 28 * k - 173)
    lines = all(bool(ball(lower * k - 8) < p_k[k]) and bool(p_k[k] < ball(upper * k + 9)) for k in range(1, TOP + 1))
    rates = all(
        bool(abs(p_k[kk] / kk - p_k[k] / k) < p_k[k] / k * ball(rate(k)))
        for k in range(7, TOP)
        for kk in range(k + 1, TOP + 1)
    )
    d = F(145, 28)  # the constant delta_* of the ratio inequality; 1 + delta_* = 173/28
    passage = all(
        F(k * k) / ((k - 1) * (k - d)) - 1 < rate(k)
        and F(k, k + 1) * (1 - d / (k + 1)) * (1 - F(1, 2**k)) > 1 - rate(k)
        for k in range(7, 4097)
    )

    def above(b):  # bound for ell(x) P_K / K - P(x) when b(x) = b
        return (upper + F(9, b - 1)) * (1 + F(173 * b, 28 * b - 201))

    def below(b):  # bound for P(x) - ell(x) P_K / K when b(x) = b
        return (upper + F(9, b)) * (1 + F(173 * (b - 1), 28 * b - 173))

    tail = above(14) < 27 and below(14) < 27 and upper * F(201, 28) < 9
    # each factor decreases in b; the comparison of consecutive values is a check of that reading
    decreasing = all(above(b) > above(b + 1) and below(b) > below(b + 1) for b in range(14, 400))
    low, high = ball(lower - F(8, 23)), ball(upper + F(9, 23))
    good, worst, where, pairs = True, arb(0), None, 0
    for x in range(2, 1 << 13):
        bits, lam = x.bit_length(), ball(ell(x))
        ratios = [(K, p_k[K] / K) for K in range(bits, TOP + 1)] + [(">=23 low", low), (">=23 high", high)]
        for label, r in ratios:
            d = abs(lam * r - p_of[x])
            good = good and bool(d < 6)
            pairs += 1
            if where is None or bool(d > worst):
                worst, where = d, (x, label)
    expected = sum(TOP - x.bit_length() + 3 for x in range(2, 1 << 13))
    good = good and pairs == expected and where is not None
    print("Part 3. lines and rate on the primes below 2^22:", lines and rates, " rate from the ratio inequality, 7 <= K <= 4096:", passage)
    print("  b(x) >= 14: bounds at b(x) = 14 are %.4f and %.4f, both below 27 and decreasing: %s" % (above(14), below(14), tail and decreasing))
    print("  b(x) <= 13: |ell(x) P_K - K P(x)| < 6 K:", good, " pairs", pairs, " largest value of the quotient", worst.str(6), "at (x, K) =", where)
    return lines and rates and passage and tail and decreasing and good


def main():
    p_of, p_k = products(TOP, 1 << 13)
    first = constants(p_k)
    second = finite_part(p_of, p_k)
    third = bounded_step(p_of, p_k)
    print("RESULT:", "as stated" if first and second and third else "NOT as stated")


if __name__ == "__main__":
    main()
