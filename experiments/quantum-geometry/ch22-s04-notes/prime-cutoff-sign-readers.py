"""Sign certificates for the endpoints 64^k lcm(1, ..., z) from integer quotients.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/prime-cutoff-sign-readers.py

Part 1 checks the integer-quotient sieve of power moments and the bound on
the logarithmic sums it yields. Part 2 encloses the two absolute scores at
z = 4153. Part 3 checks the bracket for the critical root eta_p and the
fixed-precision reader at p = 101.
"""

import sys
from fractions import Fraction
from math import comb, isqrt

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def primes_up_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [p for p in range(n + 1) if sieve[p]]


def power_sum(v, k):
    """sum_{n=2}^{v} n^k exactly, by the telescoping recursion of the note."""
    # S_j(v) = sum_{n=1}^v n^j from (v+1)^{j+1} - 1 = sum_i C(j+1, i) S_i(v).
    sums = []
    for j in range(k + 1):
        total = (v + 1) ** (j + 1) - 1 - sum(comb(j + 1, i) * sums[i] for i in range(j))
        sums.append(total // (j + 1))
    return sums[k] - 1


def quotient_sieve(z, K):
    """M[k][v] = sum of p^k over primes p <= v, for every distinct v = z // i."""
    values = sorted({z // i for i in range(1, isqrt(z) + 1)} | {i for i in range(1, isqrt(z) + 1)})
    table = [{v: power_sum(v, k) for v in values} for k in range(K + 1)]
    updates = 0
    for p in primes_up_to(isqrt(z)):
        for v in reversed(values):
            if v < p * p:
                break
            updates += 1
            for k in range(K + 1):
                table[k][v] -= p ** k * (table[k][v // p] - table[k][p - 1])
    return values, table, updates


def part1():
    for z in (64, 1000, 4153):
        values, table, _ = quotient_sieve(z, 6)
        primes = primes_up_to(z)
        ok = all(table[k][v] == sum(p ** k for p in primes if p <= v)
                 for k in range(7) for v in values)
        check(f"sieve moments match direct prime sums for z = {z}, 0 <= k <= 6", ok)
    z = 4153
    K = 4 * z.bit_length() + 8
    values, table, _ = quotient_sieve(z, K)
    upper = Fraction(0)
    ctx.prec = 300
    log = lambda q: arb(q).log()
    theta_upper = arb(0)
    U = z
    while U >= 2:
        low = U // 2
        # sum over primes in (U/2, U] of sum_{k<=K} w^k / k with w = 1 - p/U.
        series = Fraction(0)
        for k in range(1, K + 1):
            moment = sum(comb(k, j) * Fraction(-1, U) ** j * (table[j][U] - table[j][low])
                         for j in range(k + 1))
            series += moment / k
        count = table[0][U] - table[0][low]
        theta_upper += count * log(U) - arb(series.numerator) / series.denominator
        U = low
    primes = primes_up_to(z)
    theta = sum(log(p) for p in primes)
    gap = theta_upper - theta
    check("block expansion bounds theta(4153) from above within z 2^-K / (K + 1)",
          gap > -arb(10) ** -60 and gap < arb(z) / 2 ** K / (K + 1))
    # Row updates of the sieve against z^{3/4}.
    ratios = []
    for z in (10 ** 4, 10 ** 6, 10 ** 8):
        _, _, updates = quotient_sieve(z, 0)
        ratios.append(updates / z ** 0.75)
    check("sieve row updates stay below z^(3/4) for z = 10^4, 10^6, 10^8",
          all(r < 1 for r in ratios))


def score(z, k, prec=400):
    ctx.prec = prec
    primes = primes_up_to(z)
    psi = arb(0)
    odd = Fraction(1)
    s = 0
    for p in primes:
        a = 1
        while p ** (a + 1) <= z:
            a += 1
        psi += a * arb(p).log()
        if p == 2:
            s = a
        else:
            odd *= Fraction(p ** (a + 1) - 1, (p - 1) * p ** a)
    Y = psi + k * arb(64).log()
    m = s + 6 * k
    D = (2 - arb(2) ** (-m)) * arb(odd.numerator) / odd.denominator
    return (D / (arb.const_euler().exp() * Y.log())).log()


def part2():
    s0, s1 = score(4153, 0) * 2 ** 39, score(4153, 1) * 2 ** 39
    check("2^39 S(4153, 0) in [-1200712259, -1200712258]", -1200712259 <= s0 <= -1200712258)
    check("2^39 S(4153, 1) in [-1200477463, -1200477462]", -1200477463 <= s1 <= -1200477462)
    check("both scores are negative (positive Robin margins) and S rises by one frame",
          s0 < 0 and s1 < 0 and s1 > s0)


def part3():
    ctx.prec = 200

    def f(y, p):
        return y * ((y.log() / p).exp() - 1)

    ok = True
    for p in primes_up_to(200000):
        if p < 13:
            continue
        l = arb(p).log()
        ok = ok and f(p - l / 2, p) < l < f(p - l / 2 + 1, p)
    check("p - ln p / 2 < eta_p < p - ln p / 2 + 1 for all primes 13 <= p < 200000", ok)
    l = arb(13).log()
    check("analytic bounds at p = 13: (l^2/p) e^(l/p) + l/(2p) < 1 and l^2 < 2p",
          (l * l / 13) * (l / 13).exp() + l / 26 < 1 and l * l < 26 and arb(13) > arb(1).exp() ** 2)
    # Reader at p = 101 with k = 3 and the rational outputs of the note.
    psi100 = sum(a * arb(p).log() for p, a in
                 ((p, max(e for e in range(1, 8) if p ** e <= 100)) for p in primes_up_to(100)))
    Y = psi100 + 3 * arb(64).log()
    A, B, u = Fraction(213, 2), Fraction(1705, 16), Fraction(37, 8)
    T = 101 - u / 2
    check("p = 101, k = 3: Y in [213/2, 1705/16], ln 101 <= 37/8 < ln 101 + 1/4, T = 1579/16",
          arb(A.numerator) / A.denominator < Y < arb(B.numerator) / B.denominator
          and B - A < Fraction(1, 4) and arb(101).log() <= arb(37) / 8 < arb(101).log() + arb(1) / 4
          and T == Fraction(1579, 16))
    Y4 = Y + arb(64).log()
    check("the reader accepts (B > T), and S indeed rises at frame 4",
          B > T and (Y4.log() / 101) - (1 + arb(101).log() / Y4).log() > 0)


part1()
part2()
part3()
print(f"PASS {CHECKS} checks")
