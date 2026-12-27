"""Score steps of the endpoints 64^k lcm(1, ..., z) at prime powers.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/prime-power-score-steps.py

Part 1 checks the elementary bounds of section 2 of the note for x >= 10^4.
Part 2 replays the 38 odd proper prime powers 25 <= z <= 10000 with exact
rationals, and the case z = 9.
Part 3 checks the critical-frame formula for K(p) against direct interval
evaluation for the primes 13 <= p < 400, and the example p = 97.
"""

import sys
from fractions import Fraction
from math import gcd, isqrt

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def sigma_ratio(factors):
    """D(n) = sigma(n)/n from a dict prime -> exponent, as a Fraction."""
    out = Fraction(1)
    for p, e in factors.items():
        out *= Fraction(p ** (e + 1) - 1, (p - 1) * p ** e)
    return out


def bits(n):
    return n.bit_length()


def part1():
    def f(n):
        return n - n // 2 - n // 3 - n // 5 + n // 30
    check("Legendre weight takes only the values 0, 1 on one period",
          all(f(n) in (0, 1) for n in range(30)))
    check("Legendre weight has period 30",
          all(f(n + 30) == f(n) for n in range(300)))
    c = arb(2).log() / 2 + arb(3).log() / 3 + arb(5).log() / 5 - arb(30).log() / 30
    check("bracket constant exceeds 0.921", c > arb("0.921"))
    x = arb(10) ** 4
    check("(c - 0.91) x > 5 (1 + ln x) at x = 10^4, and the left side grows faster",
          (c - arb("0.91")) * x > 5 * (1 + x.log()) and c - arb("0.91") > 5 / x)
    check("0.91 ln(0.91 x) > 0.90 ln(x + 1) at x = 10^4 (the difference increases)",
          arb("0.91") * (arb("0.91") * x).log() > arb("0.90") * (x + 1).log())
    harmonic = sum(Fraction(1, n) for n in range(1, 101))
    gamma_upper = arb(harmonic.numerator) / harmonic.denominator - arb(100).log()
    check("gamma < H_100 - ln 100 < 0.583 and e^0.583 < 1.8",
          arb.const_euler() < gamma_upper < arb("0.583") and arb("0.583").exp() < arb("1.8"))
    check("the three exponent conditions for a >= 3 and for a = 2, p >= 101",
          Fraction(91, 100) * 3 * Fraction(2, 3) > Fraction(9, 5)
          and Fraction(91, 100) * 2 * Fraction(100, 101) > Fraction(9, 5)
          and Fraction(90, 100) * Fraction(2, 3) > Fraction(1, 2))


def part2():
    L, factors = 1, {}
    rows = []
    for z in range(2, 10001):
        p = (L * z // gcd(L, z)) // L
        if p > 1:
            if p % 2 and p < z and z >= 25:
                x = z - 1
                b = Fraction(p - 1, p * x)
                D = sigma_ratio(factors)
                B = Fraction(69, 100) * (bits(L) - 1)
                U = Fraction(7, 40) * bits(p ** 4)
                V = Fraction(69, 100) * (bits(int(B)) - 1)
                rows.append((z, b * B * V / U, b * D * B / U))
            L *= p
            factors[p] = factors.get(p, 0) + 1
    check("38 odd proper prime powers with 25 <= z <= 10000", len(rows) == 38)
    first = min(rows, key=lambda r: r[1])
    second = min(rows, key=lambda r: r[2])
    check("min b B V / U = 25392/21875 > 1, attained at z = 25",
          first[0] == 25 and first[1] == Fraction(25392, 21875) and first[1] > 1)
    check("min b D B / U = 6856704/3108875 > 1.8, attained at z = 25",
          second[0] == 25 and second[2] == Fraction(6856704, 3108875)
          and second[2] > Fraction(9, 5))
    # The three rational bounds: Y > B, ln p < U and ln Y > V.
    check("0.69 < ln 2 < 0.70", arb("0.69") < arb(2).log() < arb("0.70"))
    Y, u = arb(840).log(), arb(3).log() / arb(840).log()
    D = sigma_ratio({2: 3, 3: 1, 5: 1, 7: 1})
    check("z = 9: D(840) = 24/7, ln 840 > 6.73, ln ln 840 > 1.90, h/Y < 0.164",
          D == Fraction(24, 7) and Y > arb("6.73") and Y.log() > arb("1.90")
          and u < arb("0.164"))
    t = Fraction(164, 1000)
    alternating = t - t * t / 2 + t ** 3 / 3
    check("z = 9: A < u - u^2/2 + u^3/3 < 0.153 and both inequalities hold",
          alternating < Fraction(153, 1000) and Fraction(190, 100) / 12 > Fraction(153, 1000)
          and Fraction(1, 12) * D > Fraction(9, 5) * Fraction(153, 1000))


def part3():
    ctx.prec = 200
    h = arb(64).log()
    C = arb.const_euler().exp()
    psi = arb(0)
    factors = {}
    agree = True
    bracket = True
    for n in range(2, 400):
        q = next((d for d in range(2, n + 1) if n % d == 0), n)
        m = n
        while m % q == 0:
            m //= q
        if m == 1:
            if prime(n) and n >= 13:
                p = n
                lp = arb(p).log()

                def g(y):
                    return y * ((y.log() / p).exp() - 1) - lp

                lo, hi = arb(p) - lp, arb(p)
                bracket = bracket and g(lo) < 0 < g(hi)
                for _ in range(300):
                    mid = (lo + hi) / 2
                    if g(mid) < 0:
                        lo = mid
                    elif g(mid) > 0:
                        hi = mid
                    else:
                        break
                gap = (lo - psi) / h
                assert (hi - lo) / h < arb(10) ** -30
                K = max(0, 1 + int(gap.floor().unique_fmpz()))

                def rises(k):
                    Y = psi + k * h
                    return (Y.log() / p) - (1 + lp / Y).log()

                direct = next(k for k in range(0, 10**6) if rises(k) > 0)
                agree = agree and direct == K and all(rises(k) < 0 for k in range(K))
            psi += arb(q).log()
            factors[q] = factors.get(q, 0) + 1
        if n == 96:
            psi96, factors96 = psi, dict(factors)
    check("p - ln p < eta_p < p for the primes 13 <= p < 400", bracket)
    check("K(p) formula agrees with the first rising frame for 13 <= p < 400", agree)
    D2 = sigma_ratio({**factors96, 2: factors96[2] + 12})
    check("D(64^2 L_96) equals the rational quoted in the note",
          D2 == Fraction(218632148870780935471104000, 27773350472565787058607521))
    scale = arb(10) ** 8
    out = []
    for k in (1, 2):
        Dk = sigma_ratio({**factors96, 2: factors96[2] + 6 * k})
        Y = psi96 + k * h
        Yp = Y + arb(97).log()
        dS = (arb(98) / 97).log() - (Yp.log().log() - Y.log().log())
        dR = C * (Yp.log() - Y.log()) - arb(Dk.numerator) / Dk.denominator / 97
        out.append((scale * dS, scale * dR))
    check("10^8 (S(pN) - S(N)) in (-19759, -19758) at k = 1 and (32941, 32942) at k = 2",
          -19759 < out[0][0] < -19758 and 32941 < out[1][0] < 32942)
    check("10^8 (R(pN) - R(N)) in (27668, 27669) at k = 2, so K(97) = 2",
          27668 < out[1][1] < 27669)


part1()
part2()
part3()
print(f"PASS {CHECKS} checks")
