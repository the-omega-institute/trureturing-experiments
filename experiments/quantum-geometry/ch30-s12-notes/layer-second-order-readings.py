"""Second-order readings of a layer: the finite odd-primorial sieve and constants.

Supports layer-second-order-readings.md. Needs python-flint 0.9.0.
Prints PASS <n> checks.
"""

from fractions import Fraction
from math import isqrt

from flint import arb, ctx

ctx.prec = 200
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def odd_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [p for p in range(3, limit + 1) if sieve[p]]


PRIMES = odd_primes(5000)
H, E = [1], [Fraction(2)]
for p in PRIMES:
    H.append(H[-1] * p)
    E.append(E[-1] * Fraction(p, p - 1))
    if H[-1] > 2**800:
        break


def index_at_most(z):
    lo, hi = 0, len(H) - 1
    assert H[hi] > z
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if H[mid] <= z:
            lo = mid
        else:
            hi = mid - 1
    return lo


def sieve_terms(s, w):
    top = 64**s
    i_n = index_at_most(top)
    n = H[i_n]
    Z = 64**w - 1
    G = isqrt(n * Z)
    T = (2 * top - 1) * n
    terms = []
    for i in range(index_at_most(min(G, n)) + 1):
        terms.append(E[i] * E[index_at_most(T // H[i])] / E[i_n])
    return terms


# the maximum is always the edge term
edge_ok = True
for s in range(3, 65):
    for w in range(1, s + 1):
        terms = sieve_terms(s, w)
        edge_ok &= max(terms) == terms[-1]
check(edge_ok, "B_{s,w} is attained at the largest admissible H_i for 3 <= s <= 64, 1 <= w <= s")

C = arb.const_euler().exp()
reference = C * (64 * arb(64).log()).log()
B21 = max(sieve_terms(64, 21))
B22 = max(sieve_terms(64, 22))
low = Fraction(2733863992457, 274877906944)
check(B21 < Fraction(9944, 1000) < Fraction(9945, 1000) < low, "B_{64,21} < 9.944 < 9.945 < rational reference")
check(arb(low.numerator) / low.denominator <= reference, "rational reference <= e^gamma ln(64 ln 64)")
check(B22 > Fraction(9969, 1000), "B_{64,22} > 9.969")
monotone = all(max(sieve_terms(64, w)) <= max(sieve_terms(64, w + 1)) for w in range(1, 64))
check(monotone, "B_{64,w} is nondecreasing in w")

# constants
gamma = arb.const_euler()
beta = 2 + gamma - (4 * arb.pi()).log()
check(arb("0.0461914179") < beta < arb("0.0461914180"), "beta = 2 + gamma - ln(4 pi) = 0.0461914179...")
robin = C * (2 * arb(2).sqrt() - 2 - beta)
check(arb("1.3932") < robin < arb("1.3933"), "C(2 sqrt 2 - 2 - beta) = 1.3932...")
check(abs(float((robin - C * (2 * arb(2).sqrt() - 4 - gamma + (4 * arb.pi()).log())).mid())) < 1e-40,
      "equals Robin's constant e^gamma(2 sqrt 2 - 4 - gamma + ln 4 pi)")
mu = 2 * C * (arb(2).sqrt() - 1)
check(arb("1.4754") < mu < arb("1.4755"), "mu = 2C(sqrt 2 - 1) = 1.4754...")

# the expansion ln(Y-D) ln(Y+D) / ln Y = ln Y - r^2 (1 + 1/ln Y) + O(r^4), r = D/Y
for Y in (arb(10) ** 6, arb(10) ** 9, arb(10) ** 12):
    D = 3 * Y ** arb("0.75")
    r = D / Y
    lhs = (Y - D).log() * (Y + D).log() / Y.log()
    rhs = Y.log() - r * r * (1 + 1 / Y.log())
    check(abs(float((lhs - rhs).mid())) < 5 * float((r**4).mid()), "second-order expansion of the three logarithms")

print(f"PASS {checks} checks")
