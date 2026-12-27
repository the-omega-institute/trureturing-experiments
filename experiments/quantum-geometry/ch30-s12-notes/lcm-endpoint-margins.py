"""Robin margins at the LCM endpoints of the record {0,1},{0,2}.

Supports lcm-endpoint-margins.md. Needs python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction

from flint import arb, ctx

ctx.prec = 256
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def primes(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(n + 1) if sieve[i]]


def lcm_exponents(q):
    out = {}
    for p in primes(q):
        a = 1
        while p ** (a + 1) <= q:
            a += 1
        out[p] = a
    return out


def to_arb(x):
    return arb(x.numerator) / x.denominator


C = arb.const_euler().exp()
LN2 = arb(2).log()

# The four compatible addresses of the record {0,1},{0,2}.
addresses = sorted({4096 + 64 * a + b for a in (1, 8) for b in (2, 16)})
check(addresses == [4162, 4176, 4610, 4624], "four addresses")

margin, score = {}, {}
for q in addresses:
    exps = lcm_exponents(q)
    a = exps[2]
    y = sum(e * arb(p).log() for p, e in exps.items())       # ln L_q
    d = Fraction(1)
    for p, e in exps.items():
        d *= Fraction(p ** (e + 1) - 1, p**e * (p - 1))      # D(L_q) exactly
    d_odd = to_arb(d / Fraction(2 ** (a + 1) - 1, 2**a))

    def R(k):
        return C * (y + 6 * k * LN2).log() - d_odd * (2 - arb(2) ** (-(a + 6 * k)))

    # J(L_q) = 1: the first step descends and every later step ascends.
    # For k >= 1 the step is at least 6C ln2/(y+6(k+1)ln2) - d_odd 2^(-a-6k) 63/64,
    # and the ratio g(k) of the second term to the first decreases by a factor
    # below 2/64 per step, so g(1) < 1 settles all k >= 1.
    check(R(1) < R(0), f"{q}: first zero frame lowers the margin")
    g1 = d_odd * arb(2) ** (-(a + 6)) * 63 / arb(64) * (y + 12 * LN2) / (6 * C * LN2)
    check(g1 < 1, f"{q}: every later zero frame raises the margin")
    margin[q] = R(0)
    score[q] = (to_arb(d) / (C * y.log())).log()

check(lcm_exponents(4162) == lcm_exponents(4176), "L_4162 = L_4176")
check(all(m > 0 for m in margin.values()), "four positive margins")
check(arb("0.0310812") < margin[4610] < arb("0.0310814"), "R(L_4610)")
check(margin[4162] > arb("0.0323729") and margin[4624] > arb("0.0310975"), "extreme margins")
check([q for q in addresses if margin[q] < arb("0.03109")] == [4610], "only 4610 below 0.03109")
check(all(score[4610] > score[q] for q in addresses if q != 4610), "unique maximum of S")

for q in addresses:
    print(q, "R(L_q) =", margin[q].str(10), " S =", score[q].str(10))
print(f"PASS {checks} checks")
