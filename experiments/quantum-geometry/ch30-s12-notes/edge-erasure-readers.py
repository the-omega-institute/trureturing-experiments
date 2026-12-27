"""Checks for edge-erasure-readers.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from math import log

from flint import arb, ctx, fmpz

ctx.prec = 180
C = arb.const_euler().exp()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def D(n):
    return Fraction(int(fmpz(n).divisor_sigma(1)), n)


def raw(n):
    d = D(n)
    return C * arb(n).log().log() - arb(d.numerator) / d.denominator


def candidates(visible, s, t):
    """Addresses of depth t whose t - s middle frames equal the visible word."""
    n = t - s
    w = 0
    for g in visible:
        w = 64 * w + g
    out = set()
    for j in range(s + 1):
        r = s - j
        for a in range(64**j):
            for b in range(64**r):
                out.add((64**j + a) * 64 ** (n + r) + w * 64**r + b)
    return out


q = 64**3 + 17 * 64**2 + 13 * 64 + 32
check(q == 332640, "gates 17|13|32 give 332640")
truth = raw(q)
check(bool(abs(truth - arb("0.16521747213")) < arb("1e-11")), "R(332640) = 0.16521747213...")
reading = arb(169) / 1024
check(bool(abs(reading - truth) < arb(1) / 1024), "169/1024 is within 1/1024 of R(332640)")
for visible, nearest, bound in (((17, 13), 332670, "1.77600358"), ((13, 32), 455520, "0.96836080")):
    cand = candidates(visible, 1, 3)
    check(len(cand) == 128 and q in cand, f"{visible}: 128 distinct parents including 332640")
    gaps = {c: abs(raw(c) - truth) for c in cand if c != q}
    best = min(gaps, key=lambda c: float(gaps[c].mid()))
    check(best == nearest and bool(gaps[best] > arb(bound)), f"{visible}: nearest alternative {nearest}, gap > {bound}")
    check(all(bool(gaps[c] > gaps[best]) for c in gaps if c != best), f"{visible}: the nearest alternative is unique")
    check(all(bool(abs(raw(c) - reading) > arb(1) / 1024) for c in cand if c != q),
          f"{visible}: the reading 169/1024 excludes every other parent")

# the eliminated form E = A 64^(n+r1) - B does not depend on the visible word
ok = True
for (j1, a1, j2, a2, r1, r2, b1, b2) in ((1, 5, 0, 0, 0, 1, 0, 7), (2, 100, 1, 3, 0, 1, 0, 50), (1, 63, 1, 0, 1, 0, 40, 0)):
    n = 7
    for w in (0, 12345, 64**7 - 1):
        q1 = (64**j1 + a1) * 64 ** (n + r1) + w * 64**r1 + b1
        q2 = (64**j2 + a2) * 64 ** (n + r2) + w * 64**r2 + b2
        if r1 < r2:
            q1, q2 = q2, q1
            j1, a1, j2, a2, r1, r2, b1, b2 = j2, a2, j1, a1, r2, r1, b2, b1
        A = 64**j1 + a1 - 64**j2 - a2
        B = 64 ** (r1 - r2) * b2 - b1
        ok &= q1 - 64 ** (r1 - r2) * q2 == A * 64 ** (n + r1) - B
check(ok, "q1 - 64^(r1-r2) q2 = A 64^(n+r1) - B for every visible word")

# a prime P with (2/5 | P) = -1 never divides 125*64^d - 50
def legendre(a, p):
    return pow(a % p, (p - 1) // 2, p)


ps = [p for p in range(3, 620) if all(p % d for d in range(2, int(p**0.5) + 1)) and p != 5
      and legendre(2 * pow(5, -1, p), p) == p - 1]
check(len(ps) == 59 and ps[:4] == [7, 11, 17, 19], "59 primes up to 619 with 2/5 a nonresidue, starting 7, 11, 17, 19")
check(all((125 * pow(64, d, p) - 50) % p for p in ps for d in range(1, 2 * 619)), "none divides 125*64^d - 50")
prod = Fraction(1)
for p in ps:
    prod *= Fraction(p - 1, p)
check(Fraction(48950073, 10**8) < prod < Fraction(48950074, 10**8), "their product of (1-1/P) lies in (0.48950073, 0.48950074)")

print(f"PASS {checks} checks")
