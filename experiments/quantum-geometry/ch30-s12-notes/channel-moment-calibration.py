"""Checks for channel-moment-calibration.md (Python standard library). Prints PASS <n> checks.

Exact values of the product-moment limits 6 sum_{d | odd(u)} d^-3, the
finite-modulus identity behind them, and the separations that make the
gate identification robust to the stated reading errors.
"""
from fractions import Fraction as F
from math import gcd, pi

checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def odd(n):
    while n % 2 == 0:
        n //= 2
    return n


def v2(n):
    a = 0
    while n % 2 == 0:
        n //= 2
        a += 1
    return a


def Fv(u):
    o = odd(u)
    return 6 * sum(F(1, d ** 3) for d in range(1, o + 1) if o % d == 0)


def lcm(a, b):
    return a * b // gcd(a, b)


# Finite-modulus identity: averaging over parents b mod 315 the truncated divisor sums
# of 64b+s and 64b+v equals the double sum over divisors a, c of 315 with gcd(a,c) | s-v.
M = 315
divs = [d for d in range(1, M + 1) if M % d == 0]
ok = True
for s in range(64):
    for v in range(s + 1, 64):
        lhs = F(0)
        for b in range(M):
            x, y = 64 * b + s, 64 * b + v
            lhs += sum(F(1, a) for a in divs if x % a == 0) * sum(F(1, c) for c in divs if y % c == 0)
        lhs /= M
        rhs = sum(F(1, a * c * lcm(a, c)) for a in divs for c in divs if (v - s) % gcd(a, c) == 0)
        ok &= lhs == rhs
check(ok, "for all 2016 pairs of gates the residue average modulo 315 equals the divisor double sum")

# The constant: 4 zeta_odd(2)^2 / zeta_odd(4) = 4 (pi^2/8)^2 / (pi^4/96) = 6.
check(F(4) * F(1, 64) / F(1, 96) == 6, "4 (1/8)^2 / (1/96) = 6, the pi^4 cancelling")
coprime_sum = sum(F(1, (a * b) ** 2) for a in range(1, 400, 2) for b in range(1, 400, 2) if gcd(a, b) == 1)
check(abs(float(coprime_sum) - 1.5) < 0.01, "sum over coprime odd a, b of (ab)^-2 approaches 3/2 (partial %.5f)" % float(coprime_sum))

check(Fv(26 - 8) == F(1514, 243) and Fv(8 - 1) == 6 * (1 + F(1, 343)), "gates 8, 26 give 1514/243; gates 1, 8 give 6(1 + 7^-3)")

# Identification of the odd part by the 32 values F(h), h odd <= 63.
vals = sorted((Fv(h), h) for h in range(1, 64, 2))
gap, h1, h2 = min((vals[i + 1][0] - vals[i][0], vals[i][1], vals[i + 1][1]) for i in range(31))
check(len({x for x, _ in vals}) == 32 and gap == F(129612, 46617130799) and {h1, h2} == {59, 61},
      "the 32 values are distinct; the closest are h = 59, 61 with gap 129612/46617130799")
mu = pi ** 2 / 4
eps = 2.0 ** -22
check(2 * mu * eps + eps ** 2 < 1.17655e-6 < 1.39017e-6 < float(gap) / 2, "2 mu eps + eps^2 < 1.17655e-6 < half the gap (1.39017e-6) for eps = 2^-22")

# Means of the raw margins: mu (1 - 2^-a-1) for a = 0..5, and at least 127 mu/128 for the zero gate.
means = [mu * (1 - 2.0 ** (-a - 1)) for a in range(6)] + [127 * mu / 128]
check(abs(min(means[i + 1] - means[i] for i in range(6)) - mu / 128) < 1e-12 and mu / 128 > 2 * eps and mu / 128 > 2 / 1024,
      "neighbouring mean levels differ by at least mu/128 = 0.01928, above 2 eps and above 2/1024")

# Calibration from one actual path: templates by 2-adic valuation group.
delta = 1 / 1024
gaps = {}
pairs = {}
for a in [4, 3, 2, 1, 0]:
    group = [s for s in range(1, 64) if v2(s) == a]
    known = [0] + [s for s in range(1, 64) if v2(s) > a]
    T = {s: [Fv(s)] + [x for h in known for x in (Fv(64 * h + s), Fv(64 * s + h))] for s in group}
    best = None
    for i in range(len(group)):
        for j in range(i + 1, len(group)):
            d = max(abs(x - y) for x, y in zip(T[group[i]], T[group[j]]))
            if best is None or d < best[0]:
                best = (d, group[i], group[j])
    gaps[a], pairs[a] = best[0], best[1:]
check(float(gaps[4]) > 0.22689 and float(gaps[3]) > 0.06847 and float(gaps[2]) > 0.04801 and float(gaps[1]) > 0.02466 and float(gaps[0]) > 0.02642,
      "template separations by group a = 4..0: %s" % [round(float(gaps[a]), 5) for a in [4, 3, 2, 1, 0]])
check(gaps[1] == F(243604035036, 9875424261703) and pairs[1] == (2, 62) and min(gaps.values()) == gaps[1],
      "the closest pair overall is gates 2, 62 with separation 243604035036/9875424261703")
err = 4 * mu * delta + 4 * delta ** 2
check(err < 0.009643 < 0.0123338 < float(gaps[1]) / 2, "noisy product-mean error 4 mu delta + 4 delta^2 = %.7f < half the least separation" % err)
check([s for s in range(1, 64) if v2(s) == 5] == [32], "32 is the only gate of valuation five")
print(f"PASS {checks} checks")
