"""Checks for running-divisor-maximum.md (python-flint 0.9.0). Prints PASS <n> checks.

The finite inequalities used in the proofs, and the convergence of the
explicit products behind the limits.
"""
from math import exp, log
from flint import arb, ctx

ctx.prec = 120
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(10 ** 6)
C = arb.const_euler().exp()

# e^x <= 1 + 2x on [0, 1]: convex, equal at 0, and e < 3 at 1.
check(all(exp(k / 1000) <= 1 + 2 * k / 1000 for k in range(1001)) and arb(1).exp() < 3, "e^x <= 1 + 2x for 0 <= x <= 1")

# Chebyshev psi(z) <= 1.04 z up to 10^6 (Rosser-Schoenfeld give 1.03883 z for all z > 0).
def psi(z):
    return sum(log(p) * int(log(z) / log(p) + 1e-9) for p in PR if p <= z)


ok = all(psi(z) <= 1.04 * z for z in [10, 30, 100, 300, 1000, 3000, 10 ** 4, 10 ** 5, 10 ** 6])
check(ok, "psi(z) <= 1.04 z at nine points from 10 to 10^6")

# Trial success bound: 2^{-9r} >= T^{-0.3} once ln T >= 44, with r <= 1 + psi(z)/ln 64 and z = ln T / 10.
ok = all(9 * log(2) * (1 + 1.03883 * (lnT / 10) / log(64)) <= 0.3 * lnT for lnT in [44 + k for k in range(10000)])
check(ok, "9 r ln 2 <= 0.3 ln T for ln T >= 44 (checked to ln T = 10043; the gap grows linearly)")

# Small-prime loss: 1 / prod_{p<=z} (1 - p^{-1-floor(log_p z)}) <= (1 - 1/z)^{-pi(z)} -> 1.
vals = []
for z in [10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]:
    ps = [p for p in PR if p <= z]
    exact = arb(1)
    for p in ps:
        e = 0
        while p ** (e + 1) <= z:
            e += 1
        exact *= 1 - arb(p) ** (-e - 1)
    bound = (1 - arb(1) / z) ** len(ps)
    vals.append((exact > bound, float(1 / bound)))
check(all(v[0] for v in vals) and 1.0816 < vals[-1][1] < 1.0817, "loss factor between 1 and (1-1/z)^{-pi(z)} = exp((1+o(1))/ln z), which is 1.08166 at z = 10^6")

# D(lcm(1..z)) / (C ln z) approaches 1.
ratios = []
for z in [10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]:
    lnD = arb(0)
    for p in PR:
        if p > z:
            break
        e = 0
        while p ** (e + 1) <= z:
            e += 1
        lnD += ((arb(p) ** (e + 1) - 1) / ((p - 1) * arb(p) ** e)).log()
    ratios.append(lnD.exp() / (C * arb(z).log()))
check(all(abs(float(r) - 1) < 0.02 for r in ratios[1:]) and abs(float(ratios[-1]) - 1) < 0.002, "D(lcm(1..z))/(e^gamma ln z) = %s" % [round(float(r), 5) for r in ratios])

# Mertens between z and w: prod_{z<p<=w} p/(p-1) against ln w / ln z.
z, w = 1000, 10 ** 6
pr = arb(1)
for p in PR:
    if z < p <= w:
        pr *= arb(p) / (p - 1)
check(abs(float(pr / (arb(w).log() / arb(z).log())) - 1) < 0.01, "prod_{1000<p<=10^6} p/(p-1) = %.5f, ln w/ln z = 2" % float(pr))

# Bits of the modulus at a = 1: log2 lcm(1..z) / log2 e^z = psi(z)/z -> 1.
s = psi(10 ** 6)
check(abs(s / 10 ** 6 - 1) < 0.002, "psi(10^6)/10^6 = %.5f" % (s / 10 ** 6))
print(f"PASS {checks} checks")
