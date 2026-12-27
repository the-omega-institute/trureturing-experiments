"""Checks for gate41-endpoint-steps.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product
from math import cos, pi, sin

from flint import arb, ctx

ctx.prec = 200
C = arb.const_euler().exp()
h = arb(64).log()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def address(frames):
    """Sentinel 1, frames in {0, 21}, then the final gate 41."""
    P = 1
    for g in frames:
        P = 64 * P + g
    return 64 * P + 41


# 1. 21 | N, and N/21 - 64 S does not depend on the last s frames
ok = True
for t in range(1, 8):
    for s in range(0, t + 1):
        for prefix in product((0, 21), repeat=t - s):
            consts = set()
            for tail in product((0, 1), repeat=s):
                N = address(list(prefix) + [21 * e for e in tail])
                S = sum(e * 64**j for j, e in enumerate(reversed(tail)))
                ok &= N % 21 == 0
                consts.add(N // 21 - 64 * S)
            ok &= len(consts) == 1
check(ok, "N = 0 mod 21 and N/21 = 64 S + c(prefix) for t <= 7")

# 2. the 2^r values 64 S' with r = floor(log_64 p) are distinct mod p
primes = [p for p in range(13, 64**3) if all(p % d for d in range(2, int(p**0.5) + 1))]
ok = True
for p in primes:
    r = 0
    while 64 ** (r + 1) <= p:
        r += 1
    vals = {(64 * sum(e * 64**j for j, e in enumerate(w))) % p for w in product((0, 1), repeat=r)}
    ok &= len(vals) == 2**r
check(ok, "Pr(p | N) <= 2^-floor(log_64 p) <= 2 p^(-1/6) for 13 <= p < 64^3")

# 3. a prime above 64^s divides at most one completion
ok = True
for s in (1, 2):
    for prefix in ((), (21,), (0, 21, 21)):
        Ns = [address(list(prefix) + [21 * e for e in w]) for w in product((0, 1), repeat=s)]
        for i in range(len(Ns)):
            for j in range(i + 1, len(Ns)):
                d = abs(Ns[i] - Ns[j])
                ok &= d % (21 * 64) == 0 and d // (21 * 64) < 64**s
check(ok, "completions differ by 21*64 times a number below 64^s")

# 4. exact law of (S mod q, parity) against the Fourier bound
for q, s in ((15, 3000), (33, 12000)):
    rho = max(max(abs(cos(pi * k / q)), abs(sin(pi * k / q))) for k in range(1, q))
    counts = {(0, 0): 1}
    for j in range(s):
        step = pow(64, j, q)
        new = {}
        for (r, par), c in counts.items():
            for e in (0, 1):
                key = ((r + e * step) % q, par ^ e)
                new[key] = new.get(key, 0) + c
        counts = new
    dev = max(abs(Fraction(counts.get((r, par), 0), 2**s) - Fraction(1, 2 * q))
              for r in range(q) for par in (0, 1))
    check(rho < 1 and float(dev) <= rho**s < 1e-5, f"(S mod {q}, parity) within rho^s of uniform, s = {s}")

# 5. the thresholds theta_k increase and grow by at most a factor 64
ok = True
for y in (h, 3 * h, 100 * h, 3000 * h):
    th = [arb(64) / 63 * 64**k * C * (1 + h / (y + k * h)).log() for k in range(12)]
    for k in range(11):
        ratio = th[k + 1] / th[k]
        ok &= bool(ratio > 1) and bool(ratio < 64)
check(ok, "1 < theta_(k+1)/theta_k < 64")


# 6. at concrete depths the minimum sits at k+1 and k+1+A
def min_index(y, D, K=40):
    """Index of the unique minimum of k -> C ln(y + k h) - (2 - 64^-k) D, checked for all
    y in the interval y (an arb ball), or None if a sign is not decided."""
    signs = []
    for k in range(K):
        inc = C * (1 + h / (y + k * h)).log() - arb(63) / 64 * arb(64) ** (-k) * D
        if inc > 0:
            signs.append(1)
        elif inc < 0:
            signs.append(-1)
        else:
            return None
    if 1 not in signs or -1 in signs[signs.index(1):]:
        return None
    return signs.index(1)


DH = Fraction(1)
for p, e in ((3, 13), (5, 8), (7, 7), (11, 6)):
    DH *= Fraction(p ** (e + 1) - 1, (p - 1) * p**e)
DH = arb(DH.numerator) / DH.denominator
ok = True
for t in (2860, 10**4, 10**6):
    k = 0
    while (arb(64) * C / 63) * 64**k / t < DH:
        k += 1
    b = (arb(64) * C / 63) * 64**k / t
    check(bool(b < 64 * DH), f"b in [D(H), 64 D(H)) at t = {t}")
    lo, hi = (t + 1) * h, (t + 1) * h + arb(2).log() + arb(1) / 64**t
    yb = lo.union(hi)
    for A in (1, 2, 3):
        for D in (2 * b * 1.0001, 2.9999 * b):
            ok &= min_index(yb, D) == k + 1
        for D in (2 * 64**A * b * 1.0001, 2.9999 * 64**A * b):
            ok &= min_index(yb, D) == k + 1 + A
check(ok, "D(N) in (2b, 3b) puts the minimum at k+1, D(N) in 64^A (2b, 3b) at k+1+A")

print(f"PASS {checks} checks")
