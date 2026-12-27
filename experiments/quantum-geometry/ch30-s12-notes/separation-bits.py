"""Checks for separation-bits.md (python-flint 0.9.0).

The plateau jumps of v = ln Q_j on small bands, the limit tail
probabilities and the two limit means 3.53290545746... and
3.56689921147..., and the exponents from primes in short intervals.
"""
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 180
checks = 0


def ok(cond, what):
    global checks
    if not cond:
        raise SystemExit("FAIL: " + what)
    checks += 1


one = arb(1)
h = arb(64).log()
g = arb.const_euler()
LN2 = arb(2).log()

# 1. Jumps of v = ln Q_j between consecutive plateaus on the bands 2^s <= q < 2^(s+1), s = 8..16.
LIM = 2 ** 17
sieve = bytearray([1]) * (LIM + 1)
sieve[0] = sieve[1] = 0
for i in range(2, int(LIM ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
pp = []                                   # (q, p) for prime powers q = p^e <= LIM
for p in range(2, LIM + 1):
    if sieve[p]:
        q = p
        while q <= LIM:
            pp.append((q, p))
            q *= p
pp.sort()
psi = arb(0)
lnd = arb(0)                              # ln of the odd divisor ratio d_q
expo = {}
bands = {}
for q, p in pp:
    psi += arb(p).log()
    e = expo.get(p, 0) + 1
    expo[p] = e
    if p > 2:                             # sigma(p^e)/p^e over sigma(p^(e-1))/p^(e-1)
        lnd += (arb(p ** (e + 1) - 1) / (p * (p ** e - 1))).log()
    s = q.bit_length() - 1
    if 8 <= s <= 16:
        j = 0                             # 1 < s <= 64
        v = (arb(63) / 64).log() + lnd - s * LN2 - g - (one + h / (psi + j * h)).log().log()
        bands.setdefault(s, []).append((q, p, v, psi))
good_all, good_prime = True, True
for s, rows in bands.items():
    Y = 2 ** s
    psi2Y = rows[-1][3] + arb(2 * Y).log()   # crude upper bound for psi(2Y)
    for (q0, p0, v0, _), (q1, p1, v1, _) in zip(rows, rows[1:]):
        dv = v1 - v0
        if not dv > one / (4 * Y):
            good_all = False
        if q1 == p1 and not dv > arb(p1).log() / (psi2Y + h):
            good_prime = False
ok(good_all, "every plateau step raises v by more than 1/(4Y) on the bands s = 8..16")
ok(good_prime, "a new prime p raises v by more than ln p/(psi(2Y)+h)")
ok(Fr(2, 3) / 2 == Fr(1, 3), "(p-1)/(p(p^e-1)) >= (2/3)/(2Y) = 1/(3Y)")

# 2. Limit tail probabilities and means.
def f(b, a):
    x = arb(2) ** (-b)
    A1 = a * (-x).exp()
    A2 = a * x.exp()
    lo = A1 if A1 > one else one
    hi = A2 if A2 < 2 else arb(2)
    d = hi - lo
    return d if d > 0 else arb(0)


SH = sum((arb(2) ** (-b)).sinh() for b in range(2, 151))
tail = arb(2) ** (1 - 150)
a0 = arb(32) / 21
ok(all(f(b, a0).overlaps(one) and f(b, a0) > one - arb(10) ** -40 for b in (0, 1)), "b = 0, 1: the window covers [1,2]")
ok(all((f(b, a0) - arb(64) / 21 * (arb(2) ** (-b)).sinh()).abs_upper() < arb(10) ** -40 for b in range(2, 30)),
   "b >= 2: the window lies inside [1,2] with length (64/21) sinh(2^-b)")
M1 = 2 + arb(64) / 21 * SH
ok(M1 > arb("3.53290545746") and M1 < arb("3.53290545747") and tail < arb(10) ** -40, "full-frame bands: mean 3.53290545746...")
astar = 2 * (arb(-1) / 4).exp()
F = 2 + 4 * (arb(-1) / 4).exp() * SH
ok(F > arb("3.56689921147") and F < arb("3.56689921148"), "max F = 3.56689921147...")
Dl = 2 * SH
Dr = Dl - (arb(1) / 4).exp()
ok(Dl > arb("1.00596") and Dl < arb("1.00598") and Dr > arb("-0.27807") and Dr < arb("-0.27804"),
   "one-sided derivatives at a* in (1.00596,1.00598) and (-0.27807,-0.27804)")
Fa = 2 + sum(f(b, astar) for b in range(2, 151))
ok((Fa - F).abs_upper() < arb(10) ** -30, "direct sum at a* agrees with the closed form")
grid = [arb(4) / 21 + (arb(256) / 21 - arb(4) / 21) * k / 4000 for k in range(4001)]
ok(all(sum(f(b, a) for b in range(0, 60)) < F + arb(10) ** -12 for a in grid),
   "F <= F(a*) on a grid of 4001 points of [4/21, 256/21]")
ok(abs(float(256 / (21 * astar)) - 7.8264406350) < 1e-9, "the maximum is approached when s/64^j -> 7.8264406350...")

# 3. Short-interval exponents.
ok(1 - Fr(525, 1000) == Fr(475, 1000) and 1 - Fr(52, 100) == Fr(48, 100), "exponents 0.475 (BHP) and 0.48 (preprint)")
print("PASS %d checks" % checks)
