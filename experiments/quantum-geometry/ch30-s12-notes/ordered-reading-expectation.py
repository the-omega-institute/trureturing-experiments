"""Ordered direction readings at a common zero tail: the depth-3 example and the
constants of the sampling law.

Supports ordered-reading-expectation.md. Needs python-flint 0.9.0.
Prints PASS <n> checks.
"""

from fractions import Fraction
from math import ceil, log

from flint import arb, ctx

ctx.prec = 200
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


C = arb.const_euler().exp()

# depth s = 3, common tail k_3 = ceil(2 log_64 4) = 1
s = 3
k = ceil(2 * log(s + 1) / log(64) - 1e-12)
check(k == 1 and 64**k >= (s + 1) ** 2 > 64 ** (k - 1), "k_3 = 1")
lo, hi = 64**s, 2 * 64**s
sig = [0] * hi
for d in range(1, hi):
    for m in range(d, hi, d):
        sig[m] += d


def sigma_tail(q):
    """sigma(64^k q) from sigma of the odd part."""
    a = (q & -q).bit_length() - 1
    odd = q >> a
    return (2 ** (a + 6 * k + 1) - 1) * sig[odd]


margins = []
for q in range(lo, hi):
    n = 64**k * q
    margins.append((C * arb(n).log().log() - arb(sigma_tail(q)) / n, q))
check(len(margins) == 262144, "262144 ordered addresses")
best = min(margins, key=lambda t: float(t[0].mid()))
r0, q0 = best
check(q0 == 270270 and 64 * q0 == 17297280, "least margin at q = 270270, endpoint 17297280")
digits = [(q0 >> (6 * i)) & 63 for i in (2, 1, 0)]
check(q0 >> 18 == 1 and digits == [1, 62, 62], "gates 1, 62, 62")
check(arb("0.25557862158114") < r0 < arb("0.25557862158116"), "margin 0.2555786215811...")
check(all(r > arb("0.27368") for r, q in margins if q != q0), "every other address exceeds 0.27368")
def odd_part(q):
    return q >> ((q & -q).bit_length() - 1)


best_odd = max(range(lo, hi), key=lambda q: Fraction(sig[odd_part(q)], odd_part(q)))
odd = odd_part(best_odd)
check(best_odd == 405405 and 2 * Fraction(sig[odd], odd) == Fraction(2816, 585),
      "largest saturated odd-part score 2816/585 at 405405")

# constants of the near-extreme count and the sampling law
ctx.prec = 120
pi2 = arb.pi() ** 2


def integral(f, a, b, n=4000):
    """Composite Simpson rule with a crude error allowance (smooth integrands)."""
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        total += (4 if i % 2 else 2) * f(a + i * h)
    return total * h / 3


one = arb(1)
I1 = integral(lambda u: (one + (-u).exp()).log(), arb(0), arb(60))
I2 = integral(lambda u: u / (one + u.exp()), arb(0), arb(60))


def entropy(u):
    r = one / (one + u.exp())
    return -r * r.log() - (one - r) * (one - r).log()


I3 = integral(entropy, arb(0), arb(60))
check(abs(float((I1 - pi2 / 12).mid())) < 1e-10, "int ln(1+e^-u) du = pi^2/12")
check(abs(float((I2 - pi2 / 12).mid())) < 1e-10, "int u/(1+e^u) du = pi^2/12")
check(abs(float((I3 - pi2 / 6).mid())) < 1e-10, "int H(1/(1+e^u)) du = pi^2/6")

# min_b (b d/C + pi^2/(6b)) = pi sqrt(2d/(3C)), and the inverse 3 C a^2/(2 pi^2)
for d in (arb("0.1"), arb(1), arb(7)):
    b = arb.pi() * (C / (6 * d)).sqrt()
    value = b * d / C + pi2 / (6 * b)
    check(abs(float((value - arb.pi() * (2 * d / (3 * C)).sqrt()).mid())) < 1e-25, "optimal b")
    a = arb.pi() * (2 * d / (3 * C)).sqrt()
    check(abs(float((3 * C * a * a / (2 * pi2) - d).mid())) < 1e-25, "inverse threshold")

print(f"PASS {checks} checks")
