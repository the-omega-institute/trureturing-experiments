"""Checks for erased-window-readers.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from math import gcd
from random import Random

from flint import arb, ctx, fmpz

ctx.prec = 200
C = arb.const_euler().exp()
LN64 = arb(64).log()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def sigma(n):
    return int(fmpz(n).divisor_sigma(1))


def odd(n):
    return n // (n & -n)


def v2(n):
    return (n & -n).bit_length() - 1


def H(n):
    o = odd(n)
    return Fraction(2 * sigma(o), o)


def D(n):
    return Fraction(sigma(n), n)


def a(x):
    return arb(x.numerator) / x.denominator


def margin(n):
    return C * arb(n).log().log() - a(D(n))


def gt(x, y):
    return bool(x > y)


# the two constants for delta = 1/1024
delta = arb(1) / 1024
e_low = (-2 * delta / C).exp()
lam_plus = 1 - (1 - e_low).sqrt()
check(gt(lam_plus, arb("0.96689411")) and gt(arb("0.96689412"), lam_plus),
      "lambda(2-lambda) = exp(-2 delta/C) at lambda = 0.966894110...")
check(gt(arb("0.99890401"), e_low) and gt(e_low, arb("0.99890400")), "exp(-2 delta/C) = 0.998904005...")

# the three-frame pair (10,39,13), (10,39,55)
q, q2 = 64**3 + 10 * 64**2 + 39 * 64 + 13, 64**3 + 10 * 64**2 + 39 * 64 + 55
check((q, q2) == (305613, 305655), "addresses of the two gate words")
check(q == 3**4 * 7**3 * 11 and q2 == 3 * 5 * 7 * 41 * 71, "factorizations")
gap = abs(a(H(q) - H(q2))) + C * (arb(q2).log() / arb(q).log()).log()
check(gt(arb("0.001797976"), gap) and gt(arb(2) / 1024, arb("0.001797976")),
      "every zero-tail reading differs by less than 0.001797976 < 2/1024")
r0, r1 = margin(q), margin(64 * q)
s0, s1 = margin(q2), margin(64 * q2)
check(gt(r1, arb("1.25271807")) and gt(arb("1.25271809"), r1), "R(64 q) in (1.25271807, 1.25271809)")
check(gt(s1, arb("1.25449735")) and gt(arb("1.25449737"), s1), "R(64 q') in (1.25449735, 1.25449737)")
check(gt(r0, r1) and gt(s0, s1), "k = 0 is higher on both rays")
low2 = [C * (arb(64**2 * u).log()).log() - a(H(u)) for u in (q, q2)]
check(all(gt(x, arb("1.61")) for x in low2), "C log log(64^2 u) - H(u) > 1.61 bounds every k >= 2")
check(gt(arb("1.253"), r1) and gt(s1, arb("1.253")), "the two minima lie on both sides of 1.253")

# a known last gate fixes the valuation
check(all(v2(64 * b + 40) == 3 for b in range(1, 5000)), "q = 64 b + 40 has v2(q) = 3")
check(all(D(64 * b + 40) == Fraction(15, 16) * H(64 * b + 40) for b in range(1, 300)),
      "D(q) = (15/16) H(q), the supremum of D on the zero tail")
check(all(D(64**k * (64 * 7 + 40)) == (1 - Fraction(1, 2 ** (3 + 6 * k + 1))) * H(64 * 7 + 40) for k in range(5)),
      "D(64^k q) = (1 - 2^(-v2(q)-6k-1)) H(q)")

# H(q) H(q') = H(g) H(l) for the odd gcd and lcm
rng = Random(11605)
ok = True
for _ in range(400):
    x, y = rng.randrange(1, 10**7), rng.randrange(1, 10**7)
    g = gcd(odd(x), odd(y))
    l = odd(x) * odd(y) // g
    ok &= H(x) * H(y) == H(g) * H(l)
check(ok, "H(q) H(q') = H(gcd) H(lcm) of the odd parts")

# truncating the exponents of lcm(1..w) at w costs at most 3/sqrt(w)
primes = [p for p in range(2, 20001) if all(p % d for d in range(2, int(p**0.5) + 1))]
worst = arb(0)
ok = True
for w in list(range(4, 400)) + list(range(400, 20001, 97)):
    total = arb(0)
    for p in primes:
        if p > w:
            break
        e = 1
        while p ** (e + 1) <= w:
            e += 1
        total += arb(1) / arb(p) ** (e + 1)
    ok &= bool(total < 3 / arb(w).sqrt())
check(ok, "sum over p <= w of p^(-e_p-1) < 3/sqrt(w) for the sampled w in [4, 20000]")

# label tables: the truncated table maximizes the least same-bin ratio
def beta(j):
    return 1 - Fraction(1, 2 ** (j + 1))


def partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


for k in (0, 1):
    B = 5
    best = {}
    for part in partitions(list(range(B + 1))):
        worst_ratio = min((beta(min(b) + 6 * k) / beta(max(b) + 6 * k) for b in part), default=Fraction(1))
        n = len(part)
        if worst_ratio > best.get(n, (Fraction(-1), 0))[0]:
            best[n] = (worst_ratio, 1)
        elif worst_ratio == best[n][0]:
            best[n] = (worst_ratio, best[n][1] + 1)
    ok = all(best[n][0] == beta(n - 1 + 6 * k) / beta(B + 6 * k) and best[n][1] == 1 for n in range(2, B + 1))
    check(ok, f"k={k}, values 0..5: the optimum with N bins is beta(N-1)/beta(5), attained by one table")
check([beta(n - 1 + 6 * 0) / beta(5) for n in (2, 3, 4)] == [Fraction(16, 21), Fraction(8, 9), Fraction(20, 21)],
      "the optima 16/21, 8/9, 20/21 for 2, 3, 4 bins")
check(all(beta(n - 2 + 6 * k) / beta(n - 1 + 6 * k) < beta(n - 1 + 6 * k) for n in range(2, 12) for k in range(4)),
      "beta(N-2)/beta(N-1) < beta(N-1)")
check([1 - Fraction(1, 2**n) for n in (1, 2, 4)] == [Fraction(1, 2), Fraction(3, 4), Fraction(15, 16)],
      "critical powers 1/2, 3/4, 15/16 for 1, 2, 4 labels without zero frames")

print(f"PASS {checks} checks")
