"""Checks for algebraic-limit-cutoff.md (python-flint 0.9.0).

The abstention condition of the rational endpoint reader, the gaps for the
rational limits 1, 2 and 4/3, and an explicit cutoff for u = sqrt(2) from
the lower bound of Mignotte and Waldschmidt (1978).
"""
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 200
checks = 0


def ok(cond, what):
    global checks
    if not cond:
        raise SystemExit("FAIL: " + what)
    checks += 1


a = Fr(128, 63)
# 1. Abstention: |t - f_M(u_t)| <= E_t (prefix-reader note) and |f_M(u_t) - f_M(u)| <= (6at+1)64^-t.
E = lambda t: Fr(128 * 6 * t * (100 * (6 * t + 1) ** 2 + 1), 63 * 8 ** t)
ok(all(E(t) + (6 * a * t + 1) / Fr(64) ** t <= Fr(10 ** 5 * t ** 3, 8 ** t) for t in range(1, 401)),
   "abstention bound 10^5 t^3 8^-t on 1..400")
ok(Fr(768, 63) * 4901 + 14 < 10 ** 5 and all(100 * (6 * t + 1) ** 2 + 1 <= 4901 * t * t for t in range(1, 50)),
   "the same bound for all t >= 1: (768/63)*4901 + 14 < 10^5")

# 2. u = 1 and u = 2.
ok(all((63 * t - 128 * 64 ** j) % 7 != 0 for t in range(1, 200) for j in range(4)), "63t != 128M (7 does not divide 128M)")
ok(all((378 * t + 63 - 384 * 64 ** j) % 6 == 3 for t in range(1, 200) for j in range(4)), "378t + 63 - 384M = 3 mod 6")

# 3. u = 4/3: alpha = 32/21, alpha*64^j = 11/21 mod 1, b = log_64(4/3).
alpha = Fr(128, 63) / Fr(4, 3)
ok(alpha == Fr(32, 21) and all((alpha * 64 ** j) % 1 == Fr(11, 21) for j in range(8)), "orbit of alpha*64^j mod 1 is {11/21}")
b = (arb(4) / 3).log() / arb(64).log()
delta = arb(11) / 21 - b                  # distance of alpha*M - b to the nearest integer
ok(delta > arb(0.45) and delta < arb(0.46), "gap delta in (0.45, 0.46)")
ok(Fr(10 ** 5 * 10 ** 3, 8 ** 10) < Fr(45, 100) and all(Fr(10 ** 5 * t ** 3, 8 ** t) < Fr(45, 100) for t in range(10, 200)),
   "no abstention for u = 4/3 from depth 10 on")

# 4. u = sqrt(2): an explicit Mignotte-Waldschmidt cutoff.
# alpha = 64 sqrt2/63, minimal polynomial 3969 X^2 - 8192; beta = alpha M - t has
# 3969 X^2 + 7938 t X + 3969 t^2 - 8192 M^2 with M < 6t.
from math import gcd
ok(gcd(3969, 8192) == 1 and Fr(64 * 64 * 2, 63 * 63) * 3969 == 8192, "3969 X^2 - 8192 is the primitive minimal polynomial of 64 sqrt2/63")
Hbeta = lambda t: max(7938 * t, 3969 * t * t + 8192 * 36 * t * t)
ok(all(Hbeta(t) <= 298881 * t * t for t in range(1, 1000)), "H(beta) <= 298881 t^2")
D = 2
lnA1 = arb(64).log()                       # A1 = 64 bounds H(64) = 64 and exp|log 64|
lnA2 = arb(1).exp()                        # A2 = e^e bounds H(sqrt2) = 2 and exp|log sqrt2|
K = 5 * 10 ** 10 * D ** 4 * lnA1 * lnA2


def T1(t):                                 # with B = 298881 t^2 >= max(H(beta), e^D, e^e)
    return (arb(298881) * t * t).log() + lnA1.log() + lnA2.log() + 1   # Log D bounded by 1


def margin(t):
    return t * arb(8).log() - K * T1(t) ** 2 - 3 * arb(t).log() - (arb(10 ** 5) * arb(64).log()).log()


t0 = 2 ** 56
ok(T1(1) > arb(5) / 2 and margin(t0) > 0 and not (margin(t0 // 2) > 0), "cutoff 2^56 for u = sqrt(2), and not 2^55")
# margin' = ln 8 - (4K T1 + 3)/t > 0 for t >= t0 because (4K T1(t) + 3)/t decreases there.
ok(arb(8).log() - (4 * K * T1(t0) + 3) / t0 > 0, "the margin increases from 2^56 on")
print("PASS %d checks" % checks)
