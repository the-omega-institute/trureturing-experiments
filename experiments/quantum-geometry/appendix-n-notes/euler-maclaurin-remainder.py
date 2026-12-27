"""Checks for euler-maclaurin-remainder.md.

For s = 1/2 + it, n = ceil(2(|t| + B)) and k = ceil(B) the note proves
|R| <= 8 n^(-1/2) / (2 pi - 1/2) * ((|t| + 2k + 1/2) / (2 pi n))^(2k+1) < 2^(-B-1).
The program checks the last inequality in exact rationals for the two regimes
of the proof, evaluates the bound in ball arithmetic at sample points and
compares it with the actual remainder of the expansion for |t| <= 100.
"""

import sys
from fractions import Fraction as Q
from math import ceil, factorial, prod

from flint import acb, arb, ctx

checks = 0


def check(name, ok):
    global checks
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    checks += 1


# Ratio bounds used in the proof: r = (|t| + 2k + 1/2) / n.
def ratio(t, B):
    n, k = ceil(2 * (abs(t) + B)), ceil(B)
    return Q(abs(t) + 2 * k) + Q(1, 2), n, k


ok_small = all(ratio(t, B)[0] / ratio(t, B)[1] <= 3
               for B in (Q(1, 1000), Q(1, 8), Q(1, 2), Q(1))
               for t in (Q(0), Q(1, 100), Q(1, 2), Q(3, 4), Q(1), Q(7), Q(10**6)))
check("r <= 3 for B <= 1", ok_small)
ok_large = all(ratio(t, B)[0] / ratio(t, B)[1] <= Q(9, 4)
               for B in (Q(1001, 1000), Q(9, 8), Q(2), Q(5, 2), Q(64), Q(10**4))
               for t in (Q(0), Q(1, 100), Q(1), Q(7), Q(10**6)))
check("r <= 9/4 for B > 1", ok_large)
# With pi > 333/106: 8/(2 pi - 1/2) < 1.4, 3/(2 pi) < 0.478, 9/4/(2 pi) < 0.359.
pi_lo = Q(333, 106)
check("prefactor", 8 / (2 * pi_lo - Q(1, 2)) < Q(14, 10))
check("small regime", Q(14, 10) * (3 / (2 * pi_lo)) ** 3 < Q(1, 4)
      and (3 / (2 * pi_lo)) ** 2 < Q(1, 4))
check("large regime", Q(14, 10) * (Q(9, 4) / (2 * pi_lo)) ** 3 < Q(1, 4)
      and (Q(9, 4) / (2 * pi_lo)) ** 2 < Q(1, 4))
check("2^(-2k) <= 2^(-B-1)", all(2 * ceil(B) >= B + 1 for B in (Q(1, 8), Q(1, 2), Q(1), Q(9, 8), Q(2), Q(64))))
# Fourier mass of the periodic Bernoulli function: 2 zeta(q) < 4 for q >= 3.
check("2 zeta(3) < 4", 2 * sum(Q(1, m**3) for m in range(1, 2000)) + Q(1, 2 * 1999**2) < 4)

ctx.prec = 1100
pi = arb.pi()
bound_checks = direct_checks = 0
for bits in (Q(1, 8), 1, Q(9, 8), 2, 8, 32, 64, 128):
    target = arb(2) ** (-arb(str(bits)))
    for t in (0, Q(1, 8), Q(-1, 8), 1, -1, 10, -100, 1000, 10**6, -10**12):
        tq = Q(t)
        n, k = ceil(2 * (abs(tq) + bits)), ceil(bits)
        q = 2 * k + 1
        ta = arb(tq.numerator) / tq.denominator
        s = acb(arb(1) / 2, ta)
        r = (abs(ta) + q - arb(1) / 2) / n
        bound = 8 / (2 * pi - arb(1) / 2) / arb(n).sqrt() * (r / (2 * pi)) ** q
        check(f"bound below target/2 at B={bits}, t={t}", bound < target / 2)
        bound_checks += 1
        if abs(tq) <= 100:
            partial = sum(acb(j) ** (-s) for j in range(1, n))
            tail = n / (s - 1) + arb(1) / 2
            tail += sum(arb.bernoulli(2 * m) / factorial(2 * m) * prod((s + j) / n for j in range(2 * m - 1))
                        for m in range(1, k + 1))
            check(f"remainder at B={bits}, t={t}", abs(s.zeta() - partial - tail * acb(n) ** (-s)) < bound)
            direct_checks += 1
print(f"{bound_checks} bound evaluations, {direct_checks} direct remainders")
print(f"PASS {checks} checks")
