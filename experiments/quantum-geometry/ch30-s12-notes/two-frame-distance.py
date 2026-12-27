"""Checks for two-frame-distance.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product

from flint import arb, ctx, fmpz

ctx.prec = 200
C = arb.const_euler().exp()
h = arb(64).log()
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def v2(n):
    return (n & -n).bit_length() - 1


def x_of(n):
    Y = arb(n).log()
    alpha = arb(1) / (2 ** (v2(n) + 1) - 1)
    return Y / h * ((alpha * Y.log()).exp() - 1)


def frame_distance(n):
    """The integer bisection rule: returns an integer k with x + 1 <= k <= x + 3."""
    Y = arb(n).log()
    alpha = arb(1) / (2 ** (v2(n) + 1) - 1)
    b = n.bit_length()
    tol = arb(1) / (16 * b * b)

    def g(z):
        return (1 + z * h / Y).log() - alpha * Y.log()

    lo, hi = 0, b * b
    assert g(lo) < 0 and g(hi) > 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        value = g(mid)
        if abs(value) < tol:
            return mid + 2
        if value > tol:
            hi = mid
        elif value < -tol:
            lo = mid
        else:
            return mid + 2
    return hi + 1


parent = 64**3
cases = {7: ("62.54", "62.55", 64), 56: ("0.824", "0.825", 2), 1: ("62.54", "62.55", 64), 8: ("0.824", "0.825", 2)}
for digit, (lo, hi, k) in cases.items():
    n = 64 * parent + digit
    x = x_of(n)
    check(bool(x > arb(lo)) and bool(x < arb(hi)), f"x({n}) in ({lo}, {hi})")
    check(frame_distance(n) == k, f"k({n}) = {k}")
    # the relative ratio falls: Delta L > alpha L, so (D + Delta D)/(L + Delta L) < D / L
    Y = arb(n).log()
    alpha = arb(1) / (2 ** (v2(n) + 1) - 1)
    D = arb(int(fmpz(n).divisor_sigma(1))) / n
    L = C * Y.log()
    dD = D * alpha * (1 - arb(64) ** (-k))
    dL = C * (1 + k * h / Y).log()
    check(bool(dL > alpha * L) and bool((D + dD) / (L + dL) < D / L), f"the Robin ratio falls from {n} to 64^{k} n")

# the divisor-ratio increment for k appended zero gates
ok = True
for n in (12, 40, 64**4 + 56, 3 * 2**7):
    for k in (1, 2, 5):
        a = v2(n)
        lhs = Fraction(int(fmpz(64**k * n).divisor_sigma(1)), 64**k * n) - Fraction(int(fmpz(n).divisor_sigma(1)), n)
        rhs = Fraction(int(fmpz(n).divisor_sigma(1)), n) * Fraction(1, 2 ** (a + 1) - 1) * (1 - Fraction(1, 64**k))
        ok &= lhs == rhs
check(ok, "Delta D = D alpha (1 - 64^-k) with alpha = 1/(2^(v_2+1) - 1)")

# cube markers: Bloch vectors ((-1)^x1, (-1)^x2, (-1)^x3)/sqrt 3
def bloch(x):
    return tuple(1 - 2 * ((x >> (2 - i)) & 1) for i in range(3))


check(all(bloch(0)[i] == -bloch(7)[i] for i in range(3)), "rows 000 and 111 have antipodal markers")
overlap = Fraction(1, 2) * (1 + Fraction(sum(a * b for a, b in zip(bloch(0), bloch(1))), 3))
check(overlap == Fraction(2, 3), "rows 000 and 001: squared overlap 2/3")
helstrom = (1 + (1 - arb(2) / 3).sqrt()) / 2
check(bool(abs(helstrom - (1 + 1 / arb(3).sqrt()) / 2) < arb(10) ** -50), "Helstrom success (1 + 1/sqrt 3)/2")
check(bool(abs((1 - overlap.numerator ** 0.5 / overlap.denominator ** 0.5) - 0.18350341907227) < 1e-12),
      "unambiguous success 1 - sqrt(2/3) = 0.1835034...")

print(f"PASS {checks} checks")
