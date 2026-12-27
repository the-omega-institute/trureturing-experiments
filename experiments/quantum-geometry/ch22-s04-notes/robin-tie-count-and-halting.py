"""Check the explicit constants of the tie-counting note.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/robin-tie-count-and-halting.py

The proof in the note is written for every depth; this program checks each
numerical inequality it uses and the explicit abstention bound at depth 10.
"""

import sys
from fractions import Fraction
from math import isqrt

from flint import arb, ctx, fmpz

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def main():
    ctx.prec = 200
    c = arb.const_euler().exp()
    h = arb(64).log()
    check("63/(64 C ln64) < 1", 63 / (64 * c * h) < 1)
    check("C < 2, ln 64 < 6, ln 2 > 1/2", c < 2 and h < 6 and arb(2).log() > arb(1) / 2)
    check("128 C ln64 / 63 < 26", 128 * c * h / 63 < 26)
    ok = True
    for t in range(1, 2001):
        two_x = arb(2) * arb(64)**t
        ok = ok and 1 + two_x.log() <= 6 * t + 2 and two_x.log() + h <= 6 * t + 7
    check("for t = 1..2000: 1 + ln(2 * 64^t) <= 6t+2 and ln(2 * 64^t) + ln64 <= 6t+7", ok)
    # the slopes are ln64 < 6 on both sides, so the inequalities persist for all t >= 1
    check("slope ln 64 < 6, so the previous inequalities hold for every t >= 1", h < 6)
    ok = True
    for t in range(1, 2001):
        d = 6 * t + 8
        z0 = 4 * d * d
        ok = ok and arb(z0) >= (6 * t + 2) * (6 * t + 7 + arb(z0).log()) and z0 > 6 * t + 2
    check("for t = 1..2000: z0 = 4(6t+8)^2 violates z < (6t+2)(6t+7+ln z)", ok)
    ok = True
    for t in range(2, 201):
        x = 64**t
        y = 8 * x * (6 * t + 8)**2
        s = isqrt(y - 1) + 1  # ceil(sqrt(Y))
        ok = ok and s * s >= y > (s - 1)**2
        ok = ok and arb(s + 1) > arb(y).log() + h          # uniqueness of the large prime
        ok = ok and y // s <= s                              # Y/S <= S
    check("for t = 2..200: S = ceil(sqrt Y) and S + 1 > ln Y + ln 64", ok)

    t = 10
    x = 64**t
    d = 6 * t + 8
    y = 8 * x * d * d
    s = isqrt(y - 1) + 1
    big_l = y.bit_length() - 1
    sum_part = sum(s // 2**a for a in range(0, s.bit_length()) if 2**a <= s and 52 * 2**a > big_l)
    check(f"t=10: Y = {y}, S = {s}, L = {big_l}", s * s >= y > (s - 1)**2 and 2**big_l <= y < 2**(big_l + 1))
    k_coarse = 3 * s
    check("t=10: the dyadic part of K is at most 2S, so K <= pi(S) + 2S <= 3S",
          sum_part <= 2 * s)
    bound = Fraction(k_coarse * 2**t, x)
    check(f"t=10: 3S * 2^10 / 64^10 = {float(bound):.7f} < 0.000551", bound < Fraction(551, 10**6))
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
