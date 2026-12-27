"""Two-frame test with a frame gap chosen from the address alone.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/two-frame-ratio-test.py

The program implements the integer frame choice of the note, checks that
the normalized score strictly falls from m to 64^k m for every m in
(5040, 30000], checks the trial-division enclosure of the odd divisor ratio,
and reruns the example m = 5042.
"""

import random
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


def choose_frame(m, h):
    """Integer k with x+1 <= k <= x+3, x = (Y/h)(Y^alpha - 1)."""
    b = m.bit_length()
    e = (m & -m).bit_length() - 1
    alpha = arb(1) / (2**(e + 1) - 1)
    y = arb(m).log()
    width = arb(1) / (16 * b * b)

    def g(z):
        return (z * h / y).log1p() - alpha * y.log()

    left, right = 0, b * b
    if not (g(arb(left)) < 0 and g(arb(right)) > 0):
        raise AssertionError("end signs")
    while right - left > 1:
        mid = (left + right) // 2
        value = g(arb(mid))
        if value.rad() > width.mid():
            raise AssertionError("enclosure too wide")
        if value < 0:
            left = mid
        elif value > 0:
            right = mid
        else:
            return mid + 2, alpha, y
    return right + 1, alpha, y


def trial_bounds(m):
    """Rational bounds on D(odd m) from trial division up to B = b ceil(sqrt b)."""
    b = m.bit_length()
    big_b = b * (1 + isqrt(b - 1))
    u = m // (m & -m)
    p_known = Fraction(1)
    base = 3
    while base <= big_b and base * base <= u:
        power = 1
        while u % base == 0:
            u //= base
            power *= base
        if power > 1:
            p_known *= Fraction(base * power - 1, (base - 1) * power)
        base += 2
    if u == 1:
        return p_known, p_known
    low = p_known * Fraction(u + 1, u)
    if base * base > u:
        return low, low
    j = (u.bit_length() - 1) // (big_b.bit_length() - 1)
    return low, p_known * Fraction(big_b + 1, big_b)**j


def next_prime(n):
    n |= 1
    while not fmpz(n).is_prime():
        n += 2
    return n


def main():
    ctx.prec = 300
    c = arb.const_euler().exp()
    h = arb(64).log()
    bad = double = 0
    for m in range(5041, 30001):
        k, alpha, y = choose_frame(m, h)
        x = (y / h) * ((alpha * y.log()).exp() - 1)
        if not (k >= x + 1 and k <= x + 3 and x < m.bit_length()**2):
            bad += 1
            continue
        n0, n1 = fmpz(m), fmpz(64)**k * m
        l0, l1 = c * arb(n0).log().log(), c * arb(n1).log().log()
        d0, d1 = arb(n0.divisor_sigma(1)) / n0, arb(n1.divisor_sigma(1)) / n1
        if not d1 / l1 < d0 / l0:
            bad += 1
        if (l1 - d1) < (l0 - d0):
            double += 1
            if not (l0 - d0 < 0 and l1 - d1 < 0):
                bad += 1
    check("m in (5040, 30000]: x+1 <= k <= x+3, x < b^2, and D/L strictly falls from m to 64^k m", bad == 0)
    check("m in (5040, 30000]: no absolute double descent (all margins positive)", double == 0)

    rng = random.Random(20261227)
    bad = 0
    samples = [(m, Fraction(int(fmpz(m).divisor_sigma(1)), m)) for m in range(3, 20000, 2)]
    for bits in (40, 80, 160):
        for _ in range(100):
            p = next_prime(rng.getrandbits(bits) | (1 << (bits - 1)))
            q = next_prime(rng.getrandbits(bits) | (1 << (bits - 1)))
            a, b = rng.randrange(4), rng.randrange(3)
            if p == q:
                continue
            m = 3**a * 5**b * p * q
            true = (Fraction(3**(a + 1) - 1, 2 * 3**a) * Fraction(5**(b + 1) - 1, 4 * 5**b)
                    * Fraction(p + 1, p) * Fraction(q + 1, q))
            samples.append((m, true))
    for m, true in samples:
        lo, hi = trial_bounds(m)
        if not lo <= true <= hi:
            bad += 1
    check(f"trial-division enclosure contains D(odd m) for {len(samples)} test inputs", bad == 0)

    k, alpha, y = choose_frame(5042, h)
    check("m = 5042: v_2 = 1, alpha = 1/3, the rule selects frame 4", k == 4 and (5042 & -5042) == 2)
    n0, n1 = fmpz(5042), fmpz(64)**4 * 5042
    r0 = c * arb(n0).log().log() - arb(n0.divisor_sigma(1)) / n0
    r1 = c * arb(n1).log().log() - arb(n1.divisor_sigma(1)) / n1
    check("m = 5042: the absolute margin rises from frame 0 to frame 4", r1 > r0)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
