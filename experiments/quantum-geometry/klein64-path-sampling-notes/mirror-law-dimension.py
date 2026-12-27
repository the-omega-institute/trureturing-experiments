"""Finite replay for mirror-law-dimension.md.

f_0(t) = (1-t)/2 and f_1(t) = 1/(2-t) act on [0, 1] and are chosen independently with probability
1/2.  With mu the law of the limit point, lambda = (log 2)/2 + integral of log(2-t) d mu(t) and
s = (log 2)/lambda.

Exact rational end points and outward rounding, standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/mirror-law-dimension.py
"""

import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


LEVEL = 16
SCALE = 10 ** 24
DOWN = Context(prec=40, rounding=ROUND_FLOOR)
UP = Context(prec=40, rounding=ROUND_CEILING)


@lru_cache(maxsize=None)
def log_bounds(n):
    """Integers a <= SCALE*log(n) <= b.  Decimal.ln is correctly rounded, so its neighbours enclose."""
    value = DOWN.ln(Decimal(n))
    low = DOWN.multiply(DOWN.next_minus(value), Decimal(SCALE))
    high = UP.multiply(UP.next_plus(value), Decimal(SCALE))
    return int(low.to_integral_value(rounding=ROUND_FLOOR)), int(high.to_integral_value(rounding=ROUND_CEILING))


def log_fraction(x):
    (a, b), (c, d) = log_bounds(x.numerator), log_bounds(x.denominator)
    return a - d, b - c


def f(digit, t):
    return (1 - t) / 2 if digit == 0 else 1 / (2 - t)


# Part 1: the statements about words, for all words up to length 9 ----------------

good_ratio = good_step = good_distortion = True
for n in range(1, 10):
    for word in product((0, 1), repeat=n):
        c, d = 0, 1                               # denominator c t + d of the composition
        for digit in word:                        # the new digit acts innermost
            before = F(c + d, d)
            c, d = (-c, c + 2 * d) if digit == 0 else (-d, c + 2 * d)
            v = F(c + d, d)
            good_step &= v == (2 / (1 + before) if digit == 0 else before / (1 + before))
        good_ratio &= F(1, n + 1) <= v <= 2
        good_distortion &= all(F(1, n + 1) <= v / (1 + (v - 1) * F(i, 4)) ** 2 <= n + 1 for i in range(5))
check("the end-point ratio v becomes 2/(1+v) or v/(1+v), for all words up to length 9", good_step)
check("1/(n+1) <= v <= 2 for all of them", good_ratio)
check("v/(1+(v-1)t)^2 lies in [1/(n+1), n+1]", good_distortion)
good = True
for n in range(1, 40):
    x = F(0)
    for _ in range(n):
        x = f(1, x)
    good &= x == F(n, n + 1) and f(0, x) == F(1, 2 * (n + 1))
check("f_1^n([0,1]) = [n/(n+1), 1] and f_0 f_1^n([0,1]) = [0, 1/(2(n+1))] for n < 40", good and f(1, F(1)) == 1)
check("the first digits 1, 0 cut [1/2, 1] at f_1(1/2) = 2/3", f(1, F(1, 2)) == F(2, 3) and f(0, F(0)) == f(1, F(0)) == F(1, 2))

# Part 2: the certificate at level 16 ----------------------------------------------

points = [F(0), F(1)]
for _ in range(LEVEL):
    points = [f(0, x) for x in reversed(points)] + [f(1, x) for x in points[1:]]
count = 2 ** LEVEL
check("the 65536 intervals of level 16 have increasing end points from 0 to 1",
      len(points) == count + 1 and points[0] == 0 and points[-1] == 1 and all(x < y for x, y in zip(points, points[1:])))
bounds = [log_fraction(2 - x) for x in points]
low2, high2 = log_bounds(2)
lam_low = (F(low2, 2) + F(sum(a for a, _ in bounds[1:]), count)) / SCALE
lam_high = (F(high2, 2) + F(sum(b for _, b in bounds[:-1]), count)) / SCALE
s_low, s_high = F(low2, SCALE) / lam_high, F(high2, SCALE) / lam_low
check("0.76278035855478 <= lambda <= 0.76279093514141",
      F("0.76278035855478") <= lam_low < lam_high <= F("0.76279093514141"))
check("0.90869876479517 <= s <= 0.90871136466234", F("0.90869876479517") <= s_low < s_high <= F("0.90871136466234"))
check("0.9086987 < s < 0.9087114 < 1", F("0.9086987") < s_low < s_high < F("0.9087114") < 1)
width = lam_high - lam_low
check("the width of the enclosure of lambda is 2^-16 log 2 up to 10^-20", abs(width - F(low2, SCALE * count)) < F(1, 10 ** 20))

print("PASS %d checks" % CHECKS)
