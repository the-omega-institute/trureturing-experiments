"""Checks for independent-frame-peaks.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product

from flint import arb, ctx

ctx.prec = 120
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


# a subdigit is the centre (3 for every label) or corner k (label i reads (k + i) mod 3)
CHOICES = ("c", 0, 1, 2)


def read(choice, label):
    return 3 if choice == "c" else (choice + label) % 3


check(all(sorted(read(x, i) for x in CHOICES) == [0, 1, 2, 3] for i in range(3)),
      "each label reads a uniform base-4 subdigit")
check(all(not (read(x, i) == 0 and read(x, j) == 0) for x in CHOICES for i in range(3) for j in range(3) if i != j),
      "two labels never read 0 at the same subdigit")

# the boundary case L = 7, Delta = 1: seven subdigits at depth t, ten at depth t + 1
L = 7


def hit(value):
    return value % 2**L == 0 and (value >> L) % 64 != 0


def value(word, label):
    v = 0
    for x in word:
        v = 4 * v + read(x, label)
    return v


single = sum(hit(value(w, 0)) for w in product(CHOICES, repeat=7))
check(Fraction(single, 4**7) == Fraction(63, 64) / 2**L, "p_t = (63/64) 2^-L for L = 7")

prefixes = [w for w in product(CHOICES, repeat=7) if hit(value(w, 0))]
counts = []
for delta in range(3):
    n = 0
    for w in prefixes:
        for tail in product(CHOICES, repeat=3):
            n += hit(value(w + tail, delta))
    counts.append(n)
check(counts == [0, 0, 126], "double hits by cyclic difference 0, 1, 2 are 0, 0, 126")
p = Fraction(63, 64) / 2**L
check(Fraction(126, 4**10) == Fraction(128, 63) * p * p, "the bound (128/63) p_t p_(t+1) is attained")

# F(16 h) > 64
h = arb(64).log()
y = 16 * h
check(bool(1 + 63 * y.log() / (64 * (1 + h / y).log()) > 64), "F(16 ln 64) > 64")

# integral of 2^-u over [0, 1) and the Poisson numbers
check(bool(abs((1 - arb(2) ** -1) / arb(2).log() - 1 / (2 * arb(2).log())) < arb("1e-30")),
      "the mean of 2^-u is 1/(2 ln 2)")
check(bool(abs(1 - (-arb(3)).exp() - arb("0.950213")) < arb("1e-6")), "1 - e^-3 = 0.950213...")

print(f"PASS {checks} checks")
