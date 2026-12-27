"""Checks for sieve-rays-512.md. Standard library only. Prints PASS <n> checks.

Addresses of 512 frames that pass the odd lcm(1..216) sieve and share a prefix
with one of the six geometric minimal paths, and a margin bound on their rays.
"""
from fractions import Fraction
from math import exp, isqrt, lcm, log

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


T = 512
z = 8 * (T.bit_length() - 1) ** 3 // 27
check(z == 216, "z = floor(8 floor(log2 512)^3 / 27) = 216")
M = lcm(*range(1, z + 1))
while M % 2 == 0:
    M //= 2
check(M.bit_length() == 299, "the odd part of lcm(1..216) has 299 bits")

digits = (6, 9, 18, 24, 33, 36)


def window(d, s):
    """Multiples of M among the addresses whose first 512 - s frames all equal d."""
    scale = 64 ** (T - s)
    prefix = scale + d * ((scale - 1) // 63)
    width = 64 ** s
    left = prefix * width
    return range(left + (-left) % M, left + width, M)


check(all(len(window(d, 49)) == 0 for d in digits), "no sieve address shares 463 frames with a path")
counts = [len(window(d, 50)) for d in digits]
check(counts == [4, 4, 4, 4, 3, 3], "4, 4, 4, 4, 3, 3 sieve addresses share 462 frames")
addresses = [h for d in digits for h in window(d, 50)]
check(len(set(addresses)) == 22, "22 distinct addresses")


def frames(h):
    out = []
    while h >= 64:
        out.append(h % 64)
        h //= 64
    return h, out[::-1]


ok_shape = True
for d in digits:
    for h in window(d, 50):
        lead, fr = frames(h)
        ok_shape &= lead == 1 and len(fr) == T and all(x == d for x in fr[:462]) and fr[462] != d
check(ok_shape, "each has sentinel 1, 512 frames, exactly 462 leading frames equal to its path digit")

primes = [p for p in range(2, 10001) if all(p % q for q in range(2, isqrt(p) + 1))]
check(len(primes) == 1229, "1229 primes up to 10000")
worst = Fraction(0)
for h in addresses:
    rest = h
    known = Fraction(1)
    for p in primes:
        pw = 1
        while rest % p == 0:
            rest //= p
            pw *= p
        if p != 2:
            known *= Fraction(p * pw - 1, (p - 1) * pw)
    J = 0
    while 10001 ** (J + 1) <= rest:
        J += 1
    bound = 2 * known * Fraction(10001, 10000) ** J
    worst = max(worst, bound)
check(worst < Fraction(97, 10), "2 D_0 (10001/10000)^J < 97/10 for all 22 addresses")
check(3072 * log(2) > 2048 and 11 * log(2) > 22 / 3 and exp(0.5772156649) > 1.75, "ln ln 64^512 > 22/3 and e^gamma > 7/4")
check(Fraction(7, 4) * 11 * Fraction(2, 3) == Fraction(77, 6) and Fraction(77, 6) - Fraction(97, 10) == Fraction(47, 15), "77/6 - 97/10 = 47/15")
print(f"PASS {checks} checks")
