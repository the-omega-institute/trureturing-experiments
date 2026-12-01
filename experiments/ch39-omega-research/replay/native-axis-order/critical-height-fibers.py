"""Enumerate primitive rational splits of total half-angle pi/4 by their exact reverse denominator."""

from collections import Counter
from math import gcd, isqrt


def predicted_count(height):
    if height == 1:
        return 0
    remaining = height
    primes = []
    for divisor in range(2, isqrt(height) + 1):
        if remaining % divisor == 0:
            primes.append(divisor)
            while remaining % divisor == 0:
                remaining //= divisor
    if remaining > 1:
        primes.append(remaining)
    return 2 ** len(primes) if all(p % 4 == 1 for p in primes) else 0


def verify(cap):
    counts = Counter()
    for m in range(2, isqrt(2 * cap) + 1):
        for n in range(1, m):
            if gcd(m, n) != 1:
                continue
            g = gcd(m + n, m - n)
            r, s = (m + n) // g, (m - n) // g
            height = (m*m + n*n) // g
            if height > cap:
                continue
            norm = (m*m + n*n) * (r*r + s*s)
            assert norm == 2 * height * height
            assert gcd(m*r, n*r, m*s, n*s) == 1
            counts[height] += 1
    for height in range(1, cap + 1):
        assert counts[height] == predicted_count(height)
    print(len(counts), sum(counts.values()), counts[65], counts[1105])


if __name__ == "__main__":
    verify(10000)
