"""Primitive visible-valuation counts for expanding height and two exact rational sectors."""
from collections import Counter
from math import gcd, isqrt


def measure_height(limit):
    counts = Counter()
    for m in range(2, isqrt(2 * limit) + 1):
        for n in range(1, m):
            if gcd(m, n) != 1:
                continue
            g = gcd(m + n, m - n)
            height = (m*m + n*n) // g
            if height > limit:
                continue
            sector = int(2*n > m)
            counts[sector, "all"] += 1
            counts[sector, "invisible"] += int(gcd(height, 65) == 1)
    return tuple((counts[s, "invisible"], counts[s, "all"]) for s in range(2))


if __name__ == "__main__":
    print(measure_height(100000))
