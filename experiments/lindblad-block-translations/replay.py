"""Exact matrix-unit comparison and cycle spectra for translated partial shifts."""

from cmath import exp
from collections import Counter
from math import gcd, inf, pi, sin, tau


def check(n, m, d):
    # Each sparse dictionary gives the images of the nonzero basis columns.
    jumps = [{(k + s) % n: (k + s + d) % n for s in range(m)} for k in range(n)]
    nullity, distance = 0, inf
    for h in range(n):
        overlap = max(0, m - h) + max(0, m - (n - h))
        edges = {}
        for x in range(n):
            y = (x + h) % n
            direct = Counter()
            for jump in jumps:
                # L*L projects onto the input block since L is injective there.
                direct[x, y] -= (x in jump) + (y in jump)
                if x in jump and y in jump:
                    direct[jump[x], jump[y]] += 2
            predicted = Counter({(x, y): -2 * m})
            predicted[(x + d) % n, (y + d) % n] += 2 * overlap
            if direct != predicted:
                raise ValueError((n, m, d, x, y, direct, predicted))
            direct[x, y] += 2 * m
            for (u, v), weight in direct.items():
                if weight:
                    edges[x] = (u, weight / 2)

        # A zero gain block has the single eigenvalue -m.
        if not edges:
            distance = min(distance, m)
        while edges:
            start = pos = next(iter(edges))
            length = 0
            while True:
                pos, gain = edges.pop(pos)
                length += 1
                if pos == start:
                    break
            for j in range(length):
                if j == 0 and gain == m:
                    nullity += 1
                else:
                    distance = min(distance, abs(gain * exp(1j * tau * j / length) - m))

    common = gcd(n, d)
    expected = min(1, 2 * m * sin(pi * common / n)) if d else 1
    if nullity != common or abs(distance - expected) > 1e-10:
        raise ValueError((n, m, d, nullity, common, distance, expected))
    return nullity, distance


if __name__ == "__main__":
    cases = columns = 0
    print("n rank displacement nullity distance")
    for n in (5, 8, 12, 16, 24, 32):
        for m in range(1, n):
            for d in (0, 1, 2):
                nullity, distance = check(n, m, d)
                cases += 1
                columns += n * n
                if m == 2:
                    print(n, m, d, nullity, f"{distance:.9f}")
    print(f"Passed {cases} generators, {columns} matrix units")
