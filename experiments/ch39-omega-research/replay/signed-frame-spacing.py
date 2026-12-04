"""Certify the signed spacing bounds by exact integer enumeration."""

from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt

SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
GRID = frozenset(range(-11, 12, 2))


def support_labels(left, right):
    return tuple(
        SIGNS.index(tuple(left[i] * right[(i + shift) % 3] for i in range(3)))
        for shift in range(3)
    )


def partitions():
    groups = [frozenset(group) for group in combinations(sorted(GRID), 4) if abs(sum(group)) <= 2]
    for first in groups:
        if min(GRID) not in first:
            continue
        for second in groups:
            if first & second or min(GRID - first) not in second:
                continue
            third = GRID - first - second
            if abs(sum(third)) <= 2:
                yield first, second, third


def matrix_from_scores(rows):
    matrix = [[0] * 3 for _ in range(3)]
    for shift, scores in enumerate(rows):
        for i in range(3):
            matrix[i][(i + shift) % 3] = (scores[0] + scores[i + 1]) // 2
    return matrix


def rational_points():
    points = set()
    for x, y, denominator in ((1, 0, 1), (3, 4, 5), (5, 12, 13), (9, 40, 41), (273, 136, 305)):
        for a, b in ((x, y), (y, x)):
            for s, t in product((-1, 1), repeat=2):
                points.add((s * a, t * b, denominator))
    return sorted(points)


def exceeds_threshold(matrix, phase_pairs):
    for rows in (matrix, tuple(zip(*matrix))):
        for (x, y, u), (v, w, t) in phase_pairs:
            denominator = u * t
            total = 0
            for a, b, c in rows:
                real = a * denominator + b * x * t + c * v * u
                imag = b * y * t + c * w * u
                total += isqrt(4096**2 * (real**2 + imag**2))
            if 1000 * total > 17247 * 4096 * denominator:
                return True
    return False


def main():
    labels = [support_labels(u, v) for u, v in product(SIGNS, repeat=2)]
    assert len({(a, b) for a, b, _ in labels}) == 16
    for size in (3, 4):
        for j in range(1, 12):
            for a in range(max(0, size + j - 12), min(size, j) + 1):
                assert abs(size * j - 12 * a) <= j * (12 - j)

    counts = Counter()
    minima = {}
    survivors = []
    for first, second, third in partitions():
        pattern = tuple(sorted(map(sum, (first, second, third))))
        counts[pattern] += 1
        # Row and column signs put each of the first two minima at label zero.
        for a_tail, b_tail, c in product(
            permutations(sorted(first)[1:]), permutations(sorted(second)[1:]), permutations(sorted(third))
        ):
            a = (min(first), *a_tail)
            b = (min(second), *b_tail)
            maximum = max(abs(a[r] + b[s] + c[t]) for r, s, t in labels)
            minima[pattern] = min(maximum, minima.get(pattern, maximum))
            if pattern == (0, 0, 0) and maximum <= 17:
                survivors.append(matrix_from_scores((a, b, c)))

    assert counts == {(0, 0, 0): 32, (-2, 0, 2): 155}
    assert minima == {(0, 0, 0): 15, (-2, 0, 2): 15}
    assert len(survivors) == 540
    phase_pairs = list(product(rational_points(), repeat=2))
    assert all(exceeds_threshold(matrix, phase_pairs) for matrix in survivors)
    print("Partitions by sum pattern:", dict(counts))
    print("Least real-test maxima:", minima)
    print("Equal-grid representatives tested above 17.247:", len(survivors))


if __name__ == "__main__":
    main()
