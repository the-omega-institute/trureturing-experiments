"""Check rational positivity witnesses for the two-register collision problem."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import json

POINTS = range(8)
PLANES = [frozenset(x for x in POINTS if (h & x).bit_count() % 2 == 0)
          for h in range(1, 8)]
GROUP = [tuple((x if a & 1 else 0) ^ (y if a & 2 else 0) ^ (z if a & 4 else 0)
               for a in POINTS)
         for x, y, z in permutations(range(1, 8), 3) if x ^ y != z]
TARGET = Fraction(2, 17)


def constraints(plane, point):
    rows = [[int(x in other) - int(x in plane) for x in POINTS]
            for other in PLANES if other != plane]
    sign = 1 if point in plane else -1
    rows.append([sign * (4 * int(x == point) - int(x in plane)) for x in POINTS])
    return rows


def image(g, plane):
    return frozenset(g[x] for x in plane)


def orbit_label(a, c):
    return tuple(sorted((a, c, a ^ c)))


def positive_matrix(lower, n):
    if len(lower) != n or any(len(row) != i + 1 for i, row in enumerate(lower)):
        raise ValueError("invalid triangular array")
    m = [[lower[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]
    if any(type(x) is not int for row in m for x in row):
        raise ValueError("certificate requires integer entries")
    a = [row[:] for row in m]
    previous = 1
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            raise ValueError(f"nonpositive leading principal minor at {k}")
        for i in range(k + 1, n):
            for j in range(i, n):
                numerator = pivot * a[i][j] - a[i][k] * a[k][j]
                val, rem = divmod(numerator, previous)
                if rem:
                    raise ArithmeticError("inexact Bareiss division")
                a[i][j] = a[j][i] = val
        previous = pivot
    return m


def bound(data):
    H, i, K, j = data['H'], data['i'], data['K'], data['j']
    stabilizer = [g for g in GROUP if image(g, PLANES[H]) == PLANES[H] and g[i] == i
                  and image(g, PLANES[K]) == PLANES[K] and g[j] == j]
    scale, baseline = data['D'], data['lambda']
    if not (type(scale) is int and scale > 0 and type(baseline) is int):
        raise ValueError("invalid certificate denominator or baseline")
    if len(data['matrices']) != 15:
        raise ValueError("expected one full and fourteen compressed witnesses")
    Z = positive_matrix(data['matrices'][0], 64)
    left = [positive_matrix(q, 8) for q in data['matrices'][1:8]]
    right = [positive_matrix(q, 8) for q in data['matrices'][8:]]
    W = constraints(PLANES[H], i)
    U = constraints(PLANES[K], j)
    orbits = defaultdict(list)
    residual = defaultdict(int)
    for a, b, c, d in product(POINTS, repeat=4):
        row, col = 8 * a + b, 8 * c + d
        key = min((orbit_label(g[a], g[c]), orbit_label(g[b], g[d])) for g in stabilizer)
        orbits[key].append((row, col))
        val = scale * int(a == b == c == d) - baseline * int(row == col) - Z[row][col]
        if a == c:
            val -= sum(w[a] * P[b][d] for w, P in zip(W, left))
        if b == d:
            val -= sum(w[b] * P[a][c] for w, P in zip(U, right))
        residual[key] += val
    # Every entry of the averaged tensor is constant on its orbit.
    # Replacing the residual by its orbit mean preserves its inner product with it.
    lower = [Fraction(baseline, scale) for _ in range(64)]
    for key, positions in orbits.items():
        mean = Fraction(residual[key], scale * len(positions))
        for row, col in positions:
            lower[row] += mean if row == col else -abs(mean)
    return min(lower)


def run(folder):
    pending = set(product(range(7), range(1, 8), range(7), range(1, 8)))
    bounds = []
    for f in sorted(folder.glob('*.json')):
        data = json.loads(f.read_text())
        H, i, K, j = (data[k] for k in ('H', 'i', 'K', 'j'))
        branch = (H, i, K, j)
        if any(type(k) is not int for k in branch) or branch not in pending:
            raise ValueError(f"invalid or repeated representative {branch}")
        orbit = set()
        for g in GROUP:
            a, b = PLANES.index(image(g, PLANES[H])), PLANES.index(image(g, PLANES[K]))
            orbit.add((a, g[i], b, g[j]))
            orbit.add((b, g[j], a, g[i]))
        value = bound(data)
        print(branch, 'size', len(orbit), 'exact lower', value,
              'above target', value > TARGET, flush=True)
        if value <= TARGET:
            raise ValueError("strict bound failed")
        pending -= orbit
        bounds.append(value)
    if pending:
        raise ValueError(f"uncovered branches: {len(pending)}")
    print('Covered 2401 ordered branches with', len(bounds), 'certificates.')
    print('smallest certified branch bound', min(bounds))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path(__file__).parent / 'data')
    run(parser.parse_args().folder)
