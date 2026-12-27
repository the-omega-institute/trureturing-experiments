"""Exact layer inequalities for eleven contact labels.

A shore is a five-label set of half the total weight, stored as an eleven-bit
mask.  A layer is a nonempty subset of a shore or of its complement.  Label
coefficients u and nonnegative pair coefficients v certify R <= sum v / -sum u
when every layer U satisfies
    sum_{i in U} u_i + sum_{|U cap {i,j}| = 1} v_ij >= 0.
All arithmetic uses integers and fractions.
"""

from fractions import Fraction
from itertools import combinations

LABELS = range(11)
FULL = 2047
PAIRS = list(combinations(LABELS, 2))
FIVES = [sum(1 << i for i in c) for c in combinations(LABELS, 5)]


def mask(labels):
    return sum(1 << i for i in labels)


def members(m):
    return [i for i in LABELS if m >> i & 1]


def shores_of(weights):
    """Five-label sets of half the total weight, in lexicographic order."""
    total = sum(weights)
    if total % 2:
        return []
    return [m for m in FIVES if 2 * sum(weights[i] for i in members(m)) == total]


def classes(weights):
    """Labels grouped by weight, heaviest first."""
    return [[i for i in LABELS if weights[i] == w] for w in sorted(set(weights), reverse=True)]


def by_classes(groups, u, v):
    """Expand class coefficients to 11 label and 55 pair coefficients.

    Class pairs are listed lexicographically; the diagonal pair of a class with
    a single label is left out.
    """
    where = {i: g for g, labels in enumerate(groups) for i in labels}
    slots = [(a, b) for a in range(len(groups)) for b in range(a, len(groups))
             if a != b or len(groups[a]) > 1]
    assert len(u) == len(groups) and len(v) == len(slots)
    value = dict(zip(slots, v))
    return ([u[where[i]] for i in LABELS],
            [value[tuple(sorted((where[i], where[j])))] for i, j in PAIRS])


def layers_of(shores):
    seen = set()
    for s in shores:
        for side in (s, FULL ^ s):
            part = side
            while part:
                seen.add(part)
                part = (part - 1) & side
    return seen


def margins(u, v, layers):
    """Left side of the layer inequality for every requested layer."""
    row = [[0] * 11 for _ in LABELS]
    for (i, j), x in zip(PAIRS, v):
        row[i][j] = row[j][i] = x
    single = [u[i] + sum(row[i]) for i in LABELS]
    value = {0: 0}

    def get(m):
        if m not in value:
            low = m & -m
            i = low.bit_length() - 1
            rest = m ^ low
            value[m] = get(rest) + single[i] - 2 * sum(row[i][j] for j in members(rest))
        return value[m]

    return {m: get(m) for m in layers}


def certify(shores, u, v):
    """Check a certificate on all layers of the shores; return (bound, layers)."""
    assert all(isinstance(x, int) for x in u) and all(isinstance(x, int) for x in v)
    assert min(v) >= 0 and sum(u) < 0
    layers = layers_of(shores)
    assert min(margins(u, v, layers).values()) >= 0
    return Fraction(sum(v), -sum(u)), len(layers)


def widths_radius(shores, widths):
    """Radius and largest pair distance of rational layer widths.

    Every positive layer must lie on one side of an allowed shore, and all
    labels must carry the same total width.
    """
    layers = layers_of(shores)
    assert all(m in layers and w >= 0 for m, w in widths.items())
    norms = {sum(w for m, w in widths.items() if m >> i & 1) for i in LABELS}
    far = max(sum(w for m, w in widths.items() if (m >> i ^ m >> j) & 1) for i, j in PAIRS)
    assert len(norms) == 1
    return norms.pop(), far


def cloud_radius(weights, shores, points):
    """Check a point cloud whose k-th coordinate uses shore k as positive side.

    Returns (radius, smallest distance, largest distance).  Equal norms and the
    balance of the chosen signs show that the origin is an optimal centre.
    """
    assert set(shores) <= set(shores_of(weights)) and len(points) == 11
    for p in points:
        assert len(p) == len(shores)
    for k, s in enumerate(shores):
        for i in LABELS:
            x = points[i][k]
            assert x >= 0 if s >> i & 1 else x <= 0
    norms = {sum(map(abs, p)) for p in points}
    assert len(norms) == 1
    dist = [sum(abs(a - b) for a, b in zip(points[i], points[j])) for i, j in PAIRS]
    return norms.pop(), min(dist), max(dist)


def rank(rows):
    """Rank over the rationals of integer rows (fraction-free elimination)."""
    rows = [list(r) for r in rows]
    r = 0
    for c in range(len(rows[0]) if rows else 0):
        p = next((k for k in range(r, len(rows)) if rows[k][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for k in range(r + 1, len(rows)):
            if rows[k][c]:
                a, b = rows[r][c], rows[k][c]
                rows[k] = [a * x - b * y for x, y in zip(rows[k], rows[r])]
        r += 1
    return r


def shore_rank(shores):
    """Rank of the shore indicators together with the all-ones row."""
    return rank([[1] * 11] + [[s >> i & 1 for i in LABELS] for s in shores])


class Checks:
    """Count named checks and print the final PASS line."""

    def __init__(self):
        self.count = 0

    def equal(self, name, got, want):
        assert got == want, f"{name}: got {got}, expected {want}"
        self.count += 1

    def true(self, name, value):
        assert value, name
        self.count += 1

    def done(self):
        print(f"PASS {self.count} checks")
