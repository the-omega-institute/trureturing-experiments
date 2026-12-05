"""Check exact masked-view contrast bounds using the published 256-cell lookup."""
from collections import Counter, defaultdict
from fractions import Fraction
from angular_six_views import outcomes, triangles, unit

INCREASING = ((51, 1), (55, 2), (59, 0))
DECREASING = ((51, 2), (55, 0), (59, 1))
ROWS = (51, 55, 59)
COLUMNS = (0, 1, 2)


def area(vertices):
    def project(vertex):
        return tuple(Fraction(x, sum(vertex)) for x in vertex[1:])

    (a, b), (c, d), (e, f) = map(project, vertices)
    return abs((c - a) * (f - b) - (d - b) * (e - a))


def angles():
    raw = outcomes(range(6))
    masked = outcomes(range(6), 'local')
    active = {g for g in range(64) if len(set(raw[4*g:4*g+4])) > 1}
    groups = defaultdict(list)
    for i, signature in enumerate(masked):
        if i // 4 in active:
            groups[signature].append(divmod(i, 4))
    collisions = {frozenset(v) for v in groups.values() if len(v) > 1}
    pairs = [((51, 1), (55, 0)), ((51, 2), (59, 0)), ((55, 2), (59, 1))]
    sextet = ((48, 0), (53, 1), (58, 2), (60, 0), (61, 1), (62, 2))
    assert len(active) == 22 and collisions == set(map(frozenset, pairs + [sextet]))

    def imaginary(labels):
        (x, y), (u, v) = (unit[labels[port]] for port in (0, 3))
        scale = (1 if x*x + y*y == 1 else 5) * (1 if u*u + v*v == 1 else 5)
        return Fraction(y*u - x*v, scale)

    return masked, [imaginary(row) for row in raw]


def endpoints(p, q, t):
    residual_rows = [mass - t * (g in ROWS) for g, mass in enumerate(p)]
    residual_cols = [mass - t * (h in COLUMNS) for h, mass in enumerate(q)]
    assert min(residual_rows + residual_cols) >= 0
    remaining = 1 - 3*t
    shared = [r*c/remaining if remaining else Fraction(0)
              for r in residual_rows for c in residual_cols]
    return [[v + t * (divmod(i, 4) in cells) for i, v in enumerate(shared)]
            for cells in (INCREASING, DECREASING)]


def verify(p, q, t, masked, scores):
    first, second = endpoints(p, q, t)
    histograms = []
    for table in (first, second):
        assert min(table) >= 0
        assert [sum(table[4*g:4*g+4]) for g in range(64)] == p
        assert [sum(table[h::4]) for h in range(4)] == q
        histogram = Counter()
        for sig, mass in zip(masked, table):
            histogram[sig] += mass
        histograms.append(histogram)
    assert histograms[0] == histograms[1]
    delta = sum((a-b)*s for a, b, s in zip(first, second, scores))
    assert delta == Fraction(16, 5)*t
    return delta


if __name__ == '__main__':
    masked, scores = angles()
    planar = list(map(area, triangles))
    p = [sum(planar[4*g:4*g+4]) for g in range(64)]
    q = [sum(planar[h::4]) for h in range(4)]
    t = min([p[g] for g in ROWS] + [q[h] for h in COLUMNS])
    assert t == Fraction(1, 72)
    assert all(q[h] == Fraction(15187119361, 57715257600) for h in COLUMNS)
    assert all(planar[4*g+h] == Fraction(1, 252) for g, h in INCREASING + DECREASING)
    delta = verify(p, q, t, masked, scores)
    anchor_delta = Fraction(16, 5) * min(planar[4*g+h] for g, h in DECREASING)
    assert (delta, anchor_delta) == (Fraction(2, 45), Fraction(4, 315))
    third = Fraction(1, 3)
    verify([third*int(g in ROWS) for g in range(64)], [third, third, third, 0],
           third, masked, scores)
    print('Maximum imaginary contrast, free pair and planar anchor:', delta, anchor_delta)
    print('Corresponding binary total variations:', delta/2, anchor_delta/2)
