#!/usr/bin/env python3
"""Recompute the finite data of contact-comparisons.md.

Standard library only; the run takes about a second.
"""

from fractions import Fraction as F
from itertools import combinations

from layers import Checks, by_classes, certify, classes, mask, shore_rank, shores_of

ok = Checks()


def patterns(weights):
    """(p, q, r, s) for the heaviest and lightest group, columns constant on the heavy group omitted."""
    groups = classes(weights)
    heavy, light = mask(groups[0]), mask(groups[-1])
    out = set()
    for m in shores_of(weights):
        p, r = (m & heavy).bit_count(), (m & light).bit_count()
        q, s = len(groups[0]) - p, len(groups[-1]) - r
        if p and q:
            out.add((p, q, r, s) if p >= q else (q, p, s, r))
    return out


def comparison(weights):
    """Coefficients of  |A||L| >= base - x E_AA - y E_LA  and of the budget a E_AA + l E_LA <= c delta."""
    groups = classes(weights)
    a, l = len(groups[0]), len(groups[-1])
    p, q, r, s = min(patterns(weights), key=lambda t: F(t[0] * t[3] + t[1] * t[2], t[0] * t[1]))
    rho = F(p * s + q * r, p * q)
    penalty = max(F(P - Q, 2 * Q) for P, Q, _, _ in patterns(weights))
    top, low, total = weights[0], weights[-1], sum(weights)
    slope = max(rho / 2 / top, penalty / low) * total * a
    return a * l, rho * a * (a - 1) / 2, slope


# Section 3: five-shore covers with m <= 3/28
ok.equal("(3^6,2^5)/28 columns", patterns([3] * 6 + [2] * 5), {(4, 2, 1, 4)})
ok.equal("(3^6,2^5)/28", comparison([3] * 6 + [2] * 5), (30, F(135, 4), 63))
ok.equal("(6^4,5^4,4^3)/56 columns", patterns([6] * 4 + [5] * 4 + [4] * 3), {(3, 1, 0, 3)})
ok.equal("(6^4,5^4,4^3)/56", comparison([6] * 4 + [5] * 4 + [4] * 3), (12, 18, 56))
for R in (F(8, 9), F(7, 8)):
    e = F(25, 28) - R
    ok.true(f"five-shore covers at {R}", 30 < F(135, 4) - 63 * e and 12 < 18 - 56 * e)
# the deficits of a shore: at least four labels are covered more than once
ok.equal("labels of deficit zero", -(-(25 - 11) // 4), 4)

# Section 4: minimal six-shore covers with m <= 3/28
for size, mass, left, weak, strong in ((5, 2, 30, (F(383, 8), F(1295, 4)), (F(399, 8), F(735, 4))),
                                       (4, 1, 28, (F(191, 6), F(728, 3)), (F(391, 12), F(476, 3)))):
    p, q, r, s = size - 1, 1, 6 - size, 5
    rho = F(p * s + q * r, p * q)
    pairs = F(size * (size - 1), 2)
    loss = (F(mass, 28) * 7, F(size) * 7)  # L <= loss[0] + loss[1] e
    ok.true("the penalty is dominated", F(p - q, q) <= rho)
    ok.equal("sharper inequality", (rho * (pairs - loss[0]), rho * loss[1]), strong)
    ok.equal("inequality on the page", (rho * pairs - (rho + size - 1) * loss[0], (rho + size - 1) * loss[1]), weak)
    ok.equal("cross pairs", size * (11 - size), left)
    ok.true("excluded for R > 8/9", weak[0] - weak[1] / 252 > left)

# All weight types with m <= 3/28 (interval 19 of weight-types.cpp) satisfy R <= 5/6.
SMALL = [
    ([4] * 5 + [3] * 6, [-84, -63], [0, 19, 0], F(5, 7), 552),
    ([7] * 4 + [6] * 3 + [5] * 4, [-66, -56, -47], [0, 6, 18, 0, 8, 0], F(114, 155), 506),
    ([3] * 6 + [2] * 5, [-27, -18], [0, 7, 0], F(5, 6), 891),
    ([6] * 4 + [5] * 4 + [4] * 3, [-24, -12, -16], [0, 3, 8, 0, 0, 0], F(3, 4), 618),
]
for weights, u, v, bound, layers in SMALL:
    ok.equal(f"cut bound for {weights}", certify(shores_of(weights), *by_classes(classes(weights), u, v)),
             (bound, layers))
    ok.true("small maximum weight", F(weights[0], sum(weights)) <= F(3, 28) and shore_rank(shores_of(weights)) == 11)

# Section 5: two weight types with m = 5/46
second = [5] * 4 + [4] * 5 + [3] * 2
ok.equal("(5^4,4^5,3^2)/46 columns", patterns(second), {(3, 1, 0, 2)})
left, base, slope = comparison(second)
ok.equal("(5^4,4^5,3^2)/46", ((base - left) / slope, slope), (F(3, 46), F(184, 3)))
first = [5] * 5 + [4] * 3 + [3] * 3
ok.equal("(5^5,4^3,3^3)/46 columns", patterns(first), {(4, 1, 1, 2), (3, 2, 0, 3)})
ok.equal("3H <= 115 delta", max(F(3, 4) / 5, F(3, 2) / 3) * 46 * 5, 115)
light = mask(classes(first)[-1])
ok.equal("lightest labels per shore", {(m & light).bit_count() for m in shores_of(first)}, {0, 1})
heavy_pairs = list(combinations(range(5), 2))
for basis in range(15):  # the elimination identity is linear in the five h_i and the ten g_ij
    h = [int(i == basis) for i in range(5)]
    g = {e: int(5 + k == basis) for k, e in enumerate(heavy_pairs)}
    v = [sum(x for e, x in g.items() if i in e) for i in range(5)]
    d = {(i, j): h[i] + h[j] + v[i] + v[j] - 2 * g[i, j] for i, j in heavy_pairs}
    row = [sum(x for e, x in d.items() if i in e) for i in range(5)]
    for i, j in heavy_pairs:
        assert 2 * g[i, j] == row[i] + row[j] - F(2, 3) * sum(d.values()) - d[i, j] - 2 * (h[i] + h[j]) + F(2, 3) * sum(h)
ok.true("elimination identity", True)
coefficient = sorted((e == (0, 1)) * -1 + (0 in e) + (1 in e) - F(2, 3) for e in heavy_pairs)
ok.equal("coefficients of the distances", coefficient, [F(-2, 3)] * 3 + [F(1, 3)] * 7)
low, drop = sum(coefficient), 2 * sum(x for x in coefficient if x > 0)  # low - drop * delta / m
ok.equal("H >= 1/4 - 7 delta / (2m)", (low * F(3, 4), drop * F(3, 4)), (F(1, 4), F(7, 2)))
ok.equal("delta >= 15/4232", 3 * F(1, 4) / (115 + 3 * F(7, 2) * F(46, 5)), F(15, 4232))
ok.true("both exceed 1/414", min(F(3, 46), F(15, 4232)) > F(41, 46) - F(8, 9) == F(1, 414))

# Section 6: ten labels, five on each side of every coordinate.  Fix the pair {0, 1}.
least = {s: [None] * 6 for s in (0, 1, 2, 3)}
other = [None] * 6
for side in combinations(range(10), 5):
    c = int(len({0, 1} & set(side)) == 1)
    for size in range(1, 6):
        for layer in combinations(side, size):
            b, t, p = size, size * (10 - size), size % 2
            x = len({0, 1} & set(layer))
            q = int(x == 1)
            X = x * (8 - b + x) + (2 - x) * (b - x)
            ends = [(i, j) for i in (0, 1) for j in range(2, 10) if (i in layer) != (j in layer)]
            assert X == len(ends)
            for s in (0, 1, 2):
                if c <= s:
                    K = s * (t + p) + c * (b * b - p) - 2 * s * q
                    value = 5 * ((12 - s) * X + K) - (120 + 16 * s) * b
                    least[s][b] = value if least[s][b] is None else min(least[s][b], value)
            L = 3 * X + 24 * c * (b == 5) - 4 * q + 2 * (t + (b == 5)) - 24 * (b < 5)
            value = 14 * X + 9 * (4 * t + b * b + 9 * p) + 2 * L - 302 * b
            least[3][b] = value if least[3][b] is None else min(least[3][b], value)
            value = 4 * t + 5 * (2 * t + b * b + 9 * p) - 104 * b
            other[b] = value if other[b] is None else min(other[b], value)
ok.equal("margins for s = 0", least[0][1:], [0, 0, 0, 0, 0])
ok.equal("margins for s = 1", least[1][1:], [24, 28, 32, 6, 0])
ok.equal("margins for s = 2", least[2][1:], [48, 56, 64, 12, 0])
ok.equal("margins for s = 3", least[3][1:], [140, 104, 168, 0, 0])
ok.true("margins for s >= 4", min(other[1:]) >= 0)
caps = [F(5 * ((12 - s) * 16 + 48 * s), 10 * (120 + 16 * s)) for s in (0, 1, 2)]
ok.equal("s <= 2", caps, [F(12 + 2 * s, 15 + 2 * s) for s in (0, 1, 2)])
ok.equal("three cases", (max(caps), F(4 * 45 + 5 * 140, 1040), F(14 * 16 + 9 * 230 + 2 * 144, 3020)),
         (F(16, 19), F(11, 13), F(1291, 1510)))
ok.true("largest", max(F(16, 19), F(11, 13)) < F(1291, 1510) < F(6, 7))

# Section 7: at most five shores cover when R > 7/8.  Corners of the bilinear comparison.
for A, a in ((F(9, 20), F(1, 9)), (F(5, 8), F(1, 8)), (F(2, 5), F(3, 10))):
    W, c = 1 - A, F(1, 2) - a
    X = lambda v, w: v * W + w * (A - 2 * v)
    Y = lambda v, w: v * (A - a - c + w)
    ok.equal("corner without outer weight", (X(a, 0), Y(a, 0)), (a * W, a * (A - F(1, 2))))
    ok.equal("corner with outer weight", (X(a, c), Y(a, c)), (A / 2 - 2 * a * (A - a), a * (A - a)))
ok.equal("five private labels", F(9, 16) + F(1, 8) - F(5, 16) * F(1, 8) / F(3, 40), F(1, 6))
ok.equal("six private labels", 2 * F(9, 20) + F(1, 8) - 1, F(1, 40))
h = F(7, 66)
p, q = F(1, 2) - 4 * h, (F(1, 2) - 3 * h) / 2
ok.true("equal weights", 4 * p + 4 * h + 3 * q == 1 and p == F(5, 66) > F(1, 16))

ok.done()
