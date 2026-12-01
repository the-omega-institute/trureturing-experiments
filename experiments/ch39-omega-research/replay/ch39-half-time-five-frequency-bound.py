"""Bound first-five ordinate disagreement by the rejection mean at a single half split."""
from itertools import combinations_with_replacement
from math import gcd
from flint import arb, acb, ctx, fmpz_mat


SCALE = 10**9
# v(a_i) times SCALE, in increasing order of ordinate. All later values are zero.
POTENTIAL = (
    16972051152, 10733718949, 6509611054, 3240796333, 2000000000,
    401732244, 188336891, 192635827, 165471660, 57253927, 96913285,
    96410950, 0, 0, 1265982, 2238195,
)
LIMIT = 123440


# Each listed pair of legs is symmetrized.
SUPPORT = (
    (4, 4, 5), (5, 4, 6), (6, 5, 7), (7, 5, 9), (8, 5, 11),
    (9, 8, 11), (11, 5, 18), (12, 5, 21), (14, 5, 25), (15, 14, 17),
    (16, 5, 30), (17, 16, 18), (18, 12, 24), (19, 18, 21), (20, 15, 25),
    (21, 19, 22), (22, 17, 28), (23, 20, 26), (24, 19, 29), (25, 23, 26),
    (26, 25, 28), (28, 26, 29), (29, 28, 30), (30, 29, 31), (31, 28, 34),
    (32, 29, 35), (33, 26, 39), (34, 29, 40), (35, 33, 37), (36, 32, 40),
    (37, 34, 39), (38, 36, 40), (39, 38, 41), (40, 39, 41), (41, 38, 43),
    (43, 41, 46), (46, 43, 48), (47, 46, 49), (48, 47, 49), (49, 46, 52),
    (52, 47, 56), (53, 49, 58), (55, 53, 56), (56, 55, 58), (57, 56, 58),
    (58, 56, 59), (59, 58, 60), (60, 58, 62), (61, 57, 65), (62, 57, 67),
    (63, 60, 66), (64, 59, 68), (65, 64, 67), (66, 63, 69), (67, 61, 73),
    (68, 67, 69), (69, 66, 71), (70, 66, 74), (71, 70, 73), (72, 71, 72),
    (73, 71, 74), (74, 72, 76), (75, 73, 78), (76, 71, 80), (77, 75, 79),
    (78, 77, 79), (79, 76, 81), (80, 79, 82), (81, 78, 84), (82, 81, 83),
    (83, 81, 84), (84, 82, 86), (85, 83, 87), (86, 85, 87), (87, 86, 88),
    (88, 85, 90), (89, 87, 90), (90, 89, 92), (91, 89, 94), (92, 87, 96),
    (94, 89, 99), (95, 91, 99), (96, 94, 99), (99, 95, 102), (101, 99, 103),
    (102, 101, 103), (103, 101, 105), (104, 103, 105), (105, 102, 107), (106, 104, 109),
    (107, 104, 110), (109, 107, 110), (110, 106, 113), (112, 110, 114), (113, 112, 115),
    (114, 113, 115), (115, 114, 115),
)


def lower_witness(heights):
    incidence = fmpz_mat(len(heights), len(SUPPORT))
    for col, (g, h, k) in enumerate(SUPPORT):
        incidence[g - 1, col] += 2
        incidence[h - 1, col] -= 1
        incidence[k - 1, col] -= 1
    basis, dimension = incidence.nullspace()
    assert dimension == 1
    counts = [int(basis[j, 0]) for j in range(len(SUPPORT))]
    divisor = gcd(*counts) * (1 if counts[0] > 0 else -1)
    counts = [c // divisor for c in counts]
    assert min(counts) > 0
    assert all(sum(int(incidence[i, j]) * c for j, c in enumerate(counts)) == 0
               for i in range(len(heights)))
    event_count = 0
    cost = arb(0)
    for (g, h, k), count in zip(SUPPORT, counts, strict=True):
        delta = (heights[g - 1] - (heights[h - 1] + heights[k - 1]) / 2) / 100
        cost += count * (1 - delta.sinc()) / 2
        if min(g, h, k) <= 5 and not g == h == k:
            event_count += count
    ratio = event_count / cost
    assert arb("104977.4095665760543314") < ratio < arb("104977.4095665760543316")
    print("finite coupling ratio:", ratio.str(26))


def certify():
    ctx.prec = 192
    heights = [z.imag for z in acb.zeta_zeros(1, max(max(t) for t in SUPPORT))]
    assert all(a < b and ((a + b) / 2).zeta_nzeros() == i
               for i, (a, b) in enumerate(zip(heights, heights[1:]), start=1))
    assert (heights[0] / 2).zeta_nzeros() == 0
    assert (heights[-1] + arb(1) / 1000).zeta_nzeros() == len(heights)
    assert min(POTENTIAL) >= 0 and min(POTENTIAL[:5]) >= 2 * SCALE
    values = POTENTIAL + (0,) * (len(heights) - len(POTENTIAL))
    ratios = []
    for i in range(len(POTENTIAL)):
        for j, k in combinations_with_replacement(range(64), 2):
            event = min(i, j, k) < 5 and not i == j == k
            numerator = 2 * SCALE * event + 2 * values[i] - values[j] - values[k]
            if numerator <= 0:
                continue
            contrast = (heights[i] - (heights[j] + heights[k]) / 2) / 100
            rejection = (1 - contrast.sinc()) / 2
            assert rejection > 0
            ratio = numerator / (2 * SCALE * rejection)
            ratios.append((ratio, (i + 1, j + 1, k + 1)))

    # For k >= 65 and i <= 16, the mean of the two leg heights exceeds the direct height.
    gap = (heights[64] + heights[0]) / 2 - heights[len(POTENTIAL) - 1]
    assert 26 < gap < 100
    tail_limit = (1 + arb(max(POTENTIAL)) / SCALE) / (arb(19) / 240 * (gap / 100)**2)
    assert tail_limit < 3187

    largest, witness = max(ratios, key=lambda entry: entry[0].mid())
    assert all(largest > value for value, triple in ratios if triple != witness)
    assert tail_limit < largest < LIMIT
    print("positive finite numerators:", len(ratios))
    print("finite maximum and ordinate indices:", largest.str(24), witness)
    print("tail contrast gap and ratio bound:", gap.str(16), tail_limit.str(16))
    print("population multiplier:", LIMIT)
    lower_witness(heights)


if __name__ == "__main__":
    certify()
