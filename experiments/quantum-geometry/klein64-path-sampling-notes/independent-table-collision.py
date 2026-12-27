"""Finite replay for independent-table-collision.md.

Labels are three-bit words.  A compatible table is a real symmetric positive semidefinite 8 x 8
matrix of trace one with A[x][y] unchanged under permutations of the triple (x, y, x ^ y).  The
collision probability of two independent tables is q(A, B) = sum_x A[x][x] B[x][x].

Exact rational arithmetic, standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/independent-table-collision.py
"""

import sys
from fractions import Fraction as F
from itertools import combinations


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


V = range(8)
PLANES = sorted({frozenset(x for x in V if (x & h).bit_count() % 2 == 0) for h in range(1, 8)}, key=sorted)
TRIPLES = sorted({tuple(sorted((x, y, x ^ y))) for x in V for y in V})
INDEX = {t: i for i, t in enumerate(TRIPLES)}
check("7 planes, and 15 free coefficients in a compatible table", len(PLANES) == 7 and len(TRIPLES) == 15)


def key(x, y):
    return INDEX[tuple(sorted((x, y, x ^ y)))]


def form(terms):
    """Coefficients of sum w * A[x][y] in the 15 free coefficients."""
    out = [F(0)] * 15
    for x, y, w in terms:
        out[key(x, y)] += w
    return out


def quadratic(v):
    return [(x, y, F(v[x] * v[y])) for x in V for y in V if v[x] and v[y]]


def rank(rows):
    rows, r = [list(row) for row in rows], 0
    for col in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                f = rows[i][col] / rows[r][col]
                rows[i] = [s - f * t for s, t in zip(rows[i], rows[r])]
        r += 1
    return r


def psd_rank(A):
    A, left, r = [list(row) for row in A], list(V), 0
    while left:
        p = next((i for i in left if A[i][i]), None)
        if p is None:
            return r if not any(A[i][j] for i in left for j in left) else None
        if A[p][p] < 0:
            return None
        r += 1
        left.remove(p)
        for i in left:
            for j in left:
                A[i][j] -= A[i][p] * A[p][j] / A[p][p]
    return r


def collision(A, B):
    return sum(A[x][x] * B[x][x] for x in V)


identity = uniqueness = equality = reverse = True
for H in PLANES:
    I, O = sorted(H - {0}), sorted(set(V) - H)
    v = [3 if x == 0 else 1 if x in H else -2 for x in V]
    # The sum of squares: v^T A v + sum_{i<j in I} (e_i-e_j)^T A (e_i-e_j) = 9 mass(H) - 8 mass(O).
    left = quadratic(v)
    for i, j in combinations(I, 2):
        left += [(i, i, F(1)), (j, j, F(1)), (i, j, F(-1)), (j, i, F(-1))]
    right = [(x, x, F(9)) for x in H] + [(x, x, F(-8)) for x in O]
    identity &= form(left) == form(right)
    # Equality conditions A(e_i-e_j) = 0 and A v = 0, together with the trace.
    rows = []
    for i, j in combinations(I, 2):
        rows += [form([(u, i, F(1)), (u, j, F(-1))]) for u in V]
    rows += [form([(u, x, F(v[x])) for x in V]) for u in V]
    trace = form([(x, x, F(1)) for x in V])
    best = [[None] * 8 for _ in V]
    for x in V:
        for y in V:
            if x == y == 0:
                w = 20
            elif x == y or x == 0 or y == 0:
                w = 4 if (x or y) in H else 9
            else:
                w = 4 if x in H and y in H else 3
            best[x][y] = F(w, 68)
    coefficients = [None] * 15
    for x in V:
        for y in V:
            coefficients[key(x, y)] = best[x][y]
    consistent = all(best[x][y] == coefficients[key(x, y)] for x in V for y in V)
    solves = all(sum(s * t for s, t in zip(row, coefficients)) == 0 for row in rows)
    uniqueness &= (rank(rows) == 14 and rank(rows + [trace]) == 15 and consistent and solves
                   and sum(best[x][x] for x in V) == 1)
    plane = [[F(1, 4) if x in H and y in H else F(0) for y in V] for x in V]
    equality &= collision(best, plane) == F(2, 17) and psd_rank(best) == 5 and psd_rank(plane) == 1
    # q(best, B) - 2/17 = (4 sum_I (p_0 - p_i) + sum_O p_j)/68 whenever sum p = 1.
    reverse &= all(best[x][x] - F(2, 17) ==
                   F((12 if x == 0 else -4 if x in H else 1), 68) for x in V)
check("for each plane the sum of squares equals 9 mass(H) - 8 mass(complement)", identity)
check("for each plane the equality conditions have exactly one solution of trace one, with diagonal "
      "20/68, 4/68 (3 times), 9/68 (4 times)", uniqueness)
check("that table has rank 5, the plane state has rank 1, and they collide with probability 2/17", equality)
check("(20 + 3*4)/(4*68) = 2/17", F(20 + 12, 4 * 68) == F(2, 17))
check("against that table, q - 2/17 = (4 sum_I (p_0-p_i) + sum_O p_j)/68", reverse)

# q - g = sum_I (g-d_i)(p_0-p_i) + sum_O (d_j-g) p_j.  Both sides are bilinear after homogenising with
# sum d = sum p = 1, so it is enough to compare them on the 64 pairs of unit vectors.
good = True
for H in PLANES:
    I, O = sorted(H - {0}), sorted(set(V) - H)
    for s in V:
        for t in V:
            d, p = [F(x == s) for x in V], [F(x == t) for x in V]
            g = sum(d[x] for x in H) / 4
            good &= (sum(d[x] * p[x] for x in V) - g ==
                     sum((g - d[i]) * (p[0] - p[i]) for i in I) + sum((d[j] - g) * p[j] for j in O))
check("the expansion of q - g around the plane average holds", good)

# The marked branches: a plane and a nonzero point for each input, up to GL(3,2) and exchange.
GROUP = []
for a in range(1, 8):
    for b in range(1, 8):
        for c in range(1, 8):
            image = [0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c]
            if len(set(image)) == 8:
                GROUP.append(image)
marks = [(H, i, K, j) for H in PLANES for i in range(1, 8) for K in PLANES for j in range(1, 8)]
left, sizes = set(marks), []
while left:
    H, i, K, j = next(iter(left))
    orbit = set()
    for g in GROUP:
        h, k = frozenset(g[x] for x in H), frozenset(g[x] for x in K)
        orbit |= {(h, g[i], k, g[j]), (k, g[j], h, g[i])}
    left -= orbit
    sizes.append(len(orbit))
check("GL(3,2) has 168 elements", len(GROUP) == 168)
check("the 2401 marked branches form 17 classes of sizes 21, 28, 42 (2), 84 (3), 168 (8), 336 (2)",
      len(marks) == 2401 and sorted(sizes) == [21, 28] + [42] * 2 + [84] * 3 + [168] * 8 + [336] * 2)
check("the weakest published certificate 52955119/450000000 exceeds 2/17", F(52955119, 450000000) > F(2, 17))
check("7 planes in 2 input orders give 14 different ordered equality pairs", 2 * len(PLANES) == 14)

print("PASS %d checks" % CHECKS)
