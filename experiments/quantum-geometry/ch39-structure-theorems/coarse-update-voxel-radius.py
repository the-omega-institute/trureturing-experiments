"""Finite replay for coarse-update-voxel-radius.md.

The cube {0, ..., 2n-1}^d is split into 2^d blocks of side n.  A block is lit if all its cells are lit, and
the prescribed block update lights every block that is lit or has a lit face neighbour.  r(n, d) is the
least Manhattan radius r for which a rule on cells, reading only cells at distance at most r, induces this
block update on every input.  By reflection symmetry only the target block B_0 = {0, ..., n-1}^d matters;
its update reads B_0 and the d blocks B_i = B_0 + n e_i.

  Part 1  r(n, d) from the definition, over all inputs (smallest cases)
  Part 2  r(n, d) from the hole criterion of Lemma 1, by exhaustive search over all hole tuples
  Part 3  the hole constructions of (A) and (B) at every cell of the target block, and all pairs of holes
  Part 4  the inequalities and identities of Lemma 3 (corners and central cells)
  Part 5  the seven-word and twelve-word codes: covering, certificates, symmetries
  Part 6  Hadamard rows and the growth of delta_n(d)
  Part 7  delta_n(d) and eps_2(d) by exhaustive search in small dimensions
  Part 8  counting bounds and the exhaustive search in F_2^8
  Part 9  closed formulas and the dimensions controlled by two holes

Standard library only, no input, fixed random seed.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/coarse-update-voxel-radius.py
"""

import itertools
import random
import sys
from fractions import Fraction
from math import comb, isqrt

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# delta_n(d) for every even n, as stated in Theorem 1(C)
DELTA = {2: 0, 3: 1, 4: 2, 5: 1, 6: 2, 7: 3, 8: 2, 9: 3, 12: 4}


def twice_L(n, d):
    return (d + 2) * (n - 1) + 2


def P(n, d):
    """the pairwise bound ceil((d+2)(n-1)/2) + 1"""
    return -(-(d + 2) * (n - 1) // 2) + 1


def radius(n, d):
    """r(n, d) as stated in Theorem 1"""
    if n % 2:
        return P(n, d)
    x = twice_L(n, d) + DELTA[d]
    assert x % 2 == 0
    return x // 2


def signs(d):
    return list(itertools.product((1, -1), repeat=d))


def odd_box(n, d):
    """Omega_n: vectors with odd entries of absolute value at most n - 1 (n even)"""
    return itertools.product(range(-(n - 1), n, 2), repeat=d)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# Part 1: the definition itself
# ---------------------------------------------------------------------------
# A rule for the cell p must output 1 on every input whose visible part agrees with that of an input on
# which the target block has to be lit.  A rule exists iff outputting 1 only there is already enough.

def least_radius_by_definition(n, d):
    cells = list(itertools.product(range(n), repeat=d))
    blocks = [cells] + [[tuple(q[k] + (n if k == i else 0) for k in range(d)) for q in cells] for i in range(d)]
    every = [q for b in blocks for q in b]
    pos = {q: a for a, q in enumerate(every)}
    full = [sum(1 << pos[q] for q in b) for b in blocks]
    lit = [any(x & f == f for f in full) for x in range(1 << len(every))]
    r = 0
    while True:
        views = [sum(1 << pos[q] for q in every if sum(abs(a - b) for a, b in zip(p, q)) <= r) for p in cells]
        forced = [{x & v for x in range(1 << len(every)) if lit[x]} for v in views]
        if all(lit[x] or any(x & v not in f for v, f in zip(views, forced)) for x in range(1 << len(every))):
            return r
        r += 1


check("definition: least radius over all inputs for (n,d) = (1,2),(1,3),(1,4),(1,5),(1,6),(2,2)",
      [least_radius_by_definition(n, d) for n, d in [(1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (2, 2)]],
      [1, 1, 1, 1, 1, 3])


def whole_square_commutes(n, r):
    """d = 2: the canonical rule 'some relevant block has no visible hole' against G on all 2^(4 n^2) inputs"""
    X = [(a, b) for a in range(2 * n) for b in range(2 * n)]
    pos = {q: a for a, q in enumerate(X)}
    J = [(0, 0), (1, 0), (0, 1), (1, 1)]
    cells = {j: [q for q in X if (q[0] // n, q[1] // n) == j] for j in J}
    hood = {j: [i for i in J if abs(i[0] - j[0]) + abs(i[1] - j[1]) <= 1] for j in J}
    full = {j: sum(1 << pos[q] for q in cells[j]) for j in J}
    seen = {j: [[sum(1 << pos[q] for q in cells[i] if abs(p[0] - q[0]) + abs(p[1] - q[1]) <= r) for i in hood[j]]
                for p in cells[j]] for j in J}
    for x in range(1 << len(X)):
        for j in J:
            want = any(x & full[i] == full[i] for i in hood[j])
            if all(any(x & v == v for v in vs) for vs in seen[j]) != want:
                return False
    return True


check("definition: on the 4 x 4 square the canonical rule of radius 3 induces the block update on all 65536 inputs, "
      "and the one of radius 2 does not", (whole_square_commutes(2, 3), whole_square_commutes(2, 2)), (True, False))


# ---------------------------------------------------------------------------
# Part 2: exhaustive search over hole tuples
# ---------------------------------------------------------------------------

def maximal(masks):
    out = []
    for m in sorted(set(masks), key=lambda m: -m.bit_count()):
        if not any(m & ~k == 0 for k in out):
            out.append(m)
    return out


def distance_tables(n, d):
    cells = list(itertools.product(range(n), repeat=d))
    line = [[abs(a - b) for b in range(2 * n)] for a in range(n)]
    tables = []
    for i in range(-1, d):
        tables.append([[sum(line[a][b] for a, b in zip(p, h)) for p in cells]
                       for h in (tuple(q[k] + (n if k == i else 0) for k in range(d)) for q in cells)])
    return tables


def blocking_holes_exist(tables, r):
    """True iff one hole per block can be chosen so that every cell of B_0 is farther than r from some hole.
    far(h) = set of cells farther than r from h; the search asks for a choice whose far sets cover B_0."""
    size = len(tables[0])
    fam = [maximal(sum(1 << a for a, v in enumerate(row) if v > r) for row in t) for t in tables]
    dead = set()

    def rec(U, left):
        if not U:
            return True
        if not left or (U, left) in dead:
            return False
        opts = {i: [m & U for m in fam[i]] for i in left}
        union = 0
        for o in opts.values():
            for m in o:
                union |= m
        if U & ~union or sum(max(m.bit_count() for m in o) for o in opts.values()) < U.bit_count():
            dead.add((U, left))
            return False
        best, V, looked = None, U, 0
        while V and looked < 40:                      # branch on a cell with few options
            b = V & -V
            V ^= b
            looked += 1
            c = sum(1 for o in opts.values() for m in o if m & b)
            if best is None or c < best[0]:
                best = (c, b)
        b = best[1]
        for i in sorted(left):
            for m in maximal(m for m in opts[i] if m & b):
                if rec(U & ~m, left - {i}):
                    return True
        dead.add((U, left))
        return False

    return rec((1 << size) - 1, frozenset(range(len(fam))))


for d, ns in [(2, range(1, 9)), (3, range(1, 8)), (4, range(1, 6)), (5, range(1, 4)), (6, (1, 2, 3)), (7, (1, 2))]:
    got = []
    for n in ns:
        t = distance_tables(n, d)
        r = 0
        while blocking_holes_exist(t, r):
            r += 1
        got.append(r)
    check("hole search, d = %d, n = %d..%d: r(n,d) = %s" % (d, ns[0], ns[-1], ", ".join(map(str, got))),
          got, [radius(n, d) for n in ns])


# ---------------------------------------------------------------------------
# Part 3: the hole constructions, evaluated at every cell of B_0
# ---------------------------------------------------------------------------

C5 = [(1, 1, 1, 1, 1), (-1, 1, 1, 1, 1), (1, -1, 1, 1, 1), (-1, -1, -1, -1, 1), (-1, -1, -1, 1, -1),
      (-1, -1, 1, -1, -1), (1, 1, -1, -1, -1)]
C6 = [tuple(1 if c == "+" else -1 for c in w) for w in
      ("++++++", "-+++++", "++-+++", "----++", "+-+--+", "-+---+",
       "+-+-+-", "-+--+-", "--++--", "+--+--", "---+--", "+++---")]


def widen(rows, d):
    """repeat the last column until there are d columns; the number of added columns is even"""
    assert (d - len(rows[0])) % 2 == 0 and d >= len(rows[0])
    return [r + (r[-1],) * (d - len(r)) for r in rows]


def lower_bound_matrix(d):
    """the sign matrix used in the proof for delta_n(d), as d rows with diagonal -1"""
    if d % 2 == 0 and d >= 12:
        rows = widen(C6, d)
    elif d % 2 and d >= 7:
        rows = widen(C5, d)
    elif d % 2 == 0 and d >= 4:
        rows = [(a,) + (b,) * (d - 1) for a in (1, -1) for b in (1, -1)]
    else:
        rows = [(1,) * d, (-1,) * d]
    rows = (rows + [rows[0]] * d)[:d]
    flip = [-rows[k][k] for k in range(d)]
    return [tuple(a * f for a, f in zip(r, flip)) for r in rows]


def corner_holes(n, d, A):
    return [tuple(2 * n - 1 if k == i else (0 if A[i][k] == 1 else n - 1) for k in range(d)) for i in range(d)]


def min_max_distance(n, d, holes):
    """min over p in B_0 of the largest distance from p to a hole, over all n^d cells"""
    a = d // 2

    def part(lo, hi):
        return [tuple(sum(abs(p[k - lo] - h[k]) for k in range(lo, hi)) for h in holes)
                for p in itertools.product(range(n), repeat=hi - lo)]

    right = part(a, d)
    return min(max(map(int.__add__, u, v)) for u in part(0, a) for v in right)


BOUND = {2: 0, 3: 1, 4: 2, 5: 1, 6: 2, 7: 3, 8: 2, 9: 3, 10: 2, 11: 3, 12: 4, 13: 3, 14: 4}      # of these rows
for n, dims in [(2, range(2, 15)), (4, range(2, 9)), (6, range(2, 7)), (8, range(2, 6))]:
    check("corner holes, n = %d, d = %d..%d: the best cell of B_0 is at distance L + v/2 from the farthest hole, v = %s"
          % (n, dims[0], dims[-1], ", ".join(str(BOUND[d]) for d in dims)),
          [2 * min_max_distance(n, d, corner_holes(n, d, lower_bound_matrix(d))) for d in dims],
          [twice_L(n, d) + BOUND[d] for d in dims])

example = [(3, 0, 1, 0), (1, 3, 0, 1), (0, 0, 3, 0), (0, 1, 0, 3)]
check("example of section 3, n = 2, d = 4: pairwise distances of the four holes; each pair has a cell of B_0 within 4 of "
      "both; the best cell for all four is at distance 5",
      (corner_holes(2, 4, lower_bound_matrix(4)) == example,
       [sum(abs(a - b) for a, b in zip(g, h)) for g, h in itertools.combinations(example, 2)],
       all(min_max_distance(2, 4, pair) <= 4 for pair in itertools.combinations(example, 2)), min_max_distance(2, 4, example)),
      (True, [7, 5, 8, 8, 5, 7], True, 5))
check("two holes (2n-1,0,...,0) and (0,2n-1,n-1,...,n-1) have distance (d+2)(n-1)+2, for n <= 30, d <= 30",
      all((2 * n - 1) + (2 * n - 1) + (d - 2) * (n - 1) == (d + 2) * (n - 1) + 2 for n in range(1, 31) for d in range(2, 31)),
      True)
check("two holes, n <= 6 and d <= 4: the best cell of B_0 is at distance exactly P(n,d) from the farther of the two",
      all(min_max_distance(n, d, [(2 * n - 1,) + (0,) * (d - 1), (0, 2 * n - 1) + (n - 1,) * (d - 2)]) == P(n, d)
          for n in range(1, 7) for d in range(2, 5)), True)


def best_two_hole_bound(n, d):
    """greatest value, over all pairs of holes in different blocks, of the least larger distance from a cell of B_0"""
    return max(min(map(max, u, v)) for s, t in itertools.combinations(distance_tables(n, d), 2) for u in s for v in t)


cases = [(n, d) for d, top in ((2, 7), (3, 4), (4, 3), (5, 2), (6, 2)) for n in range(1, top + 1)]
check("all pairs of holes in different blocks, d = 2..6 and n <= 7, 4, 3, 2, 2: no pair forces more than P(n,d)",
      [best_two_hole_bound(n, d) for n, d in cases], [P(n, d) for n, d in cases])


# ---------------------------------------------------------------------------
# Part 4: Lemma 3
# ---------------------------------------------------------------------------

ok_corner = ok_central = ok_diagonal = True
for n in range(2, 61, 2):
    for s in range(-(n - 1), n, 2):
        two_p = n - 1 + s
        ok_corner &= abs(two_p) == n - 1 + s and abs(two_p - 2 * (n - 1)) == n - 1 - s
        ok_diagonal &= 2 * (2 * n - 1) - two_p == 3 * (n - 1) + 2 - s
    for s in (1, -1):
        for h in range(n):
            sigma = 1 if h <= n // 2 - 1 else -1
            ok_central &= abs(n - 1 + s - 2 * h) <= n - 1 + sigma * s
check("one coordinate, even n <= 60: distances from every cell to the corners 0, n-1 and 2n-1",
      (ok_corner, ok_diagonal), (True, True))
check("one coordinate, even n <= 60: |p - h| <= m + sigma(h) s/2 for the two central cells and every hole h", ok_central, True)

rng = random.Random(391611)
ok = True
for _ in range(400):
    n, d = rng.choice((2, 4, 6, 8)), rng.randint(2, 6)
    hole = [[rng.randrange(n) + (n if k == i else 0) for k in range(d)] for i in range(-1, d)]
    sg = [[1 if h % n <= n // 2 - 1 else -1 for h in row] for row in hole]
    for i in range(d):
        sg[i + 1][i] = -1
    for s in signs(d):
        two_p = [n - 1 + x for x in s]
        D = [sum(abs(a - 2 * b) for a, b in zip(two_p, h)) for h in hole]
        ok &= D[0] <= twice_L(n, d) + dot(sg[0], s) - 2 * n
        ok &= all(D[i] <= twice_L(n, d) + dot(sg[i], s) for i in range(1, d + 1))
check("upper estimates of Lemma 3 for 400 random hole tuples (n <= 8, d <= 6) at all central cells", ok, True)


# ---------------------------------------------------------------------------
# Part 5: the two codes
# ---------------------------------------------------------------------------

def value(rows, vectors):
    return min(max(dot(a, s) for a in rows) for s in vectors)


check("C5: every vector of {1,-1}^5 has product at least 3 with one of the 7 rows", value(C5, signs(5)), 3)
check("C6: every vector of {1,-1}^6 has product at least 4 with one of the 12 rows", value(C6, signs(6)), 4)

F = Fraction
CERT5 = {(1, 1): {3: F(1, 2), 7: F(1, 2)}, (1, -1): {2: F(1, 2), 4: F(1, 4), 5: F(1, 4), 6: F(1, 4), 7: F(1, 4)},
         (3, 1): {1: F(1, 2), 6: F(1, 2)}, (3, -1): {1: F(1, 2), 4: F(1, 2), 5: F(1, 2), 7: F(1, 2)}}
CERT6 = {(1, 1): {3: F(1, 3), 5: F(1, 6), 7: F(1, 6), 10: F(1, 6), 12: F(1, 6)},
         (2, 1): {2: F(1, 4), 3: F(1, 4), 6: F(1, 8), 8: F(1, 8), 11: F(1, 8), 12: F(3, 8)},
         (4, 1): {2: F(1, 2), 10: F(1, 2)}, (4, -1): {6: F(1, 2), 7: F(1, 2)},
         (5, 1): {2: F(1, 4), 3: F(1, 4), 4: F(1, 8), 7: F(3, 8), 8: F(1, 8), 11: F(1, 8)}}


def combination(rows, y):
    return tuple(sum(c * rows[i - 1][k] for i, c in y.items()) for k in range(len(rows[0])))


def certified(rows, cert, b):
    return all(min(y.values()) > 0 and b * sum(y.values()) < 3
               and combination(rows, y) == tuple(e if j == k else 0 for j in range(1, len(rows[0]) + 1))
               for (k, e), y in cert.items())


check("C5: the four listed certificates are exact, with b = 1 and total weight below 3", certified(C5, CERT5, 1), True)
check("C6: the five listed certificates are exact, with b = 2 and total weight at most 5/4",
      (certified(C6, CERT6, 2), max(sum(y.values()) for y in CERT6.values())), (True, F(5, 4)))


def spread(rows, gens, cert):
    """close the certified directions under the listed signed coordinate permutations; each generator is
    (perm, flip) and sends s to s' with s'[k] = flip[k] * s[perm[k]]; the row set must be invariant"""
    d = len(rows[0])
    for perm, flip in gens:
        if sorted(tuple(flip[k] * r[perm[k]] for k in range(d)) for r in rows) != sorted(rows):
            return "row set not invariant"
    done = {(k - 1, e) for k, e in cert}
    while True:
        new = {(k, flip[k] * e) for perm, flip in gens for (j, e) in done for k in range(d) if perm[k] == j}
        if new <= done:
            return len(done)
        done |= new


one = (1,) * 6
check("C5: exchange of coordinates 1,2 and permutations of 3,4,5 preserve the code and carry the certificates to all 10 directions",
      spread(C5, [((1, 0, 2, 3, 4), one[:5]), ((0, 1, 3, 2, 4), one[:5]), ((0, 1, 2, 4, 3), one[:5])], CERT5), 10)
check("C6: exchanges 1<->3 and 5<->6 and the sign change of all coordinates but the fourth preserve the code and "
      "carry the certificates to all 12 directions",
      spread(C6, [((2, 1, 0, 3, 4, 5), one), ((0, 1, 2, 3, 5, 4), one), ((0, 1, 2, 3, 4, 5), (-1, -1, -1, 1, -1, -1))], CERT6), 12)
check("C5 on the box of odd vectors with entries up to 9: least maximum 3", value(C5, odd_box(10, 5)), 3)
check("C6 on the box of odd vectors with entries up to 5: least maximum 4", value(C6, odd_box(6, 6)), 4)
check("widened C5 in dimension 7, entries up to 3: least maximum 3", value(widen(C5, 7), odd_box(4, 7)), 3)
check("rows (+,+,+),(+,+,-),(+,-,+),(+,-,-): value 1 on entries up to 1, -1 up to 3, -5 up to 7",
      [value([(1, a, b) for a in (1, -1) for b in (1, -1)], list(odd_box(n, 3))) for n in (2, 4, 8)], [1, -1, -5])


# ---------------------------------------------------------------------------
# Part 6: growth
# ---------------------------------------------------------------------------

def sylvester(D):
    H = [(1,)]
    while len(H) < D:
        H = [r + r for r in H] + [r + tuple(-x for x in r) for r in H]
    return H


ok = True
for D in (2, 4, 8, 16, 32, 64):
    H = sylvester(D)
    ok &= all(dot(H[i], H[j]) == (D if i == j else 0) for i in range(D) for j in range(D))
    T = [tuple(r[k] for r in H) for k in range(1, D)]
    ok &= all(dot(T[i], T[j]) == (D if i == j else 0) for i in range(D - 1) for j in range(D - 1))
check("Sylvester matrices of order 2..64: orthogonal rows, and orthogonal columns after deleting the first column", ok, True)


def plus_minus(H):
    return H + [tuple(-x for x in r) for r in H]


check("rows of +H and -H, order 4, entries up to 5: least maximum 2 >= sqrt(4); one column deleted: 3 >= sqrt(3)",
      (value(plus_minus(sylvester(4)), odd_box(6, 4)), value(plus_minus([r[1:] for r in sylvester(4)]), odd_box(6, 3))), (2, 3))
check("rows of +H and -H, order 8, entries up to 1: least maximum 4 >= sqrt(8); one column deleted: 5 >= sqrt(7)",
      (value(plus_minus(sylvester(8)), signs(8)), value(plus_minus([r[1:] for r in sylvester(8)]), signs(7))), (4, 5))


def j_of(d):
    j = d.bit_length() - 1
    return j if (j - d) % 2 == 0 else j - 1


def hadamard_bound(d):
    """least integer t >= sqrt(D - [d odd]) with t = d (mod 2), D the largest power of 2 with 2D <= d"""
    D = 1 << (d.bit_length() - 2)
    x = D - d % 2
    t = isqrt(x - 1) + 1 if x else 0
    return t + (t - d) % 2


check("for 4 <= d <= 5000 the Hadamard bound is at least sqrt(d-3)/2 and at least the largest j with 2^j <= d, j = d (mod 2)",
      all(4 * hadamard_bound(d) ** 2 >= d - 3 and hadamard_bound(d) >= j_of(d) for d in range(4, 5001)), True)


# ---------------------------------------------------------------------------
# Part 7: delta_n(d) and eps_2(d) by exhaustive search
# ---------------------------------------------------------------------------

def rows_cover(vectors, d, t, exempt=None):
    """can d sign vectors be chosen so that every listed vector, except the exempt ones, has product >= t with
    one of them?  The first of them may be taken to be (1,...,1) when nothing is exempt."""
    vectors = [s for s in vectors if exempt is None or not exempt(s)]
    masks = maximal(sum(1 << a for a, s in enumerate(vectors) if dot(r, s) >= t) for r in signs(d))
    allones = sum(1 << a for a, s in enumerate(vectors) if sum(s) >= t)

    def rec(U, k):
        if not U:
            return True
        if k == 0 or sum(sorted(((m & U).bit_count() for m in masks), reverse=True)[:k]) < U.bit_count():
            return False
        b = U & -U
        return any(rec(U & ~m, k - 1) for m in masks if m & b)

    U = (1 << len(vectors)) - 1
    return rec(U & ~allones, d - 1) if exempt is None else rec(U, d)


def central_first(n, d):
    return sorted(odd_box(n, d), key=lambda s: max(map(abs, s)))


for n, dims in [(2, (2, 3, 4, 5, 6, 7)), (4, (2, 3, 4, 5, 6)), (6, (2, 3, 4, 5))]:
    got = []
    for d in dims:
        vs = central_first(n, d)
        t = d % 2
        while rows_cover(vs, d, t + 2):
            t += 2
        got.append(t if rows_cover(vs, d, t) else None)
    check("exhaustive search: delta_%d(d) = %s for d = %d..%d" % (n, ", ".join(map(str, got)), dims[0], dims[-1]),
          got, [DELTA[d] for d in dims])

got = []
for d in range(2, 8):
    vs = signs(d)
    t = d % 2
    while rows_cover(vs, d, t + 2, exempt=lambda s: sum(s) - 4 >= t + 2):
        t += 2
    got.append(t)
check("exhaustive search: eps_2(d) = %s for d = 2..7, so r(2,d) = d/2 + 2 + eps_2(d)/2 = 3, 4, 5, 5, 6, 7" % ", ".join(map(str, got)),
      (got, [Fraction(d + 4 + e, 2) for d, e in zip(range(2, 8), got)]), ([0, 1, 2, 1, 2, 3], [3, 4, 5, 5, 6, 7]))


# ---------------------------------------------------------------------------
# Part 8: counting bounds and the search in F_2^8
# ---------------------------------------------------------------------------

def V(d, rho):
    return sum(comb(d, j) for j in range(rho + 1)) if rho >= 0 else 0


check("ball counts d V(d,(d-delta-2)/2) for d = 2,3,4,5,6,7,9,12 are below 2^d",
      [(d * V(d, (d - DELTA[d] - 2) // 2), 2 ** d) for d in (2, 3, 4, 5, 6, 7, 9, 12)],
      [(2, 4), (3, 8), (4, 16), (30, 32), (42, 64), (56, 128), (414, 512), (3588, 4096)])
check("the same count does not decide d = 8", (8 * V(8, 2), 2 ** 8), (296, 256))
check("n = 2: 9 V(9,2) + V(9,0) = 415 < 512 and 12 V(12,3) + V(12,1) = 3601 < 4096",
      (9 * V(9, 2) + V(9, 0), 12 * V(12, 3) + V(12, 1)), (415, 3601))


def find_cover(n, R, M, exempt_zero, orbit_depth):
    """at most M words whose radius-R balls cover F_2^n (minus the word 0 if exempt_zero), or None.
    Branch on the least uncovered word x: some word y of the cover has distance at most R from x.  At the
    first orbit_depth levels one y is taken from each orbit of the coordinate permutations fixing x and all
    words chosen so far.  Gains can only shrink, so the k-1 largest gains bound what k-1 further words add."""
    N = 1 << n
    ball = [sum(1 << z for z in range(N) if (y ^ z).bit_count() <= R) for y in range(N)]
    out = [((1 << N) - 1) & ~b for b in ball]
    near = [[y for y in range(N) if (x ^ y).bit_count() <= R] for x in range(N)]

    def rec(U, u, k, chosen):
        if not U:
            return chosen
        if k == 0:
            return None
        x = (U & -U).bit_length() - 1
        if k == 1:
            return next((chosen + [y] for y in near[x] if not U & out[y]), None)
        gain = [(b & U).bit_count() for b in ball]
        top = sorted(gain)[-k:]
        if sum(top) < u:
            return None
        rest = sum(top) - top[0]
        ys = [y for y in near[x] if u - gain[y] <= rest]
        if len(chosen) < orbit_depth:
            classes = {}
            for c in range(n):
                key = tuple(w >> c & 1 for w in chosen + [x])
                classes[key] = classes.get(key, 0) | 1 << c
            reps = {}
            for y in ys:
                reps.setdefault(tuple((y & c).bit_count() for c in classes.values()), y)
            ys = list(reps.values())
        for y in sorted(ys, key=lambda y: -gain[y]):
            found = rec(U & out[y], u - gain[y], k - 1, chosen + [y])
            if found is not None:
                return found
        return None

    U = (1 << N) - 1 - (1 if exempt_zero else 0)
    return rec(U, U.bit_count(), M, [])


def is_cover(words, n, R):
    return all(any((w ^ x).bit_count() <= R for w in words) for x in range(1 << n))


def size_found(n, R, M):
    c = find_cover(n, R, M, False, 99)
    return None if c is None else is_cover(c, n, R)


check("search routine on known cases: covers of F_2^5 (radius 1) by 7 but not 6 words, of F_2^6 (radius 1) by 12 "
      "but not 11, of F_2^7 (radius 2) by 7 but not 6",
      [size_found(*a) for a in [(5, 1, 7), (5, 1, 6), (6, 1, 12), (6, 1, 11), (7, 2, 7), (7, 2, 6)]],
      [True, None, True, None, True, None])
check("F_2^8 without the word 0 is not covered by 8 balls of radius 2 (orbit reduction at every level)",
      find_cover(8, 2, 8, True, 99), None)
check("the same with orbit reduction for the first two words only", find_cover(8, 2, 8, True, 2), None)


# ---------------------------------------------------------------------------
# Part 9: closed formulas
# ---------------------------------------------------------------------------

CLOSED = {2: lambda n: 4 * n - 2, 3: lambda n: 5 * n - 2, 4: lambda n: 6 * n - 2, 5: lambda n: 7 * n - 4,
          6: lambda n: 8 * n - 4, 7: lambda n: 9 * n - 4, 8: lambda n: 10 * n - 6, 9: lambda n: 11 * n - 6,
          12: lambda n: 14 * n - 8}
check("the closed formulas for 2 r(n,d), d = 2..9 and 12, equal 2L + delta for even n <= 100",
      all(f(n) == twice_L(n, d) + DELTA[d] for d, f in CLOSED.items() for n in range(2, 101, 2)), True)
check("r(2,d) for d = 2..9 and 12", [radius(2, d) for d in sorted(DELTA)], [3, 4, 5, 5, 6, 7, 7, 8, 10])
check("d <= 2n + delta for even n >= 2 when d <= 7 and for even n >= 4 when d = 8, 9, 12",
      (all(d <= 4 + DELTA[d] for d in range(2, 8)), [d <= 4 + DELTA[d] for d in (8, 9, 12)],
       all(d <= 8 + DELTA[d] for d in DELTA)), (True, [False] * 3, True))
check("d = 3: the formula equals 2n - 1 + floor(n/2) for n <= 100",
      all(radius(n, 3) == 2 * n - 1 + n // 2 for n in range(1, 101)), True)
check("even n <= 20: r(n,d) - P(n,d) for d = 2..9, 12",
      {tuple(radius(n, d) - P(n, d) for d in sorted(DELTA)) for n in range(2, 21, 2)}, {(0, 0, 1, 0, 1, 1, 1, 1, 2)})

# Section 10: if eps_n(d) were delta + 2, then d words of radius R and one word of radius R' would cover F_2^d
table = []
for d, delta in ((10, 2), (11, 3), (14, 4)):
    R = (d - delta - 2) // 2
    table.append((d, R, [R - n for n in (2, 4, 6)]))
check("section 10: radii (d-delta-2)/2 and, for n = 2, 4, 6, (d-delta-2)/2 - n in dimensions 10, 11, 14; "
      "13 V(13,3) = 4914 < 8192",
      (table, 13 * V(13, 3)), ([(10, 3, [1, -1, -3]), (11, 3, [1, -1, -3]), (14, 4, [2, 0, -2])], 4914))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
