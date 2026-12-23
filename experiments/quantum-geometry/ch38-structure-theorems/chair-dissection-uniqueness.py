#!/usr/bin/env python3
"""Finite checks for the uniqueness of chair dissections (section 38.42 of
Geometric Intuition for Quantum Computing).

A unit chair is a box a + {0,1}^d with one of its 2^d cells removed.  K_o is
{0,1}^d without the cell o, K is K_(1,...,1), and 2F replaces every cell z of
F by the box 2z + {0,1}^d.  The program counts partitions of finite regions
into unit chairs by a complete search that assumes no hierarchy, and compares
them with the partitions named in chair-dissection-uniqueness.md.

The search removes a candidate chair only when choosing it forces, by
propagation, an uncovered cell without candidates.  It branches when no such
removal is left.  Hence every count is exact.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/chair-dissection-uniqueness.py
"""
import itertools
import sys

sys.setrecursionlimit(10000)

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


# ---------------------------------------------------------------------------
# Cells, chairs and the explicit partitions of the note
# ---------------------------------------------------------------------------

def cube(d, n=2):
    return list(itertools.product(range(n), repeat=d))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k * x for x in a)


def ones(d, k=1):
    return (k,) * d


def chair(a, o):
    """The unit chair a + ({0,1}^d minus {o})."""
    return frozenset(add(a, q) for q in cube(len(a)) if q != o)


def box_and_notch(t):
    """Inverse of chair: (a, o) with t = a + ({0,1}^d minus {o})."""
    d = len(next(iter(t)))
    a = tuple(min(c[i] for c in t) for i in range(d))
    (o,) = [q for q in cube(d) if add(a, q) not in t]
    return a, o


def double(F):
    return {add(scale(2, z), q) for z in F for q in cube(len(z))}


def scaled_chair(d, side, o):
    """side * K_o: the cube of edge 2*side without the octant o."""
    return {c for c in cube(d, 2 * side) if tuple(x // side for x in c) != o}


def doubling(tau):
    """D(tau): every chair t is replaced by the arms and the centre of 2t."""
    out = set()
    for t in tau:
        w, u = box_and_notch(t)
        d = len(w)
        centre = add(scale(2, w), ones(d))
        out.add(chair(centre, u))
        for v in cube(d):
            if v != u:
                out.add(chair(scale(2, add(w, v)), tuple(1 - x for x in v)))
    return frozenset(out)


def hierarchical(d, k, o):
    """The partition of 2^k K_o obtained by k doublings of {K_o}."""
    tau = frozenset([chair(ones(d, 0), o)])
    for _ in range(k):
        tau = doubling(tau)
    return tau


def shift(tau, a):
    return frozenset(frozenset(add(a, c) for c in t) for t in tau)


# ---------------------------------------------------------------------------
# Complete exact-cover search
# ---------------------------------------------------------------------------

def unit_chairs_in(R, d):
    """All unit chairs contained in the finite set R."""
    Q, seen, out = cube(d), set(), []
    for c in sorted(R):
        for q in Q:
            a = tuple(x - y for x, y in zip(c, q))
            if a in seen:
                continue
            seen.add(a)
            missing = [v for v in Q if add(a, v) not in R]
            if len(missing) <= 1:
                out += [chair(a, o) for o in (missing or Q)]
    return out


class Cover:
    """Exact covers of a finite cell set by a given list of pieces."""

    def __init__(self, cells, pieces):
        order = sorted(cells, key=lambda c: (sum(x // 2 for x in c), c))
        index = {c: i for i, c in enumerate(order)}
        self.pieces = pieces
        self.P = [tuple(index[c] for c in p) for p in pieces]
        self.X = [set() for _ in order]          # live candidates of a cell
        for i, p in enumerate(self.P):
            for c in p:
                self.X[c].add(i)
        self.live = [True] * len(self.P)
        self.covered = [False] * len(order)
        self.used = []
        self.trail = []                          # j: piece removed, ~i: piece used
        self.probes = 0
        self.branches = 0

    def remove(self, j, queue):
        self.live[j] = False
        self.trail.append(j)
        ok = True
        for e in self.P[j]:
            if not self.covered[e]:
                self.X[e].discard(j)
                n = len(self.X[e])
                if n == 0:
                    ok = False
                elif n == 1:
                    queue.append(e)
        return ok

    def use(self, i, queue):
        self.used.append(i)
        self.trail.append(~i)
        for c in self.P[i]:
            self.covered[c] = True
        for c in self.P[i]:
            for j in list(self.X[c]):
                if j != i and self.live[j] and not self.remove(j, queue):
                    return False
        return True

    def propagate(self, queue):
        while queue:
            e = queue.pop()
            if not self.covered[e]:
                if not self.X[e]:
                    return False
                if len(self.X[e]) == 1 and not self.use(next(iter(self.X[e])), queue):
                    return False
        return True

    def undo(self, mark):
        while len(self.trail) > mark:
            j = self.trail.pop()
            if j < 0:
                self.used.pop()
                for c in self.P[~j]:
                    self.covered[c] = False
            else:
                self.live[j] = True
                for e in self.P[j]:
                    self.X[e].add(j)

    def probe_all(self):
        """Remove every candidate whose choice propagates to a contradiction."""
        while True:
            before = len(self.trail)
            for c in range(len(self.X)):
                for i in ([] if self.covered[c] else sorted(self.X[c])):
                    if self.covered[c]:
                        break
                    if not self.live[i]:
                        continue
                    mark, queue = len(self.trail), []
                    self.probes += 1
                    possible = self.use(i, queue) and self.propagate(queue)
                    self.undo(mark)
                    if not possible:
                        queue = []
                        if not (self.remove(i, queue) and self.propagate(queue)):
                            return False
            if len(self.trail) == before:
                return True

    def solve(self, limit=None, probe=False):
        found = []

        def go(queue):
            mark = len(self.trail)
            if self.propagate(queue) and (not probe or self.probe_all()):
                open_cells = [c for c in range(len(self.X)) if not self.covered[c]]
                if not open_cells:
                    found.append(frozenset(self.pieces[i] for i in self.used))
                else:
                    self.branches += 1
                    c = min(open_cells, key=lambda e: len(self.X[e]))
                    for i in sorted(self.X[c]):
                        here, q = len(self.trail), []
                        if self.use(i, q):
                            go(q)
                        self.undo(here)
                        if limit and len(found) >= limit:
                            break
            self.undo(mark)

        go([c for c in range(len(self.X)) if len(self.X[c]) <= 1])
        return found


def tilings(R, d, limit=None, probe=False):
    """All partitions of the finite set R into unit chairs."""
    if len(R) % (2 ** d - 1):
        return []
    return Cover(R, unit_chairs_in(R, d)).solve(limit, probe)


# ---------------------------------------------------------------------------
# Theorem 1: one step
# ---------------------------------------------------------------------------

def one_step():
    for d in (2, 3, 4):
        good = 0
        for o in cube(d):
            arms = {chair(scale(2, e), tuple(1 - x for x in e)) for e in cube(d) if e != o}
            named = frozenset(arms | {chair(ones(d), o)})
            good += tilings(scaled_chair(d, 2, o), d) == [named]
        check("Theorem 1, d=%d: for each of the %d notches o, 2K_o has exactly one tiling, "
              "arms and keystone" % (d, 2 ** d), good, 2 ** d)
    good = 0
    for weight in range(6):
        o = (1,) * weight + (0,) * (5 - weight)
        good += tilings(scaled_chair(5, 2, o), 5) == [hierarchical(5, 1, o)]
    check("Theorem 1, d=5: one tiling of 2K_o (992 cells) for one notch o of each weight 0..5", good, 6)

    # the 64-bit masks printed in formulas (38.42.4) and (38.42.5), index x + 4y + 16z
    masks = {sum(1 << (x + 4 * y + 16 * z) for x, y, z in t)
             for t in tilings(scaled_chair(3, 2, ones(3)), 3)[0]}
    check("d=3: the unique tiling of 2K has the eight 64-bit masks of (38.42.4) and (38.42.5)", masks,
          {0x0000026006600000, 0x0000000000130033, 0x00000000008C00CC, 0x0000000031003300,
           0x00000000C800CC00, 0x0033001300000000, 0x00CC008C00000000, 0x3300310000000000})


# ---------------------------------------------------------------------------
# Lemma 1 as a finite local statement
# ---------------------------------------------------------------------------

def exceptional_coverings(d):
    """Families of disjoint chairs, none inside B_0, that cover B_0 = {0,1}^d
    and cover together at most one cell of each box B_{-1_S}, S nonempty."""
    Q = cube(d)
    lower = {}
    for s in Q:
        if any(s):
            for q in Q:
                lower[add(scale(-2, s), q)] = s
    candidates = []
    for g in itertools.product((-1, 0, 1), repeat=d):
        if any(g):
            for o in Q:
                t = chair(g, o)
                hit = [lower[c] for c in t if c in lower]
                if any(c in t for c in Q) and len(hit) == len(set(hit)):
                    candidates.append((t, frozenset(hit)))
    count = 0

    def go(left, used, hit):
        nonlocal count
        if not left:
            count += 1
            return
        c = min(left)
        for t, h in candidates:
            if c in t and not (t & used) and not (h & hit):
                go(left - t, used | t, hit | h)

    go(frozenset(Q), frozenset(), frozenset())
    return count


def step_lemma():
    for d in (3, 4, 5):
        check("Lemma 1, d=%d: no covering of a box by chairs from outside it when the lower "
              "neighbours are saturated" % d, exceptional_coverings(d), 0)
    check("Lemma 1 fails for d=2: number of exceptional coverings", exceptional_coverings(2), 135)


# ---------------------------------------------------------------------------
# Theorem 2: the doubling bijection, d = 3
# ---------------------------------------------------------------------------

class Generator:
    """Fixed linear congruential generator, so that the sample never changes."""

    def __init__(self, seed):
        self.s = seed

    def below(self, n):
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.s >> 33) % n


def sample_sets(rng):
    """Finite sets F in Z^3: unions of disjoint chairs, then arbitrary subsets."""
    Q = cube(3)
    pair = frozenset(Q) | {add((1, 1, 0), q) for q in Q}
    sets = [pair, pair | {add((3, 0, 0), q) for q in Q if q != (1, 1, 1)}]
    while len(sets) < 150:
        F = set()
        for _ in range(1 + rng.below(4)):
            t = chair(tuple(rng.below(3) for _ in range(3)), Q[rng.below(8)])
            if not t & F:
                F |= t
        sets.append(frozenset(F))
    block = cube(3, 3)
    while len(sets) < 200:
        pool, F, size = list(block), [], 7 * (1 + rng.below(3))
        while len(F) < size:
            F.append(pool.pop(rng.below(len(pool))))
        sets.append(frozenset(F))
    return pair, sets


def doubling_bijection():
    rng = Generator(20261223)
    pair, sets = sample_sets(rng)
    agree, histogram = 0, {}
    for F in sets:
        a, b = tilings(F, 3), tilings(double(F), 3)
        agree += len(b) == len(set(b)) and {doubling(t) for t in a} == set(b) and len(a) == len(b)
        histogram[len(a)] = histogram.get(len(a), 0) + 1
    check("Theorem 2(1), d=3: D maps the tilings of F bijectively to those of 2F, 200 sets F",
          agree, 200)
    check("  the sample contains sets F with 0, 1 and 2 tilings", sorted(histogram), [0, 1, 2])

    agree, tileable = 0, 0
    for F in sets[:150]:
        z0 = next(c for c in cube(3, 6)[rng.below(60):] if c not in F)
        o = cube(3)[rng.below(8)]
        y = add(scale(2, z0), o)
        a = tilings(F, 3)
        b = tilings(double(F | {z0}) - {y}, 3)
        image = {doubling(t) | {chair(scale(2, z0), o)} for t in a}
        agree += len(a) == len(b) and image == set(b)
        tileable += len(a) > 0
    check("Theorem 2(2), d=3: D_y maps the tilings of F bijectively to those of 2(F + z0) without y, "
          "150 tileable F", [agree, tileable], [150, 150])
    check("a 14-cell set with 2 tilings: F, 2F and 4F have 2 tilings each",
          [len(tilings(R, 3)) for R in (pair, double(pair), double(double(pair)))], [2, 2, 2])


# ---------------------------------------------------------------------------
# Theorem 3: scaled chairs, deficient cubes, nesting, boxes
# ---------------------------------------------------------------------------

def scaled_regions():
    good = sum(tilings(scaled_chair(3, 4, o), 3, probe=True) == [hierarchical(3, 2, o)] for o in cube(3))
    check("Theorem 3(a), d=3: 4K_o (448 cells) has exactly one tiling, the hierarchical one, "
          "for all 8 notches", good, 8)
    for d, side, k in ((3, 8, 3), (4, 4, 2)):
        R = scaled_chair(d, side, ones(d))
        search = Cover(R, unit_chairs_in(R, d))
        found = search.solve(probe=True)
        check("Theorem 3(a), d=%d: %dK (%d cells, %d candidate chairs) has exactly one tiling, "
              "the hierarchical one" % (d, side, len(R), len(search.pieces)),
              found == [hierarchical(d, k, ones(d))], True)
        check("  the search reached it without branching", search.branches, 0)

    full = set(cube(3, 4))
    check("Theorem 3(b), d=3: the cube of side 4 without any one of its 64 cells has one tiling",
          [len(tilings(full - {y}, 3)) for y in sorted(full)], [1] * 64)
    full = set(cube(3, 8))
    wedge = [y for y in cube(3, 4) if y[0] <= y[1] <= y[2]]
    check("Theorem 3(b), d=3: side 8, one tiling for each of the 20 missing cells up to symmetry",
          [len(tilings(full - {y}, 3, probe=True)) for y in wedge], [1] * 20)
    full = set(cube(4, 4))
    wedge = [y for y in cube(4, 2) if list(y) == sorted(y)]
    check("Theorem 3(b), d=4: side 4, one tiling for each of the 5 missing cells up to symmetry",
          [len(tilings(full - {y}, 4, probe=True)) for y in wedge], [1] * 5)

    for d, top in ((2, 5), (3, 4), (4, 2)):
        levels = [hierarchical(d, k, ones(d)) for k in range(top + 1)]
        check("Theorem 3(c), d=%d: the hierarchical tilings of K, 2K, ..., %dK are nested"
              % (d, 2 ** top), all(a < b for a, b in zip(levels, levels[1:])), True)

    L = 3
    shells = frozenset().union(*(shift(hierarchical(3, L - t - 1, ones(3)), ones(3, 2 ** L - 2 ** (L - t)))
                                 for t in range(L)))
    check("Corollary 2, d=3, L=3: the cube of side 8 without its last corner has one tiling, "
          "the three hierarchical shells",
          tilings(set(cube(3, 8)) - {(7, 7, 7)}, 3, probe=True) == [shells], True)


def boxes():
    bad = []
    sides = [b for b in itertools.combinations_with_replacement(range(1, 9), 3)
             if b[0] * b[1] * b[2] % 7 == 0] + [(4, 4, 14), (4, 6, 14)]
    for b in sides:
        if tilings(set(itertools.product(*map(range, b))), 3, 1, probe=True):
            bad.append(b)
    check("Theorem 3(d), d=3: none of %d boxes of volume divisible by 7 (all with sides <= 8, "
          "4x4x14, 4x6x14) has a tiling" % len(sides), bad, [])


# ---------------------------------------------------------------------------
# Theorem 4 and the lattice tiling: where the hypotheses are needed
# ---------------------------------------------------------------------------

PICTURE = """
AABB....
CADB....
CCDD....
EEFF....
GEFHHIIJ
GGKKHIJJ
LLMKNOOP
LMMNNOPP
"""


def dimension_two():
    strip = {(0, 0), (1, 0), (2, 0)}
    check("Theorem 4(a), d=2: the 3x1 strip has 0 tilings, the 6x2 rectangle has 4",
          [len(tilings(strip, 2)), len(tilings(double(strip), 2))], [0, 4])
    region = scaled_chair(2, 4, (1, 1))
    found = tilings(region, 2)
    check("Theorem 4(b), d=2: N(2), the number of tilings of 4K", len(set(found)), 409)
    pieces = {}
    for y, row in enumerate(reversed(PICTURE.split())):
        for x, name in enumerate(row):
            if name != ".":
                pieces.setdefault(name, set()).add((x, y))
    shown = frozenset(frozenset(p) for p in pieces.values())
    flipped = (shown - {frozenset(pieces["L"]), frozenset(pieces["M"])}) | {
        frozenset({(0, 0), (0, 1), (1, 0)}), frozenset({(1, 1), (2, 0), (2, 1)})}
    check("  the displayed tiling, its flipped 3x2 block and the hierarchical one are among them",
          [t in set(found) for t in (shown, flipped, hierarchical(2, 2, (1, 1)))], [True] * 3)
    check("d=2: every 4x4 square without one cell has exactly one tiling",
          [len(tilings(set(cube(2, 4)) - {y}, 2)) for y in cube(2, 4)], [1] * 16)
    check("d=2: the 8x8 square without (1,1), without (3,3): numbers of tilings",
          [len(tilings(set(cube(2, 8)) - {y}, 2)) for y in ((1, 1), (3, 3))], [13099, 13779])


def lattice_tiling():
    for d in (2, 3, 4, 5):
        values = sorted(sum(x << i for i, x in enumerate(c)) for c in chair(ones(d, 0), ones(d)))
        check("Z^%d: h(x) = sum 2^(i-1) x_i takes each value 0..%d once on K" % (d, 2 ** d - 2),
              values, list(range(2 ** d - 1)))
        notches = {box_and_notch(t)[1] for t in hierarchical(d, 1, ones(d))}
        check("  the tiling of 2K uses %d notch directions, the lattice tiling uses one" % (2 ** d - 1),
              len(notches), 2 ** d - 1)


# ---------------------------------------------------------------------------
# Theorem 5: translations by fractions of a cell
# ---------------------------------------------------------------------------

def fractional_tilings(d, s, region, bound, limit=None):
    """Tilings of a set of cells of edge 1/s by unit chairs at positions in (1/s)Z^d."""
    fine = cube(d, s)
    pieces = []
    for a in itertools.product(*map(range, bound)):
        for o in cube(d):
            t = frozenset(add(a, add(scale(s, c), f)) for c in chair(ones(d, 0), o) for f in fine)
            if t <= region:
                pieces.append(t)
    return Cover(region, pieces).solve(limit, probe=True)


def fractional_positions():
    for d, s in ((2, 2), (2, 3), (2, 4), (3, 2)):
        good = 0
        for o in cube(d):
            region = {add(scale(s, c), f) for c in scaled_chair(d, 2, o) for f in cube(d, s)}
            good += len(fractional_tilings(d, s, region, ones(d, 2 * s + 1))) == 1
        check("Theorem 5, d=%d: with positions in (1/%d)Z^%d, 2K_o still has one tiling for every o"
              % (d, s, d), good, 2 ** d)
    bad = []
    halves = [(7, 4, 4), (7, 4, 6), (7, 4, 8), (7, 6, 6), (7, 6, 8), (7, 8, 8), (7, 5, 8)]
    for b in halves:
        if fractional_tilings(3, 2, set(itertools.product(*map(range, b))), b, 1):
            bad.append(b)
    check("Theorem 3(d), d=3: no tiling at half-integer positions of the box 7/2 x p x q for (p,q) = "
          "(2,2), (2,3), (2,4), (3,3), (3,4), (4,4), (5/2,4)", bad, [])


def main():
    one_step()
    step_lemma()
    doubling_bijection()
    scaled_regions()
    boxes()
    dimension_two()
    lattice_tiling()
    fractional_positions()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
