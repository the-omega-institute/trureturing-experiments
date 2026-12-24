"""Finite checks for two-scale-flooding-through-an-eight-bit-window.md: a 64-bit mother tile
hands an 8-bit window to a 64-bit child tile, the child floods for r rounds behind its own
wall and returns one bit per octant.

A cell (x, y, z) of a 4 x 4 x 4 tile has the index x + 4y + 16z.  A set of cells is an integer
below 2^64, a set of octants is an integer below 2^8.

  Part 1  the masks of the book, the step, and the 12 ports between body and window
  Part 2  Theorem 1: the final word does not depend on the budget r
  Part 3  Theorem 2: the port signature against a flood of the 8 x 8 x 8 fine grid
  Part 4  Theorem 3: conditions (A) and (B), and the explicit walls of Section 9
  Part 5  Theorem 4: every child wall with at most four cells
  Part 6  Theorems 5 and 6: rules that rewrite the window byte, with and without memory, and
          a wall for which the rule has to know the round number

The reference value ("truth") is always a breadth-first flood of the 512 fine cells, built from
the definition and not from ports.  "sample" marks cases drawn from a fixed pseudo-random
generator.  Standard library only, exact integer arithmetic, no input files.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/two-scale-flooding-through-an-eight-bit-window.py
"""

import sys
from itertools import combinations
from math import comb

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Tally:
    """Counts comparisons and keeps the first few that disagree."""

    def __init__(self):
        self.cases = 0
        self.bad = []

    def add(self, condition, where):
        self.cases += 1
        if not condition and len(self.bad) < 3:
            self.bad.append(where)

    def report(self, label, cases):
        """The number of comparisons is part of the check, so an empty loop is a failure."""
        check("%s (%d comparisons)" % (label, cases), (self.cases, self.bad), (cases, []))


class Rng:
    """splitmix64; fixed seeds make every sample reproducible on every platform."""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def word(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def below(self, n):
        return self.word() % n

    def pick(self, items):
        return items[self.below(len(items))]

    def cells(self, percent):
        """each of the 64 cells independently with the given chance"""
        return sum(1 << i for i in range(64) if self.below(100) < percent)


# ---------------------------------------------------------------- the two words of the book

FULL = (1 << 64) - 1
WINDOW = 0xCC00CC0000000000
BODY = FULL ^ WINDOW
OFF = [0, 1, 4, 5, 16, 17, 20, 21]
OCT = [0x0000000000330033 << (2 * o) for o in OFF]
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def idx(x, y, z):
    return x + 4 * y + 16 * z


def coords(i):
    return i % 4, i // 4 % 4, i // 16


def cell(x, y, z):
    return 1 << idx(x, y, z)


def octant(k):
    return k & 1, k >> 1 & 1, k >> 2


def step(wall, w):
    """Eq. (38.43.3): six guarded shifts, then the wall mask"""
    return (w | (w & 0x7777777777777777) << 1 | (w & 0xEEEEEEEEEEEEEEEE) >> 1
            | (w & 0x0FFF0FFF0FFF0FFF) << 4 | (w & 0xFFF0FFF0FFF0FFF0) >> 4
            | (w & 0x0000FFFFFFFFFFFF) << 16 | w >> 16) & (wall ^ FULL)


def pext(w):
    return sum((w >> (42 + OFF[k]) & 1) << k for k in range(8))


def pdep(b):
    return sum((b >> k & 1) << (42 + OFF[k]) for k in range(8))


def inflate(b):
    return sum(OCT[k] for k in range(8) if b >> k & 1)


def reduce(c):
    return sum(1 << k for k in range(8) if c & OCT[k])


def blocked(X):
    """B(X): the octants whose eight child cells are all walls"""
    return sum(1 << k for k in range(8) if OCT[k] & X == OCT[k])


def child(X, byte, r):
    c = inflate(byte) & (X ^ FULL)
    for _ in range(r):
        n = step(X, c)
        if n == c:
            break                        # the child has settled; more rounds change nothing
        c = n
    return c


def round_(M, X, r, w):
    """one two-scale round: mother step, then a child call if the window is not empty"""
    u = step(M, w)
    byte = pext(u)
    if byte == 0:
        return u
    return u & BODY | pdep(reduce(child(X, byte, r))) & (M ^ FULL)


def machine(M, X, seed, r):
    """final word and the first t with w_{t+1} = w_t"""
    w, t = seed, 0
    while True:
        n = round_(M, X, r, w)
        if n == w:
            return w, t
        w, t = n, t + 1


def flood(wall, seed):
    w, t = seed & (wall ^ FULL), 0
    while True:
        n = step(wall, w)
        if n == w:
            return w, t
        w, t = n, t + 1


# ---------------------------------------------------------------- the fine grid 8 x 8 x 8

FINE = [(X, Y, Z) for Z in range(8) for Y in range(8) for X in range(8)]
FINE_NB = [[a + 8 * b + 64 * c for a, b, c in ((X + 1, Y, Z), (X - 1, Y, Z), (X, Y + 1, Z),
                                               (X, Y - 1, Z), (X, Y, Z + 1), (X, Y, Z - 1))
            if 0 <= a < 8 and 0 <= b < 8 and 0 <= c < 8] for X, Y, Z in FINE]
FINE_BLOCK = [idx(X // 2, Y // 2, Z // 2) for X, Y, Z in FINE]
FINE_CHILD = [idx(X - 4, Y - 4, Z - 4) if min(X, Y, Z) >= 4 else -1 for X, Y, Z in FINE]


def truth(M, X, seed):
    """breadth-first flood of the fine grid, read out once per 2 x 2 x 2 block"""
    free = [not (X >> c & 1) if c >= 0 else not (M >> b & 1)
            for b, c in zip(FINE_BLOCK, FINE_CHILD)]
    stack = [p for p in range(512) if free[p] and seed >> FINE_BLOCK[p] & 1]
    for p in stack:
        free[p] = False                  # visited cells are taken off the free list
    word = 0
    while stack:
        p = stack.pop()
        word |= 1 << FINE_BLOCK[p]
        for q in FINE_NB[p]:
            if free[q]:
                free[q] = False
                stack.append(q)
    return word


# ---------------------------------------------------------------- ports

PORTS = [(k, d) for d in range(3) for k in range(8) if octant(k)[d] == 0]
FACE = [sum(1 << i for i in range(64) if OCT[k] >> i & 1 and coords(i)[d] == 0) for k, d in PORTS]
BCELL = [idx(*(2 + octant(k)[j] - UNIT[d][j] for j in range(3))) for k, d in PORTS]
BODY_ADJ = [[f != g and step(0, 1 << BCELL[f]) >> BCELL[g] & 1 == 1 for g in range(12)]
            for f in range(12)]
FAR_PAIRS = [(f, g) for f in range(12) for g in range(f + 1, 12) if not BODY_ADJ[f][g]]
PORT = {p: i for i, p in enumerate(PORTS)}


def components(X):
    out, rest = [], X ^ FULL
    while rest:
        c = flood(X, rest & -rest)[0]
        out.append(c)
        rest &= ~c
    return out


def port_sets(X):
    """E_f for the twelve ports"""
    comps = components(X)
    return [sum(c for c in comps if c & face) for face in FACE]


def signature(X):
    E = port_sets(X)
    return tuple(reduce(e) for e in E), tuple(E[f] & FACE[g] != 0 for f, g in FAR_PAIRS)


def cube_component(B, k):
    comp, stack = 1 << k, [k]
    while stack:
        a = stack.pop()
        for b in (a ^ 1, a ^ 2, a ^ 4):
            if not (B | comp) >> b & 1:
                comp |= 1 << b
                stack.append(b)
    return comp


def conditions(X):
    """ports that violate (A) and pairs of ports that violate (B)"""
    B, E = blocked(X), port_sets(X)
    live = [f for f in range(12) if not B >> PORTS[f][0] & 1]
    C = {f: cube_component(B, PORTS[f][0]) for f in live}
    return ([f for f in live if C[f] & ~reduce(E[f])],
            [(f, g) for f, g in FAR_PAIRS if f in C and g in C and C[f] == C[g]
             and not E[f] & FACE[g]])


def only_open(*cells):
    """the mother wall that leaves exactly these body cells open"""
    return BODY & ~sum(1 << i for i in set(cells))


def predicted_truth(M, X, seed):
    """Lemma 5: flood of the body with the extra edges J, then the union of the sets O"""
    O, J = signature(X)
    linked = [p for p, j in zip(FAR_PAIRS, J) if j]
    free = BODY & ~M
    body = seed
    while True:
        n = step(FULL ^ free, body)
        for f, g in linked:
            for a, b in ((f, g), (g, f)):
                if body >> BCELL[a] & 1:
                    n |= free & 1 << BCELL[b]
        if n == body:
            break
        body = n
    window = 0
    for f in range(12):
        if body >> BCELL[f] & 1:
            window |= O[f]
    return body | pdep(window)


# ---------------------------------------------------------------- samples

def sample_mother(rng):
    """an open-window mother wall and a nonempty seed of open body cells"""
    while True:
        M = rng.cells(rng.pick([0, 15, 30, 50, 70, 85])) & BODY
        free = [i for i in range(64) if (BODY & ~M) >> i & 1]
        if free:
            return M, sum(1 << i for i in {rng.pick(free) for _ in range(rng.pick([1, 1, 1, 2, 3]))})


def sample_child(rng):
    kind = rng.below(10)
    if kind < 6:
        return rng.cells(rng.pick([5, 15, 30, 45, 60]))
    if kind < 8:
        return inflate(rng.below(256)) | rng.cells(20)
    X = 0                                 # thin sheets that separate octants
    for _ in range(1 + rng.below(3)):
        d, v, noise = rng.below(3), rng.below(4), rng.cells(90)
        X |= noise & sum(1 << i for i in range(64) if coords(i)[d] == v)
    return X


ROWS = sum(cell(x, 0, 1) | cell(x, 1, 0) for x in range(4))
WALL_ROWS = FULL ^ ROWS
WALL_ROWS_6 = FULL ^ (ROWS | OCT[6])
WALL_SKELETON = 0x0660699669870671
WALL_CORNER = 0x4C00CC0000000000
WALL_TWO_ROOMS = FULL ^ (FACE[PORT[0, 0]] | OCT[1])
WALL_ROOM_AND_CELL = FULL ^ (OCT[0] | OCT[1] | cell(3, 3, 0))


# ---------------------------------------------------------------- Part 1

def part1():
    t = Tally()
    for i in range(64):
        x, y, z = coords(i)
        near = sum(cell(a, b, c) for a in range(4) for b in range(4) for c in range(4)
                   if abs(a - x) + abs(b - y) + abs(c - z) <= 1)
        t.add(step(0, 1 << i) == near, i)
    t.report("Section 2: the step without a wall lights a cell and its face neighbours, every cell", 64)
    rng, t = Rng(1), Tally()
    for _ in range(1000):
        X, w = rng.cells(30), rng.cells(20)
        t.add(step(X, w) == sum(1 << i for i in range(64) if not X >> i & 1
                                and step(0, 1 << i) & w), (X, w))
    t.report("Section 2: the step with a wall, cell by cell, sample", 1000)
    check("Section 2: window cell k is (2,2,2) + k, and the eight cells form the mask 0xCC00CC0000000000",
          ([42 + o for o in OFF], pdep(0xFF)),
          ([idx(*(2 + a for a in octant(k))) for k in range(8)], WINDOW))
    check("Section 2: octant k of the child is the block 2k + {0,1}^3",
          OCT, [sum(cell(*(2 * a + e for a, e in zip(octant(k), octant(j)))) for j in range(8))
                for k in range(8)])
    check("Section 2: extracting after depositing returns every byte",
          [pext(pdep(b)) for b in range(256)], list(range(256)))
    edges = sorted((i, j) for i in range(64) if BODY >> i & 1 for j in range(64)
                   if WINDOW >> j & 1 and step(0, 1 << i) >> j & 1)
    check("Lemma 1 (b): the edges between body and window are the 12 ports, no body cell has two",
          (edges, len({i for i, _ in edges})),
          (sorted((BCELL[f], 42 + OFF[PORTS[f][0]]) for f in range(12)), 12))
    check("Lemma 1 (c): 12 of the 66 pairs of port cells are adjacent, those with equal direction "
          "and adjacent octants",
          (sorted((f, g) for f in range(12) for g in range(f + 1, 12) if BODY_ADJ[f][g]), len(FAR_PAIRS)),
          (sorted((f, g) for f in range(12) for g in range(f + 1, 12) if PORTS[f][1] == PORTS[g][1]
                  and PORTS[f][0] ^ PORTS[g][0] in (1, 2, 4)), 54))


# ---------------------------------------------------------------- Part 2

def part2():
    budgets = [0, 1, 2, 3, 5, 8, 32, 63, 70]
    rng = Rng(2)
    final, rounds, zero, order, chain = Tally(), Tally(), Tally(), Tally(), Tally()
    shorter = 0
    for n in range(600):
        X = sample_child(rng)
        M, s = sample_mother(rng) if n % 4 else (0, 1)
        W = M | pdep(blocked(X))
        R, T = flood(W, s)
        runs = [machine(M, X, s, r) for r in budgets]
        for r, (w, _) in zip(budgets, runs):
            final.add(w == R, (X, M, s, r))
        times = [q for _, q in runs]
        rounds.add(times[0] == T and all(a >= b for a, b in zip(times, times[1:])), (X, M, s))
        shorter += times[-1] < T
        w = v = s
        low, high = s, s
        same = nested = True
        for _ in range(T + 1):
            w, v = round_(M, X, 0, w), step(W, v)
            same &= w == v
            low, high = round_(M, X, 2, low), round_(M, X, 63, high)
            nested &= v & ~low == 0 and low & ~high == 0 and high & ~R == 0
        zero.add(same, (X, M, s))
        chain.add(nested, (X, M, s))
        a, b = rng.cells(40) & ~W, rng.cells(40)
        order.add(round_(M, X, 0, a) == step(W, a)
                  and round_(M, X, 63, b) == round_(M, X, 200, b), (X, M, a, b))
    final.report("Theorem 1: the final word is the one-scale flood with the walls M and the blocked "
                 "octants, 600 sample configurations, r = 0, 1, 2, 3, 5, 8, 32, 63, 70", 5400)
    rounds.report("Theorem 1: the number of rounds never grows with r, and for r = 0 it is that of the "
                  "one-scale flood", 600)
    check("Theorem 1: a large budget does shorten some of these runs", shorter > 0, True)
    zero.report("Theorem 1: the run with r = 0 is the one-scale flood step by step", 600)
    chain.report("Theorem 1: flood, r = 2, r = 63 and final word are nested in every round", 600)
    order.report("Theorem 1: single rounds, r = 0 against the step and r = 63 against r = 200", 600)
    X = OCT[3]
    check("Section 9.1, example of 38.43.3: child wall octant 3, window byte 0x01, three child rounds",
          (child(X, 1, 3), reduce(child(X, 1, 3))), (0x037737FF33FF33FF, 0xF7))
    check("Section 9.1, same child wall: from cell 0 of a free mother the run ends with every cell but "
          "window cell 3 lit, after 9 rounds for r = 0 and 7 rounds for r = 1, 3, 32, and this is the truth",
          ([machine(0, X, 1, r) for r in (0, 1, 3, 32)], truth(0, X, 1)),
          ([(0xFFFF7FFFFFFFFFFF, 9)] + 3 * [(0xFFFF7FFFFFFFFFFF, 7)], 0xFFFF7FFFFFFFFFFF))
    slow = 0x64782D42E2BF14B9
    check("Section 9.1, budget wall of 38.43.2: the child needs exactly 32 rounds from byte 0x01, but it "
          "has no blocked octant, and the mother ends with the same word for r = 0, 31, 32",
          (flood(slow, inflate(1))[1], blocked(slow), {machine(0, slow, 1, r)[0] for r in (0, 31, 32)}),
          (32, 0, {FULL}))
    f = PORT[0, 0]
    M, s = only_open(BCELL[f]), 1 << BCELL[f]
    check("Section 9.1, budget wall: it fills the face of port (0,x); with only that port open the final "
          "window byte is 0xFF for r = 0, 31, 32 and the true one is empty",
          (FACE[f] & ~slow, {pext(machine(M, slow, s, r)[0]) for r in (0, 31, 32)}, pext(truth(M, slow, s))),
          (0, {0xFF}, 0))


# ---------------------------------------------------------------- Part 3

def part3():
    rng = Rng(3)
    t = Tally()
    for _ in range(300):
        X = sample_child(rng)
        for _ in range(5):
            M, s = sample_mother(rng)
            t.add(predicted_truth(M, X, s) == truth(M, X, s), (X, M, s))
    t.report("Lemma 5: truth from ports and signature against the fine flood, 300 sample child walls", 1500)
    sets, joins, sym, reduced = Tally(), Tally(), Tally(), Tally()
    for _ in range(100):
        X = sample_child(rng)
        O, J = signature(X)
        E = port_sets(X)
        for f in range(12):
            sets.add(pext(truth(only_open(BCELL[f]), X, 1 << BCELL[f])) == O[f], (X, f))
        for (f, g), j in zip(FAR_PAIRS, J):
            w = truth(only_open(BCELL[f], BCELL[g]), X, 1 << BCELL[f])
            joins.add((w >> BCELL[g] & 1 == 1) == j, (X, f, g))
            sym.add((E[f] & FACE[g] != 0) == (E[g] & FACE[f] != 0), (X, f, g))
        # throw away every open cell that no port reaches: the signature stays the same
        seen = 0
        for e in E:
            seen |= e
        Y = FULL ^ seen
        M, s = sample_mother(rng)
        reduced.add(signature(Y) == (O, J) and truth(M, X, s) == truth(M, Y, s), X)
    sets.report("Theorem 2: one open port cell reads the octant set O(f) from the truth, 100 sample "
                "walls and 12 ports", 1200)
    joins.report("Theorem 2: two open port cells read J(f,g) from the truth, 100 sample walls and 54 "
                 "pairs", 5400)
    sym.report("Section 2: J is symmetric, same walls", 5400)
    reduced.report("Theorem 2: walling up the open cells that no port reaches changes neither the "
                   "signature nor the truth, same walls", 100)


# ---------------------------------------------------------------- Part 4

def witnesses(X, badA, badB):
    for f in badA:
        yield only_open(BCELL[f]), 1 << BCELL[f]
    for f, g in badB:
        yield only_open(BCELL[f], BCELL[g]), 1 << BCELL[f]


def part4():
    rng = Rng(4)
    walls = [sample_child(rng) for _ in range(250)]
    # neighbours of the two walls that satisfy (A) and violate (B)
    for base in (WALL_ROWS, WALL_SKELETON):
        for _ in range(150):
            X = base
            for _ in range(1 + rng.below(3)):
                X ^= 1 << rng.below(64)
            walls.append(X)
    solid, sound, wit, exact, same = Tally(), Tally(), Tally(), Tally(), Tally()
    kinds = {"exact": 0, "fails (A)": 0, "fails only (B)": 0}
    for X in walls:
        S = inflate(blocked(X))
        badA, badB = conditions(X)
        kinds["fails (A)" if badA else "fails only (B)" if badB else "exact"] += 1
        same.add((signature(X) == signature(S)) == (not badA and not badB), X)
        for _ in range(2):
            M, s = sample_mother(rng)
            w, v = machine(M, X, s, rng.pick([0, 1, 3, 32]))[0], truth(M, X, s)
            solid.add(w == truth(M, S, s), (X, M, s))
            sound.add(v & ~w == 0, (X, M, s))
            if not badA and not badB:
                exact.add(w == v, (X, M, s))
        wit.add(all(machine(M, X, s, r)[0] != truth(M, X, s)
                    for M, s in witnesses(X, badA, badB) for r in (0, 3)), X)
        if not badA and not badB:
            for f in range(12):
                for g in range(12):
                    M, s = only_open(BCELL[f], BCELL[g]), 1 << BCELL[f]
                    exact.add(machine(M, X, s, 1)[0] == truth(M, X, s), (X, f, g))
    check("Theorem 3: the 550 sample walls contain all three kinds", kinds,
          {"exact": 249, "fails (A)": 248, "fails only (B)": 53})
    same.report("Theorem 3: (A) and (B) hold exactly when the wall and its solid part have the same "
                "signature", 550)
    solid.report("Theorem 3 (1): the machine computes the truth of the solid part of the wall", 1100)
    sound.report("Theorem 3 (2): the final word contains the truth", 1100)
    wit.report("Theorem 3 (3): every violated condition gives a mother wall and a seed on which the "
               "final word is wrong", 550)
    exact.report("Theorem 3 (3): for the walls with (A) and (B) the final word is the truth, all 144 "
                 "port configurations and 2 sample configurations each", 146 * 249)

    check("Section 9.2: seven walls hide the corner of octant 7: final word all ones, truth lacks bit 63",
          ({machine(0, WALL_CORNER, 1, r)[0] for r in (0, 1, 3, 32)}, truth(0, WALL_CORNER, 1)),
          ({FULL}, 0x7FFFFFFFFFFFFFFF))
    check("Section 9.2: this wall has the signature of the solid octant 7 and of no other solid wall",
          [b for b in range(256) if signature(inflate(b)) == signature(WALL_CORNER)], [0x80])
    b38, b26, b41 = idx(2, 1, 2), idx(2, 2, 1), idx(1, 2, 2)
    check("Section 9.3, two rows: wall, blocked octants, (A) holds, (B) fails",
          (WALL_ROWS, blocked(WALL_ROWS), conditions(WALL_ROWS)[0], conditions(WALL_ROWS)[1] != []),
          (0xFFFFFFFFFFF0FF0F, 0xFC, [], True))
    check("Section 9.3, two rows: the pairs that violate (B) are (0,y),(1,y) against (0,z),(1,z)",
          sorted((PORTS[f], PORTS[g]) for f, g in conditions(WALL_ROWS)[1]),
          [((0, 1), (0, 2)), ((0, 1), (1, 2)), ((1, 1), (0, 2)), ((1, 1), (1, 2))])
    M = only_open(b38, b26)
    check("Section 9.3, two rows: only body cells 38 and 26 open, seed 38: final word and truth",
          ({machine(M, WALL_ROWS, 1 << b38, r)[0] for r in (0, 1, 3, 32)}, truth(M, WALL_ROWS, 1 << b38)),
          ({0x00000C4004000000}, 0x00000C4000000000))
    skeleton = sum(1 << i for i in range(64) if sum(a in (0, 3) for a in coords(i)) >= 2)
    core = sum(cell(x, y, z) for x in (1, 2) for y in (1, 2) for z in (1, 2)) | cell(0, 1, 1)
    frame = skeleton & ~(cell(0, 0, 0) | cell(0, 1, 0) | cell(0, 0, 1))
    check("Section 9.4, frame and core: the wall word, two components that each meet all eight octants",
          (FULL ^ (frame | core), sorted(components(WALL_SKELETON)), [reduce(c) for c in (frame, core)]),
          (WALL_SKELETON, sorted([frame, core]), [0xFF, 0xFF]))
    check("Section 9.4, frame and core: no blocked octant, (A) holds, the violations of (B) all contain "
          "the port (0,x), whose face has the single open cell (0,1,1)",
          (blocked(WALL_SKELETON), conditions(WALL_SKELETON)[0],
           {PORTS[f] for f, _ in conditions(WALL_SKELETON)[1]},
           len(conditions(WALL_SKELETON)[1]), FACE[PORT[0, 0]] & ~WALL_SKELETON),
          (0, [], {(0, 0)}, 9, cell(0, 1, 1)))
    M = only_open(b38, b41)
    check("Section 9.4, frame and core: only body cells 38 and 41 open, seed 38: final word and truth",
          ({machine(M, WALL_SKELETON, 1 << b38, r)[0] for r in (0, 1, 3, 32)},
           truth(M, WALL_SKELETON, 1 << b38)),
          ({0xCC00CE4000000000}, 0xCC00CC4000000000))
    M = only_open(b38, b26, idx(1, 2, 1), idx(1, 3, 1), idx(1, 3, 2), idx(1, 3, 3))
    check("Section 9.5, two rows and octant 6: blocked octants, (A) holds, window byte 0x43 against 0x03",
          (blocked(WALL_ROWS_6), conditions(WALL_ROWS_6)[0],
           pext(machine(M, WALL_ROWS_6, 1 << b38, 3)[0]), pext(truth(M, WALL_ROWS_6, 1 << b38))),
          (0xBC, [], 0x43, 0x03))


# ---------------------------------------------------------------- Part 5

def predicted_four():
    out = set()
    for f in range(12):
        corner = [i for i in range(64) if FACE[f] >> i & 1 and all(a in (0, 3) for a in coords(i))]
        c = 1 << corner[0]
        near = step(0, c) ^ c
        out |= {FACE[f], near | FACE[f] & ~near & ~c}
    return out


def part5():
    lines = []
    for i in range(64):
        for d in range(3):
            if coords(i)[d] == 0:
                lines.append(sum(1 << i + e * (1, 4, 16)[d] for e in range(4)))
    bits = [1 << i for i in range(64)]
    wrong, split, isolated, clean = [], [], {}, Tally()
    total = 0
    for n in range(5):
        for combo in combinations(bits, n):
            X = sum(combo)
            total += 1
            free = X ^ FULL
            w = step(X, free & -free)
            while True:
                v = step(X, step(X, w))
                if v == w:
                    break
                w = v
            if w == free:                # connected: every port with an open cell sees everything
                if n == 4 and X in FACE:
                    wrong.append(X)
                continue
            split.append(X)
            comps = components(X)
            single = [c for c in comps if c & (c - 1) == 0]
            degree = bin(step(0, single[0]) ^ single[0]).count("1") if single else -1
            isolated[n, len(comps), len(single), degree] = \
                isolated.get((n, len(comps), len(single), degree), 0) + 1
            clean.add(len({c for c in comps for line in lines if not line & X and line & c}) == 1, X)
            if any(conditions(X)):
                wrong.append(X)
    check("Theorem 4: number of child walls with at most four cells", total,
          sum(comb(64, n) for n in range(5)))
    check("Lemma 6: a disconnected open set is one component and one isolated cell: 8 corners for "
          "three walls, 480 corners and 24 edge cells for four",
          isolated, {(3, 2, 1, 3): 8, (4, 2, 1, 3): 480, (4, 2, 1, 4): 24})
    clean.report("Lemma 6: the lines without a wall lie in one component, all disconnected cases", 512)
    check("Theorem 4: the walls with at most four cells that violate (A) or (B) are the 24 predicted ones",
          (len(wrong), sorted(wrong)), (24, sorted(predicted_four())))
    t = Tally()
    for X in wrong:
        f = conditions(X)[0][0]
        M, s = only_open(BCELL[f]), 1 << BCELL[f]
        t.add(machine(M, X, s, 3)[0] & ~truth(M, X, s) != 0, X)
    t.report("Theorem 4: each of the 24 walls violates (A), with a wrong final word", 24)
    rng, t = Rng(5), Tally()
    for _ in range(400):
        X = 0
        while bin(X).count("1") < 4:
            X |= 1 << rng.below(64)
        if X in wrong:
            continue
        M, s = sample_mother(rng)
        t.add(machine(M, X, s, 3)[0] == truth(M, X, s), (X, M, s))
    t.report("Theorem 4: final word against the fine flood for other four-cell walls, sample", 400)


# ---------------------------------------------------------------- Part 6

L = 57


def octant_sets(X):
    """O(k) for the octants 0..6 if (N1) holds, otherwise None"""
    O, _ = signature(X)
    out = {}
    for f, (k, _) in enumerate(PORTS):
        if out.setdefault(k, O[f]) != O[f]:
            return None
    return [out[k] for k in range(7)]


def violates_n2(X):
    O, J = signature(X)
    return [(a, b) for (f, g), j in zip(FAR_PAIRS, J) for a, b in ((f, g), (g, f))
            if O[a] >> PORTS[b][0] & 1 and not j]


def union(sets, P):
    out = 0
    for k in range(7):
        if P >> k & 1:
            out |= sets[k]
    return out


def closed(S):
    """an octant set together with its neighbours in the cube graph"""
    out = S
    for k in range(8):
        if S >> k & 1:
            out |= 1 << (k ^ 1) | 1 << (k ^ 2) | 1 << (k ^ 4)
    return out


def settled_table(sets):
    """byte seen at the true final word -> set of true windows with that byte"""
    table = {}
    for P in range(128):
        W = union(sets, P)
        table.setdefault(closed(W) | P, set()).add(W)
    return table


def one_port_each(P):
    """one open port cell for each octant of P, all of them seeds"""
    cells = [BCELL[next(f for f in range(12) if PORTS[f][0] == k)] for k in range(7) if P >> k & 1]
    return only_open(*cells), sum(1 << c for c in cells)


def settled_configuration(X, P):
    """the configuration of P: true window, byte seen there, no further body cell is reached"""
    M, s = one_port_each(P)
    T = truth(M, X, s)
    return pext(T), pext(step(M, T)), T & BODY == s


def run(M, seed, rule, limit):
    """w_{t+1} = body part of the step, window byte rule(t, bytes seen so far)"""
    w, seen, words = seed, [], [seed]
    for t in range(limit):
        u = step(M, w)
        seen.append(pext(u))
        w = u & BODY | pdep(rule(t, seen))
        words.append(w)
    return words


def listen_and_probe(sets):
    """the rule of Theorem 5: silent for L - 1 rounds, one probe, final once nothing is new"""
    state = {"final": None}

    def rule(t, seen):
        if state["final"] is None and t % L == L - 1:
            answer = union(sets, seen[t])
            if t >= 2 * L - 1 and seen[t] == seen[t - L]:
                state["final"] = answer
            return answer
        return state["final"] or 0
    return rule


def clock_only(sets):
    """the rule of Theorem 6: depends on the round number and the present byte alone"""
    table = settled_table(sets)

    def rule(t, seen):
        if t < 9 * L:
            return union(sets, seen[t]) if t % L == L - 1 else 0
        return min(table.get(seen[t], {0}))
    return rule


def port_configurations():
    for f in range(12):
        for g in range(f, 12):
            yield only_open(BCELL[f], BCELL[g]), 1 << BCELL[f]


def part6():
    rng = Rng(6)
    limit = 9 * L + 5

    def served(X, make, extra):
        """the run ends with the truth, and stays there, on ports and sample configurations"""
        sets = octant_sets(X)
        bad = 0
        for M, s in list(port_configurations()) + [sample_mother(rng) for _ in range(extra)]:
            words = run(M, s, make(sets), limit)
            bad += not words[-1] == words[-2] == words[-3] == truth(M, X, s)
        return bad

    check("Theorem 5: the corner wall 0x4C00CC0000000000 violates (A) and satisfies (N1), (N2)",
          (conditions(WALL_CORNER)[0] != [], octant_sets(WALL_CORNER), violates_n2(WALL_CORNER)),
          (True, [0x7F] * 7, []))
    check("Theorem 5: listen and probe serves it, 78 port and 60 sample configurations",
          served(WALL_CORNER, listen_and_probe, 60), 0)
    two = octant_sets(WALL_TWO_ROOMS)
    check("Section 9.6, two closed rooms: wall word, blocked octants, (N1) with O(0) = {0}, O(1) = {1}, "
          "(N2), and no solid wall has this signature",
          (WALL_TWO_ROOMS, blocked(WALL_TWO_ROOMS), two, violates_n2(WALL_TWO_ROOMS),
           [b for b in range(256) if signature(inflate(b)) == signature(WALL_TWO_ROOMS)]),
          (0xFFFFFFFFFF22FF22, 0xFC, [1, 2, 0, 0, 0, 0, 0], [], []))
    check("Section 9.6: listen and probe serves the two rooms, 78 port and 60 sample configurations",
          served(WALL_TWO_ROOMS, listen_and_probe, 60), 0)
    first = [BCELL[PORT[p]] for p in ((0, 0), (3, 2), (5, 1))]
    second = [BCELL[PORT[p]] for p in ((1, 1), (2, 0), (4, 0))]
    got = []
    for cells in (first, second):
        M, s = only_open(*cells), sum(1 << c for c in cells)
        T = truth(M, WALL_TWO_ROOMS, s)
        got.append((pext(T), T & BODY == s, pext(step(M, T))))
    check("Section 9.6: two configurations with true windows {0} and {1} show the same byte 0x3F, so a "
          "rule without memory fails", got, [(0x01, True, 0x3F), (0x02, True, 0x3F)])

    served_walls, memory, clash, inexact = Tally(), Tally(), Tally(), 0
    while served_walls.cases < 40:
        X = rng.cells(rng.pick([30, 50, 60, 70, 75, 80, 85]))
        if rng.below(10) < 3:
            X |= inflate(rng.below(256))
        sets = octant_sets(X)
        if sets is None or violates_n2(X):
            continue
        inexact += conditions(X) != ([], [])
        configs = [sample_mother(rng) for _ in range(8)]
        served_walls.add(all(run(M, s, listen_and_probe(sets), limit)[-1] == truth(M, X, s)
                             for M, s in configs), X)
        if all(len(v) == 1 for v in settled_table(sets).values()):
            words = [(run(M, s, clock_only(sets), limit), truth(M, X, s)) for M, s in configs]
            memory.add(all(w[-1] == w[-2] == w[-3] == T for w, T in words), X)
        else:                            # two true final words with equal bytes, different windows
            shown = {}
            for P in range(128):
                window, byte, still = settled_configuration(X, P)
                shown.setdefault((byte, still), set()).add(window)
            clash.add(all(still for _, still in shown) and any(len(v) > 1 for v in shown.values()), X)
    served_walls.report("Theorem 5: listen and probe on sample walls with (N1) and (N2), 8 sample "
                        "configurations each", 40)
    check("Theorem 5: some of these walls are not exact for the machine of the book", inexact > 0, True)
    memory.report("Theorem 6: the rule that sees only the round and the present byte, on those of them "
                  "that satisfy (N3)", 28)
    clash.report("Theorem 6: the others have two true final words with the same byte and different "
                 "windows", 12)
    check("Theorem 6: the corner wall satisfies (N3), the two rooms do not",
          [all(len(v) == 1 for v in settled_table(octant_sets(X)).values())
           for X in (WALL_CORNER, WALL_TWO_ROOMS)], [True, False])
    check("Theorem 6: the rule without memory serves the corner wall, 78 port and 60 sample configurations",
          served(WALL_CORNER, clock_only, 60), 0)

    t = Tally()
    for X in [WALL_ROWS, WALL_SKELETON, WALL_ROWS_6] + sorted(predicted_four()):
        bad = violates_n2(X)
        ok = bad != []
        for f, g in bad:                 # the true word is not closed under the mother step
            M = only_open(BCELL[f], BCELL[g])
            T = truth(M, X, 1 << BCELL[f])
            ok &= step(M, T) & BODY & ~T == 1 << BCELL[g]
        t.add(ok, X)
    t.report("Theorem 5: (N2) fails for the walls of 9.3, 9.4, 9.5 and for the 24 walls of Theorem 4, and "
             "the mother step leaves the true word", 27)
    check("Theorem 5: (N1) fails for the wall that fills the face of port (0,x)",
          octant_sets(FACE[PORT[0, 0]]), None)

    sets, t, constant = octant_sets(WALL_ROWS), Tally(), Tally()

    def pulse(t_, seen):
        return union(sets, seen[t_]) if t_ % L == L - 1 else 0

    for n in range(400):
        M, s = sample_mother(rng)
        if n % 2:                         # half of the samples with random port cells opened
            M &= ~sum(1 << c for c in BCELL if rng.below(2))
        words = run(M, s, pulse, 2 * L)
        t.add(truth(M, WALL_ROWS, s) in words, (M, s))
    M, s = only_open(b := BCELL[PORT[0, 1]], BCELL[PORT[0, 2]]), 1 << b
    words, T = run(M, s, pulse, 2 * L + 2), truth(M, WALL_ROWS, s)
    constant.add(words[L] == T and words[L + 1] != T, "witness")
    t.report("Section 8: for the two rows a pulsing rule passes through the truth in every sample "
             "configuration", 400)
    constant.report("Section 8: on the configuration of Section 9.3 it leaves the truth in the next round", 1)

    X = WALL_ROOM_AND_CELL
    sets = octant_sets(X)
    check("Section 9.7, one room and one cell: wall word, blocked octants, (N1) with O(0) = O(1) = {0,1}, "
          "O(3) = {3}, (N2) and (N3)",
          (X, blocked(X), sets, violates_n2(X), all(len(v) == 1 for v in settled_table(sets).values())),
          (0xFFFFFFFFFF007F00, 0xF4, [3, 3, 0, 8, 0, 0, 0], [], True))
    check("Section 9.7: with one port cell of octant 0 the true window is {0,1} and the byte seen there is "
          "0x3F", settled_configuration(X, 0x01), (0x03, 0x3F, True))
    M, s = one_port_each(0x3F)
    words = run(M, s, lambda t_, seen: 0x03 if seen[t_] == 0x3F else 0, 6)
    check("Section 9.7: with port cells of the octants 0 to 5 a rule that answers {0,1} to 0x3F sees 0x3F "
          "in every round and stays at the window {0,1}, the true one is {0,1,3}",
          ([pext(step(M, w)) for w in words], [pext(w) for w in words[1:]], settled_configuration(X, 0x3F)[0]),
          ([0x3F] * 7, [0x03] * 6, 0x0B))
    check("Section 9.7: the rule that sees the round and the present byte serves this wall, 78 port and 60 "
          "sample configurations", served(X, clock_only, 60), 0)


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
    part6()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)
