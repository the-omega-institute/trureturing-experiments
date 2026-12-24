#!/usr/bin/env python3
"""Finite checks for towers of nested tiles that obey the 1:b scale law at every level.

All decisions use exact integers and Fractions.  Floating point is used only to
find trial vectors for eigenvalue bounds; the bounds themselves are exact.
Random samples use fixed seeds and are labelled as samples.  The statements and
the proofs are in scale-law-towers.md.

Conventions: for zoom b=2 in dimension 3 a tile is a 64-bit word, and the cell
(x,y,z) is bit x+4y+16z.  Blocks and window cells are numbered J=Jx+2Jy+4Jz, and
a profile is written as the string of its eight values for J=0,...,7.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/scale-law-towers.py
"""
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, inf

CHECKS = 0
FAILURES = 0


def check(label, got, expected=True):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


pop = int.bit_count

# ---------------------------------------------------------------------------
# 1. The 64-bit tile
# ---------------------------------------------------------------------------
FULL = 2 ** 64 - 1
CELL = [(i & 3, i >> 2 & 3, i >> 4 & 3) for i in range(64)]
BIT = {p: i for i, p in enumerate(CELL)}


def l1(p, q):
    return sum(abs(x - y) for x, y in zip(p, q))


BALL = [[sum(1 << j for j in range(64) if l1(p, CELL[j]) <= r) for r in range(13)]
        for p in CELL]
CUBE = [(J & 1, J >> 1 & 1, J >> 2) for J in range(8)]
WIN = [BIT[tuple(2 + j for j in J)] for J in CUBE]
OCT = [[BIT[tuple(2 * j + k for j, k in zip(J, K))] for K in CUBE] for J in CUBE]
OCTMASK = [sum(1 << p for p in o) for o in OCT]
WINMASK = sum(1 << p for p in WIN)


def axis_map(p):
    return [sum((J >> p[a] & 1) << a for a in range(3)) for J in range(8)]


AXES = [axis_map(p) for p in permutations(range(3))]


def word(*cells):
    return sum(1 << BIT[c] for c in cells)


def dilate(S):
    """One closed six-neighbour step without walls."""
    out = S
    for i in range(64):
        if S >> i & 1:
            out |= BALL[i][1]
    return out


def dist(S, p):
    if not S:
        return inf
    r = 0
    while not S & BALL[p][r]:
        r += 1
    return r


def half_up(m):
    return m if m == inf else (m + 1) // 2


def alpha(S):
    return tuple(dist(S, p) for p in WIN)


def beta(S):
    return tuple(half_up(max(dist(S, p) for p in o)) for o in OCT)


def pext(S):
    return sum((S >> WIN[J] & 1) << J for J in range(8))


def pdep(W):
    return sum(1 << WIN[J] for J in range(8) if W >> J & 1)


def coarsen(S):
    return sum((S & OCTMASK[J] == OCTMASK[J]) << J for J in range(8))


def inflate(W):
    return sum(OCTMASK[J] for J in range(8) if W >> J & 1)


def law_times(coarse, fine, tmax=10):
    """For t=0..tmax: does PEXT(F^t coarse) = Coarsen(F^2t fine) hold?"""
    out = []
    for _ in range(tmax + 1):
        out.append(pext(coarse) == coarsen(fine))
        coarse = dilate(coarse)
        fine = dilate(dilate(fine))
    return out


def act(v, q):
    return tuple(v[q[J]] for J in range(8))


def orbit(v):
    return {act(v, q) for q in AXES}


def turn(S, p):
    """Permute the axes of a word: alpha(turn(S,p)) = act(alpha(S), axis_map(p))."""
    return sum(1 << i for i, c in enumerate(CELL) if S >> BIT[tuple(c[x] for x in p)] & 1)


def prof(s):
    return tuple(map(int, s))


check("the window cells v_J are bits 42,43,46,47,58,59,62,63, and the block O_7 is the window",
      (WIN, OCTMASK[7] == WINMASK), ([42, 43, 46, 47, 58, 59, 62, 63], True))
check("clean pairs PDEP(W) over Inflate(W) obey the law for t=0..10, all 256 words W",
      all(all(law_times(pdep(W), inflate(W))) for W in range(256)))

# ---------------------------------------------------------------------------
# 2. Attainable pairs (alpha,beta), b=2, d=3, from scratch
# ---------------------------------------------------------------------------


def lipschitz(top):
    """All functions on the cube with values 0..top and steps of size at most 1."""
    out = [()]
    for J in range(8):
        out = [t + (r,) for t in out for r in range(top + 1)
               if all(abs(t[i] - r) <= pop(i ^ J) for i in range(J))]
    return out


ALLOWED = {}          # window profile -> largest set with that profile
for a in lipschitz(9):
    U = FULL
    for J in range(8):
        if a[J]:
            U &= ~BALL[WIN[J]][a[J] - 1]
    if all(U & BALL[WIN[J]][a[J]] for J in range(8)):
        ALLOWED[a] = U
REPS = [a for a in ALLOWED if a == min(orbit(a))]
check("nonempty words have 917 window profiles, 278 up to permutation of the axes",
      (len(ALLOWED), len(REPS)), (917, 278))


def minimal(sets):
    """Inclusion-minimal members of a family of bit sets."""
    out = []
    for f in sorted(set(sets), key=pop):
        for g in out:
            if not g & ~f:
                break
        else:
            out.append(f)
    return out


def witness(S, todo, need):
    """Search all choices of cells u_J.  todo: for each open block the eight balls
    of which one must be missed; need: sets that must be met.  Returns a word or 0."""
    best = None
    rest = []
    for balls in todo:
        options = []
        for m in balls:
            if not S & m:
                options = None
                break
            T = S & ~m
            if T not in options and all(T & x for x in need):
                options.append(T)
        if options is None:
            continue
        if not options:
            return 0
        rest.append(balls)
        if best is None or len(options) < len(best[0]):
            best = (options, balls)
    if best is None:
        return S
    rest = [x for x in rest if x is not best[1]]
    for T in best[0]:
        if any(T != K and not T & ~K for K in best[0]):
            continue
        found = witness(T, rest, need)
        if found:
            return found
    return 0


BETAS = defaultdict(list)
for b in lipschitz(5):
    BETAS[b[7]].append(b)
MUST = [[[BALL[p][2 * b] for p in OCT[J]] for b in range(6)] for J in range(8)]
MISS = [[[BALL[p][2 * b - 2] for p in OCT[J]] for b in range(1, 6)] for J in range(8)]
WITNESS = {}
refuted = 0
for a in REPS:
    U = ALLOWED[a]
    base = [U & BALL[WIN[J]][a[J]] for J in range(8)]
    fits = [[all(U & m for m in MUST[J][b]) for b in range(6)] for J in range(8)]
    for b in BETAS[half_up(max(a))]:
        S = 0
        if all(fits[J][b[J]] for J in range(8)):
            need = minimal(base + [U & m for J in range(8) for m in MUST[J][b[J]]])
            S = witness(U, [MISS[J][b[J] - 1] for J in range(8) if b[J]], need)
        if S:
            WITNESS[a, b] = S
        else:
            refuted += 1
PAIRS = {(act(a, q), act(b, q)) for a, b in WITNESS for q in AXES}
check("exhaustive search: 60948 attainable pairs with alpha up to axis permutation, 67224 candidates refuted",
      (len(WITNESS), refuted), (60948, 67224))
check("205424 attainable pairs of nonempty words", len(PAIRS), 205424)
check("1105 block profiles, 757 of them are also window profiles",
      (len({b for _, b in PAIRS}), len({b for _, b in PAIRS} & set(ALLOWED))), (1105, 757))
check("every seventh witness word has the claimed pair, recomputed from distances",
      all((alpha(S), beta(S)) == k for k, S in list(WITNESS.items())[::7]))

rnd = random.Random(39016)


def random_word():
    p = rnd.choice((.02, .05, .1, .2, .3, .5, .7, .9, .97))
    return sum(1 << i for i in range(64) if rnd.random() < p)


sample = [w for w in (random_word() for _ in range(3000)) if w]
check("the pairs of 3000 random words (sample) are all in the list, and permuting the axes permutes the profiles",
      all((alpha(w), beta(w)) in PAIRS for w in sample)
      and all((alpha(turn(w, p)), beta(turn(w, p))) == (act(alpha(w), axis_map(p)), act(beta(w), axis_map(p)))
              for w in sample[:200] for p in permutations(range(3))))

# ---------------------------------------------------------------------------
# 3. The criterion against literal iteration of the step
# ---------------------------------------------------------------------------
by_alpha = defaultdict(list)
for (a, b), S in WITNESS.items():
    by_alpha[a].append(S)
keys = list(WITNESS)
agree, holds = True, Counter()
for n in range(600):
    a, b = rnd.choice(keys)
    fine = WITNESS[a, b]
    if n % 3 and min(orbit(b)) in by_alpha:       # a coarse word chosen to obey the law
        p = next(p for p in permutations(range(3)) if act(b, axis_map(p)) in by_alpha)
        back = tuple(p.index(x) for x in range(3))
        coarse = turn(rnd.choice(by_alpha[act(b, axis_map(p))]), back)
    else:
        coarse = WITNESS[rnd.choice(keys)]
    lit = law_times(coarse, fine)
    agree &= all(lit) == (alpha(coarse) == beta(fine)) == all(lit[:6])
    holds[all(lit)] += 1
check("law for t=0..10 by iteration <=> alpha(S_k)=beta(S_(k-1)) <=> law for t=0..5, 600 pairs of nonempty words (sample)",
      agree and min(holds.values()) > 100)
corner = word((0, 0, 0))
check("the pair ({(0,0,0)} over the empty tile) passes t=0..5 and fails from t=6 on",
      law_times(corner, 0), [True] * 6 + [False] * 5)
tower = [0, corner, word((2, 2, 0)), word((3, 2, 0), (2, 3, 0), (3, 3, 0)),
         word((3, 1, 0), (3, 3, 1)), word((3, 1, 0), (3, 3, 1))]
check("the tower empty,...,empty,{000},{220},{320,230,330},{310,331},{310,331},... obeys the law except at its first nonempty level",
      [all(law_times(tower[i + 1], tower[i])) for i in range(5)] + [all(law_times(0, 0))],
      [False, True, True, True, True, True])

# ---------------------------------------------------------------------------
# 4. The graph of profiles
# ---------------------------------------------------------------------------


def essential(edges):
    """Edges that lie on bi-infinite walks."""
    while True:
        nodes = {a for a, _ in edges} & {b for _, b in edges}
        kept = {(a, b) for a, b in edges if a in nodes and b in nodes}
        if len(kept) == len(edges):
            return nodes, kept
        edges = kept


def successors(edges):
    out = defaultdict(list)
    for a, b in sorted(edges):
        out[a].append(b)
    return out


GAMMA = {(a, b) for a, b in PAIRS if b in ALLOWED}
V, E = essential(GAMMA)
OUT = successors(E)
check("the graph has 101685 edges; its part on bi-infinite walks has 584 profiles and 64536 edges",
      (len(GAMMA), len(V), len(E)), (101685, 584, 64536))
R = sorted(v for v in V if v[7] in (1, 2))
RS = set(R)
check("the class R of essential profiles with last entry 1 or 2 has 348 profiles and 36047 edges, and no edge leaves it",
      (len(R), sum(a in RS and b in RS for a, b in E), all(b in RS for a, b in E if a in RS)),
      (348, 36047, True))
index = {v: i for i, v in enumerate(R)}
reach1 = [sum(1 << index[b] for b in OUT[a]) for a in R]


def diameter(rows):
    n = len(rows)
    reach = [1 << i for i in range(n)]
    for steps in range(1, n + 1):
        new = []
        for i in range(n):
            m, r = reach[i], reach[i]
            while m:
                low = m & -m
                r |= rows[low.bit_length() - 1]
                m ^= low
            new.append(r)
        if all(r == (1 << n) - 1 for r in new):
            return steps
        if new == reach:
            return None
        reach = new


check("R is strongly connected with diameter 4", diameter(reach1), 4)
ZERO = (0,) * 8
ONE = {alpha(1 << i): i for i in (15, 51, 60)}
lone = {ZERO, *ONE}
wait0 = {v for v in V if v[7] == 0 and v != ZERO}
wait3 = {v for v in V if v[7] == 3 and v not in ONE}
check("outside R: the zero profile, the profiles of the one-cell tiles 15,51,60, 152 profiles with last entry 0 and 80 with last entry 3",
      (len(lone & V), len(wait0), len(wait3), len(V) - len(R)), (4, 152, 80, 236))
check("these four profiles have loops and are entered by nothing else",
      all((v, v) in E for v in lone) and all(a == b for a, b in E if b in lone))
check("the 232 others are entered only from the zero profile (152) or a one-cell profile (80) and lead only into R",
      all(a == ZERO for a, b in E if b in wait0) and all(a in ONE for a, b in E if b in wait3)
      and all(b in RS for a, b in E if a in wait0 | wait3))
check("the zero profile has 152 edges to other profiles, each one-cell profile has 36",
      [sum(b != v for b in OUT[v]) for v in [ZERO, *sorted(ONE)]], [152, 36, 36, 36])
loops = sorted(v for v in V if v in OUT[v])
check("237 constant profiles, 233 of them in R, 65 up to axis permutation",
      (len(loops), sum(v in RS for v in loops), len({min(orbit(v)) for v in loops})), (237, 233, 65))

# ---------------------------------------------------------------------------
# 5. How many steps must be tested
# ---------------------------------------------------------------------------


def forced(T):
    """Do nonempty towers that pass t=0..T at every level obey the whole law?"""
    cut = {v: tuple(min(x, T + 1) for x in v) for p in PAIRS for v in p}
    nodes, _ = essential({(cut[a], cut[b]) for a, b in PAIRS})
    seen = defaultdict(set)
    for a, b in PAIRS:
        if cut[a] in nodes and cut[b] in nodes:
            seen[cut[a]].add(a)
            seen[cut[b]].add(b)
    return all(len(s) == 1 for s in seen.values())


check("nonempty towers: testing t=0,1,2,3 at every level forces the law", forced(3))
below = word((3, 1, 0), (3, 3, 1))
middle = word((3, 3, 0), (3, 3, 1), (3, 0, 2), (1, 0, 3))
above = 0x108C00088080C800
check("testing t=0,1,2 does not: an explicit tower passes them at every level and fails exactly at one level, at t=3",
      [[t for t, good in enumerate(law_times(c, f)) if not good]
       for f, c in ((below, below), (below, middle), (middle, above), (above, above))],
      [[], [3], [], []])

# ---------------------------------------------------------------------------
# 6. Growth rate of the profile walks
# ---------------------------------------------------------------------------


def trial_vector(rows, rounds):
    """rows: list of dicts column -> weight.  Integer approximation of a Perron vector."""
    n = len(rows)
    x = [1.0] * n
    items = [[(j, float(w)) for j, w in r.items()] for r in rows]
    for _ in range(rounds):
        x = [sum(w * x[j] for j, w in r) for r in items]
        top = max(x)
        x = [v / top for v in x]
    return [max(1, round(v * 10 ** 18)) for v in x]


def bounds(rows, rounds=60):
    x = trial_vector(rows, rounds)
    q = [F(sum(w * x[j] for j, w in r.items()), x[i]) for i, r in enumerate(rows)]
    return min(q), max(q)


ROWS = [{index[b]: 1 for b in OUT[a]} for a in R]
lo, hi = bounds(ROWS)
check("130.533592536 < lambda < 130.533592537 for the profile walks (exact quotient bounds)",
      F("130.533592536") < lo <= hi < F("130.533592537"))


def charpoly(M):
    """Coefficients of det(x-M), leading first (Faddeev-LeVerrier, exact)."""
    n = len(M)
    C = [1]
    X = [[0] * n for _ in range(n)]
    for m in range(1, n + 1):
        X = [[sum(M[i][k] * X[k][j] for k in range(n) if M[i][k]) + (C[-1] if i == j else 0)
              for j in range(n)] for i in range(n)]
        tr = sum(M[i][k] * X[k][i] for i in range(n) for k in range(n) if M[i][k])
        assert tr % m == 0
        C.append(-tr // m)
    return C


def quotient(nodes, weight):
    """Coarsest partition in which the vertices of one class receive equal total weight
    from every class, and the matrix of these totals.  weight: dict (a,b) -> number."""
    pred = defaultdict(list)
    for (a, b), w in weight.items():
        pred[b].append((a, w))
    cls, k = {v: 0 for v in nodes}, 1
    while True:
        tot = {v: Counter() for v in nodes}
        for v in nodes:
            for a, w in pred[v]:
                tot[v][cls[a]] += w
        sig = {v: (cls[v], tuple(sorted(tot[v].items()))) for v in nodes}
        names = {s: i for i, s in enumerate(sorted(set(sig.values())))}
        if len(names) == k:
            break
        cls, k = {v: names[sig[v]] for v in nodes}, len(names)
    M = [None] * k
    for v in nodes:
        M[cls[v]] = [tot[v][j] for j in range(k)]
    return M


P24 = [1, -169, 5391, -48077, -39443, 1778935, -4401710, -4845514, 51335187, 131286607,
       50704235, -830651931, 317682383, 987170941, -1009618956, -401220340, 626276864,
       -212075336, -449789776, 38488600, 92707808, -15691744, -13336448, 877568, 774144]
Q = quotient(R, {(a, b): 1 for a, b in E if a in RS})
check("the quotient of R by numbers of predecessors has 38 classes and characteristic polynomial x^14 P(x), deg P = 24",
      (len(Q), charpoly(Q)), (38, P24 + [0] * 14))


def polymod(a, f, p):
    a = [x % p for x in a]
    while len(a) >= len(f):
        c = a[0]
        if c:
            for i in range(len(f)):
                a[i] = (a[i] - c * f[i]) % p
        a.pop(0)
    while a and not a[0]:
        a.pop(0)
    return a


def polymul(a, b, f, p):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return polymod(r, f, p)


def polygcd(a, b, p):
    while b:
        inv = pow(b[0], -1, p)
        b = [x * inv % p for x in b]
        a, b = b, polymod(a, b, p)
    return a


def irreducible(f, p):
    """Rabin's test for a monic polynomial over the field with p elements."""
    n = len(f) - 1
    f = [x % p for x in f]
    powers = [[1, 0]]
    for _ in range(n):
        r, base, e = [1], powers[-1], p
        while e:
            if e & 1:
                r = polymul(r, base, f, p)
            base = polymul(base, base, f, p)
            e >>= 1
        powers.append(r)
    if powers[n] != [1, 0]:
        return False
    for q in range(2, n + 1):
        if n % q == 0 and all(q % s for s in range(2, q)):
            h = powers[n // q]
            h = [0] * (2 - len(h)) + h
            h[-2] = (h[-2] - 1) % p
            while h and not h[0]:
                h.pop(0)
            if not h or len(polygcd(f, h, p)) > 1:
                return False
    return True


check("P is irreducible modulo 191, hence over the rationals", irreducible(P24, 191))

# ---------------------------------------------------------------------------
# 7. Numbers of words with a given pair of profiles
# ---------------------------------------------------------------------------
MEMO = {}


def hitting(U, family):
    """Number of subsets of U that meet every member of the family."""
    members = minimal([f & U for f in family])
    if members and not members[0]:
        return 0
    single, rest, union = 0, [], 0
    for f in members:
        if f & (f - 1):
            rest.append(f)
            union |= f
        else:
            single |= f
    result = 1 << pop(U & ~single & ~union)
    while rest:                              # split into independent parts
        area, part, others = rest[0], [rest[0]], rest[1:]
        grown = True
        while grown:
            grown, left = False, []
            for f in others:
                if f & area:
                    part.append(f)
                    area |= f
                    grown = True
                else:
                    left.append(f)
            others = left
        rest = others
        result *= (1 << pop(area)) - 1 if len(part) == 1 else connected(area, tuple(sorted(part)))
    return result


def connected(area, part):
    if part in MEMO:
        return MEMO[part]
    best, cell, t = -1, 0, area
    while t:
        p = t & -t
        t ^= p
        k = sum(1 for f in part if f & p)
        if k > best:
            best, cell = k, p
    same = area                              # cells lying in the same members as `cell`
    for f in part:
        same &= f if f & cell else ~f
    others = area & ~same
    value = ((1 << pop(same)) - 1) * hitting(others, [f for f in part if not f & cell])
    value += hitting(others, [f & ~same for f in part])
    MEMO[part] = value
    return value


class Weights:
    """N(alpha,beta) for one alpha, by inclusion-exclusion over the block thresholds.
    With alpha=None the window condition is dropped and beta_7 is imposed as well."""

    def __init__(self, a):
        self.blocks = range(7) if a else range(8)
        self.U = ALLOWED[a] if a else FULL
        self.base = [BALL[WIN[J]][a[J]] for J in range(8)] if a else []
        self.table = {}
        MEMO.clear()

    def at_most(self, r):
        if r not in self.table:
            self.table[r] = hitting(self.U, self.base + [BALL[p][2 * r[J]] for J in self.blocks for p in OCT[J]])
        return self.table[r]

    def __call__(self, b):
        pos = [J for J in self.blocks if b[J]]
        total = 0
        for k in range(1 << len(pos)):
            r = list(b)
            for i, J in enumerate(pos):
                r[J] -= k >> i & 1
            total += -self.at_most(tuple(r)) if pop(k) & 1 else self.at_most(tuple(r))
        return total


def row_total(a):
    """Number of words with window profile a, by inclusion-exclusion over the window."""
    total = 0
    for k in range(256):
        U = FULL
        for J in range(8):
            r = a[J] - 1 + (k >> J & 1)
            if r >= 0:
                U &= ~BALL[WIN[J]][r]
        total += (-1) ** pop(k) << pop(U)
    return total


ROW = {a: row_total(a) for a in REPS}
check("the numbers of words with window profile alpha add up to 2^64-1",
      sum(ROW[a] * len(orbit(a)) for a in REPS), 2 ** 64 - 1)
FIBRES = defaultdict(list)
for a, b in WITNESS:
    FIBRES[a].append(b)
good, words_listed, rows_listed = True, 0, 0
for a in REPS:
    cells = [i for i in range(64) if ALLOWED[a] >> i & 1]
    if len(cells) > 13:
        continue
    count = Counter()
    for k in range(1, 1 << len(cells)):
        S = sum(1 << cells[i] for i in range(len(cells)) if k >> i & 1)
        if all(S & BALL[WIN[J]][a[J]] for J in range(8)):
            count[beta(S)] += 1
    N = Weights(a)
    good &= count == Counter({b: N(b) for b in FIBRES[a]})
    words_listed += 1 << len(cells)
    rows_listed += 1
check("N(alpha,beta) agrees with complete listing of words for all %d profiles alpha whose cells number at most 13"
      % rows_listed, good and rows_listed >= 10)
good, rows_summed = True, 0
for a in REPS:
    if 13 < pop(ALLOWED[a]) <= 28:
        N = Weights(a)
        good &= all(N(b) > 0 for b in FIBRES[a]) and sum(map(N, FIBRES[a])) == ROW[a]
        rows_summed += 1
check("N(alpha,beta) is positive on all attainable pairs and adds up to the number of words with profile alpha, %d further profiles"
      % rows_summed, good and rows_summed >= 10)

TABLE = [
    "00000000 1 1 FFFFFFFFFFFFFFFF", "00000001 1 1 7FFFFFFFFFFFFFFF",
    "00000011 3 255 3FFFFEFFFFFFFFFF", "00000111 3 65025 37FFFEFBFFFFFFFF",
    "00001001 3 255 7BFFFFFEFFFFFFFF", "00001011 6 65025 3BFFFEFEFFFFFFFF",
    "00001111 3 16581375 33FFFEFAFFFFFFFF", "00011001 3 65025 7BFF7FFEFFFFFBFF",
    "00011011 6 16581375 3BFF7EFEFFFFFBFF", "00101001 3 65025 7BFFBFFEFFFFFEFF",
    "00101011 3 8258175 3BFFBEFEFFFFFEFF", "00101101 6 16581375 73FFBFFAFFFFFEFF",
    "00101111 6 2105834625 33FFBEFAFFFFFEFF", "00111101 3 4228250625 73FF3FFAFFFFFAFF",
    "01101001 1 16581375 7BFFB7FEFFFFFEFB", "01101011 3 2105834625 3BFFB6FEFFFFFEFB",
    "01101111 3 267440997375 33FFB6FAFFFFFEFB", "10000001 1 255 7FFFFBFFFFFFFFFE",
    "10000011 3 65025 3FFFFAFFFFFFFFFE", "10000111 3 16581375 37FFFAFBFFFFFFFE",
    "10001001 3 65025 7BFFFBFEFFFFFFFE", "10001011 6 16581375 3BFFFAFEFFFFFFFE",
    "10001111 3 3159391233 33FFFAFAFFFFFFFE", "10011001 3 16581375 7BFF7BFEFFFFFBFE",
    "10011011 6 4228250625 3BFF7AFEFFFFFBFE", "10101001 3 16581375 7BFFBBFEFFFFFEFE",
    "10101011 3 2105801857 3BFFBAFEFFFFFEFE", "10101101 6 4228250625 73FFBBFAFFFFFEFE",
    "10101111 6 400701948031 33FFBAFAFFFFFEFE", "10111101 3 1078203909375 73FF3BFAFFFFFAFE",
    "11101001 1 4222704641 7BFFB3FEFFFFFEFA", "11101011 3 536272368511 3BFFB2FEFFFFFEFA",
    "11101111 3 50753757271297 33FFB2FAFFFFFEFA", "00101021 3 66560 0AFF8CEECEFFEEFF",
    "00101121 6 16972800 02FF8CEACEFFEEFF", "01101021 3 16972800 0AFF84EECEFFEEFB",
    "01101121 6 2155545600 02FF84EACEFFEEFB", "01101221 3 21043200 02738420CE73EEF3",
    "10002111 3 2101504 31ACFAC8FFECFFFE", "10101021 3 16972800 08EF88CEECEFFEFE",
    "10101121 6 2210925568 00EF88CAECEFFEFE", "10102111 6 262246400 31ACBAC8FFECFEFE",
    "10102121 6 32867328 00AC88C8ECECFEFE", "11101021 3 4321971456 08EF80CEECEFFEFA",
    "11101121 6 279342195424 00EF80CAECEFFEFA", "11101221 3 261357928 02318000CEB1EEFA",
    "11102111 3 33143440128 31ACB2C8FFECFEFA", "11102121 6 3956659824 00AC80C8ECECFEFA",
    "11102221 3 325448384 00208000ECA0FEFA", "10212132 3 8388608 008C08C88CECC8CE",
    "11212132 3 294810704 008C00C88CECC8CA", "11212232 6 6972976 000000008CA0C8CA",
    "12212132 3 171600 0080004884A1C800", "12212332 3 3768 000000008421C800",
    "21113222 3 4712087 00000000E880FAC8", "21212132 3 1876624 008C008888ECC8C8",
    "21213232 6 58827 000000008880C8C8", "22212132 3 2104 008C00008060C000",
    "22213332 3 240 000000008000C600", "32212112 1 2816 31AC1008A080C800",
    "32212122 3 149 108C00088080C800", "32212132 3 163 008C00088080C800",
    "32213232 6 39 000800008000C800", "32214332 3 45 000000008000C800",
    "43325443 3 1 0000000000008000",
]
good, constant = True, 0
for line in TABLE:
    a, size, number, w = line.split()
    a, size, number, w = prof(a), int(size), int(number), int(w, 16)
    good &= a == min(orbit(a)) and len(orbit(a)) == size and alpha(w) == beta(w) == a
    good &= Weights(a)(a) == number
    constant += size * number
check("the table of the 65 classes of constant profiles: orbit sizes, numbers of words, sample words",
      (good, sorted(prof(x.split()[0]) for x in TABLE) == sorted({min(orbit(v)) for v in loops})), (True, True))
check("number of nonempty constant towers", constant, 162257334741324)
check("constant profiles by (last entry, largest entry)",
      dict(Counter((v[7], max(v)) for v in loops)),
      {(0, 0): 1, (1, 1): 112, (1, 2): 69, (2, 3): 49, (2, 4): 3, (3, 5): 3})

# Growth rate of the towers themselves.  MAIN: profiles of R with entries at most 2.
MAIN = [a for a in R if max(a) <= 2]
place = {a: i for i, a in enumerate(MAIN)}
WEIGHT = {}
for a in MAIN:
    if a == min(orbit(a)):
        N = Weights(a)
        for b in OUT[a]:
            n = N(b)
            for q in AXES:
                WEIGHT[act(a, q), act(b, q)] = n
check("exact weights of the %d edges of R that start at one of its %d profiles with entries at most 2, all positive"
      % (len(WEIGHT), len(MAIN)), len(WEIGHT) == sum(len(OUT[a]) for a in MAIN) and min(WEIGHT.values()) > 0)
core = [{place[b]: WEIGHT[a, b] for b in OUT[a] if b in place} for a in MAIN]
x = trial_vector(core, 60)
low = min(F(sum(w * x[j] for j, w in core[i].items()), x[i]) for i in range(len(MAIN)))
# Upper bound: for the other profiles a, group the edges a -> b by the set Z of zeros of b;
# at most B[a][Z] words with profile a contain the blocks in Z.
B, GROUP = {}, {}
for a in R:
    if a not in place:
        GROUP[a] = defaultdict(list)
        for b in OUT[a]:
            GROUP[a][tuple(J for J in range(8) if b[J] == 0)].append(b)
        base = [BALL[WIN[J]][a[J]] for J in range(8)]
        B[a] = {Z: hitting(ALLOWED[a], base + [1 << p for J in Z for p in OCT[J]]) for Z in GROUP[a]}
y = {a: 1 for a in B}
y.update(zip(MAIN, x))


def generous(a):
    return sum(B[a][Z] * max(y[b] for b in bs) for Z, bs in GROUP[a].items())


for _ in range(40):
    y.update({a: int(generous(a) / low * F(1001, 1000)) + 1 for a in B})
high = max([F(sum(WEIGHT[a, b] * y[b] for b in OUT[a]), y[a]) for a in MAIN]
           + [F(generous(a), y[a]) for a in B])
check("1.194440029 * 2^48 < lambda_w < 1.194440031 * 2^48 for the towers themselves (exact quotient bounds)",
      F("1.194440029") < low / 2 ** 48 <= high / 2 ** 48 < F("1.194440031"))

# Share of compatible pairs that obey the law.  The exact part sums over the window
# profiles b with b_7 <= 1; for b_7 >= 2 the number of words with block profile b is bounded.
BOTH = {b for _, b in PAIRS} & set(ALLOWED)
N = Weights(None)
exact = 1                                    # the pair (empty, empty)
largest = defaultdict(int)
for b in BOTH:
    if b[7] >= 2:
        Z = sum(1 << J for J in range(8) if b[J] == 0)
        largest[Z] = max(largest[Z], ROW[min(orbit(b))])
    elif b == min(orbit(b)):
        exact += len(orbit(b)) * ROW[b] * N(b)
near = sum(2 ** (64 - pop(BALL[p][2])) for p in WIN)
extra = sum(F(near * r, 2 ** (8 * pop(Z))) for Z, r in largest.items())
check("a uniform compatible pair obeys the law with probability between 0.3445 and 0.3514 percent",
      F("0.003445") < F(exact, 2 ** 120) < (exact + extra) / 2 ** 120 < F("0.003514"))

# ---------------------------------------------------------------------------
# 8. The explicit full shift
# ---------------------------------------------------------------------------


class Grid:
    """Tile {0..b^2-1}^d with window cells v_J and blocks O_J, J in {0..b-1}^d."""

    def __init__(self, b, d):
        self.b, self.d = b, d
        n, o = b * b, b * (b - 1)
        self.T = list(product(range(n), repeat=d))
        self.J = list(product(range(b), repeat=d))
        pos = {p: i for i, p in enumerate(self.T)}
        self.D = [tuple(l1(p, q) for q in self.T) for p in self.T]
        self.win = [pos[tuple(o + j for j in J)] for J in self.J]
        self.low = [pos[tuple(b * j for j in J)] for J in self.J]
        self.block = [[pos[tuple(b * j + k for j, k in zip(J, K))] for K in self.J] for J in self.J]

    def profiles(self, near):
        """near: distance of every cell to the set."""
        return (tuple(near[p] for p in self.win),
                tuple(-(-max(near[p] for p in o) // self.b) for o in self.block))

    def of_set(self, cells):
        return self.profiles([min(self.D[p][q] for q in cells) for p in range(len(self.T))])

    def y_profiles(self):
        out = []
        at = {J: i for i, J in enumerate(self.J)}
        for v in product((0, 1), repeat=len(self.J)):
            if v[-1] and all(any(not v[at[K]] for a in range(self.d) for s in (-1, 1)
                                 for K in [J[:a] + (J[a] + s,) + J[a + 1:]] if K in at)
                             for i, J in enumerate(self.J) if v[i] and all(J)):
                out.append(v)
        return out

    def explicit(self, v, w):
        gone = {self.win[i] for i in range(len(self.J)) if v[i]}
        gone |= {self.low[i] for i in range(len(self.J) - 1) if w[i]}
        return [p for p in range(len(self.T)) if p not in gone]


sizes = {}
good, tested = True, 0
for b, d, cap in ((2, 1, 0), (3, 1, 0), (4, 1, 0), (5, 1, 0), (6, 1, 0), (2, 2, 0), (3, 2, 150)):
    g = Grid(b, d)
    Y = g.y_profiles()
    sizes[b, d] = len(Y)
    pairs = [(v, w) for v in Y for w in Y] if not cap else [(rnd.choice(Y), rnd.choice(Y)) for _ in range(cap)]
    for v, w in pairs:
        good &= g.of_set(g.explicit(v, w)) == (v, w)
        tested += 1
check("the explicit set S has the profiles (alpha,beta)=(v,w) for %d pairs v,w in Y (all for b<=6,d=1 and b=d=2; a sample for b=3,d=2)"
      % tested, good)
Y = Grid(2, 3).y_profiles()
Y3 = [tuple(v[4 * Jx + 2 * Jy + Jz] for Jx, Jy, Jz in CUBE) for v in Y]
check("|Y| = 2^(2^d-1) - 2^(2^d-1-d) = 1, 6, 112 for b=2, d=1,2,3",
      (sizes[2, 1], sizes[2, 2], len(Y)), tuple(2 ** (2 ** d - 1) - 2 ** (2 ** d - 1 - d) for d in (1, 2, 3)))
low_cell = [BIT[tuple(2 * j for j in J)] for J in CUBE]
check("b=2, d=3: the explicit word realises every one of the 112^2 pairs of Y, and all are edges of the graph",
      all((alpha(S), beta(S)) == (v, w) and (v, w) in E
          for v in Y3 for w in Y3
          for S in [FULL & ~sum(1 << WIN[J] for J in range(8) if v[J])
                    & ~sum(1 << low_cell[J] for J in range(7) if w[J])]))
check("the 112 constant profiles with last entry 1 and largest entry 1 are exactly Y; besides Y, the full tile and the three single cells there are 121",
      (sorted(Y3) == [v for v in loops if v[7] == max(v) == 1], len(set(loops) - set(Y3) - lone)), (True, 121))

# ---------------------------------------------------------------------------
# 9. Small tiles: all subsets
# ---------------------------------------------------------------------------


def strip(c):
    while c[-1] == 0:
        c.pop()
    return c


def small(b, d):
    g = Grid(b, d)
    n = len(g.T)
    near = [None] * (1 << n)
    count = Counter()
    for S in range(1, 1 << n):
        first = S & -S
        row = g.D[first.bit_length() - 1]
        near[S] = tuple(map(min, near[S ^ first], row)) if S ^ first else row
        count[g.profiles(near[S])] += 1
    nodes, edges = essential(set(count))
    corner_far = max(v[-1] for v in nodes)
    selfs = [v for v in nodes if (v, v) in edges]
    return ((len(count), len(nodes), len(edges), len(selfs), sum(count[v, v] for v in selfs), corner_far),
            strip(charpoly(quotient(sorted(nodes), {e: 1 for e in edges}))),
            strip(charpoly(quotient(sorted(nodes), {e: count[e] for e in edges}))))


check("b=2,d=1, all 15 nonempty subsets: 10 pairs, 3 profiles and 4 edges on walks, 2 constant profiles and towers, corner distance <=1; (x-1)^2 for profiles and for towers",
      small(2, 1), ((10, 3, 4, 2, 2, 1), [1, -2, 1], [1, -2, 1]))
check("b=3,d=1, all 511 nonempty subsets: 56 pairs, 6 profiles, 14 edges, 3 constant profiles, 9 constant towers, corner distance <=1; (x-1)(x-2) for profiles, (x-1)(x-8) for towers",
      small(3, 1), ((56, 6, 14, 3, 9, 1), [1, -3, 2], [1, -9, 8]))
check("b=4,d=1, all 65535 nonempty subsets: 284 pairs, 12 profiles, 52 edges, 5 constant profiles, 249 constant towers, corner distance <=1; (x-1)(x-4) for profiles, (x-1)(x-248) for towers",
      small(4, 1), ((284, 12, 52, 5, 249, 1), [1, -5, 4], [1, -249, 248]))
check("b=2,d=2, all 65535 nonempty subsets: 312 pairs, 22 profiles, 138 edges, 11 constant profiles, 289 constant towers, corner distance <=2; (x-1)(x^2-7x+4) for profiles, (x-1)(x^4-390x^3+3976x^2+11040x-83072) for towers",
      small(2, 2), ((312, 22, 138, 11, 289, 2), [1, -8, 11, -4], [1, -391, 4366, 7064, -94112, 83072]))
QUARTIC = [1, -390, 3976, 11040, -83072]


def value(c, x):
    r = F(0)
    for a in c:
        r = r * x + a
    return r


shifted = [F(c) for c in QUARTIC]            # coefficients in powers of x-379.44643
for i in range(4):
    for j in range(1, 5 - i):
        shifted[j] += F("379.44643") * shifted[j - 1]
check("the largest root of the quartic lies between 379.44642 and 379.44643",
      (value(QUARTIC, F("379.44642")) < 0, min(shifted) > 0), (True, True))

# ---------------------------------------------------------------------------
# 10. One occupied cell per level
# ---------------------------------------------------------------------------


def term(b, x, y):
    """Least and largest value over j of b|y-o-j| - max(x-bj, bj+b-1-x)."""
    o = b * (b - 1)
    v = [b * abs(y - o - j) - max(x - b * j, b * j + b - 1 - x) for j in range(b)]
    return min(v), max(v)


def follows(b, c, e):
    """Law for the pair S_(k-1)={c}, S_k={e}; coordinates enter independently."""
    parts = [term(b, x, y) for x, y in zip(c, e)]
    return sum(u for u, _ in parts) >= 0 and sum(v for _, v in parts) <= b - 1


def omega(b, x):
    return max(0, 2 * x - b + 1)


def constant_cell(b, c):
    """The criterion of Theorem 6(a)."""
    if any(b <= x < b * b - 1 for x in c):
        return False
    P = [x for x in c if x < b]
    nu = len(P) * b * b - len(c) - sum(P)
    return nu in (0, 1) and sum(omega(b, x) for x in P) <= (b - 1) * nu


good, tested, rule = True, 0, True
for b, d in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (2, 3)):
    g = Grid(b, d)
    prof1 = [g.profiles(g.D[i]) for i in range(len(g.T))]
    o = b * (b - 1)
    for i, c in enumerate(g.T):
        for j, e in enumerate(g.T):
            ok = follows(b, c, e)
            good &= ok == (prof1[j][0] == prof1[i][1])
            if ok:
                tested += 1
                rule &= all(y <= o if x < b else y == o + x // b for x, y in zip(c, e))
check("pairs of one-cell tiles: the sum formula agrees with the profiles, and the coordinate rule holds on all %d law-abiding pairs, (b,d)=(2,1),(2,2),(2,3),(3,1),(3,2),(4,1)"
      % tested, good and rule)
good, tested, counts = True, 0, []
smallest = {}
for b, dmax in ((2, 13), (3, 8), (4, 4)):
    for d in range(1, dmax + 1):
        cells = 0
        for c in combinations_with_replacement(range(b * b), d):
            ok = follows(b, c, c)
            good &= ok == constant_cell(b, c)
            tested += 1
            if ok:
                m = factorial(d)
                for x in set(c):
                    m //= factorial(c.count(x))
                cells += m
        if cells:
            smallest.setdefault(b, d)
        if b == 2:
            counts.append(cells)
check("criterion for constant one-cell towers on %d multisets of coordinates (b=2,d<=13; b=3,d<=8; b=4,d<=4)" % tested, good)
expected = []
for d in range(1, 14):
    p = -(-d // 4)
    expected.append([comb(d, p), comb(d, p), p * comb(d, p), 0][4 * p - d])
check("numbers of such cells for b=2, d=1..13", counts, expected)
check("smallest dimension b^2-b: d=2 for b=2 and d=6 for b=3; none for b=4,d<=4", smallest, {2: 2, 3: 6})


def largest_sum(b, p):
    return (p + 1) * (b - 1) // 2 if b % 2 else p * (b - 2) // 2 + (b - 1 + min(p, b - 1)) // 2


good = True
for b in range(2, 8):
    found = set()
    for p in range(1, 5):
        dims = set()
        for P in combinations_with_replacement(range(b), p):
            for nu in (0, 1):
                if sum(omega(b, x) for x in P) <= (b - 1) * nu:
                    dims.add(p * b * b - nu - sum(P))
        good &= dims == set(range(p * b * b - 1 - largest_sum(b, p), p * b * b + 1)) and min(dims) >= p
        found |= dims
    good &= min(found) == b * b - b
check("dimensions reached with p low coordinates form the stated interval, least dimension b^2-b, b=2..7, p<=4", good)

good, classes = True, 0
for b, d in ((2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2)):
    o = b * (b - 1)
    T = list(product(range(b * b), repeat=d))
    J = list(product(range(b), repeat=d))
    where = defaultdict(list)
    for c in T:
        where[tuple(sum(abs(x - o - j) for x, j in zip(c, K)) for K in J)].append(c)
    edges = set()
    for c in T:
        v = tuple(-(-sum(max(x - b * j, b * j + b - 1 - x) for x, j in zip(c, K)) // b) for K in J)
        edges |= {(c, e) for e in where.get(v, ())}
    nodes, edges = essential(edges)
    want = set()
    cells = [c for c in T if constant_cell(b, c)]
    for c in cells:
        for e in cells:
            low_c = [a for a in range(d) if c[a] < b]
            same = low_c == [a for a in range(d) if e[a] < b] and sum(c) == sum(e)
            if same:
                want.add((c, e))
    good &= edges == want
    classes += len(nodes)
check("all law-abiding towers with one cell per level for b=2,d<=5; b=3,d<=3; b=4,d<=2: only free choices with fixed low coordinates and fixed sum (none for b=3 and b=4 in this range)",
      good and classes > 0)
check("b=2, d=3: the constant one-cell towers are (3,3,0),(3,0,3),(0,3,3)",
      sorted(c for c in CELL if constant_cell(2, c)), [(0, 3, 3), (3, 0, 3), (3, 3, 0)])
six = [(0, 1, 3, 3, 3, 3), (1, 0, 3, 3, 3, 3)]
check("b=2, d=6: every level may choose freely between (0,1,3,3,3,3) and (1,0,3,3,3,3)",
      all(follows(2, c, e) for c in six for e in six))


def threshold(b):
    if b % 2:
        return 2 * b ** 3, 2 * b + 1
    p = -(-2 * b * (b - 1) // (b - 2))
    return p * b * b - p * (b - 2) // 2 - b, p


check("threshold dimensions d*(b) for b=3..8", [threshold(b)[0] for b in range(3, 9)], [54, 176, 250, 504, 686, 1151])


def spread(total, cap, places):
    out = []
    for _ in range(places):
        out.append(min(cap, total))
        total -= out[-1]
    assert total == 0
    return out


good = True
for b in range(3, 17):
    d, p = threshold(b)
    K = p * b * b - d
    kappa, m = K - b * b, (b - 1) // 2
    start = [b - 1] + [m] * (p - 1) if b % 2 else [m + 1] * (b - 1) + [m] * (p - b + 1)
    chain = [start, start, [b * b - b - 1] + spread(b + kappa, m, p - 1),
             [b * b - 2] + spread(kappa + 1, m, p - 1), [b * b - 1] + spread(kappa, m, p - 1)]
    chain = [c + [b * b - 1] * (d - p) for c in chain + chain[-1:]]
    good &= all(follows(b, c, e) for c, e in zip(chain, chain[1:]))
check("in dimension d*(b) the explicit tower with a changing set of low coordinates obeys the law, b=3..16", good)
z = (8,) * 47
chain = [(2, 1, 1, 1, 1, 1, 1) + z, (2, 1, 1, 1, 1, 1, 1) + z, (5, 1, 1, 1, 0, 0, 0) + z,
         (7, 1, 0, 0, 0, 0, 0) + z, (8, 0, 0, 0, 0, 0, 0) + z, (8, 0, 0, 0, 0, 0, 0) + z]
check("the example with b=3, d=54", all(follows(3, c, e) for c, e in zip(chain, chain[1:])))
good = True
for b in range(3, 10):
    d, p0 = threshold(b)
    best = None
    table = {0: 0}                           # Omega -> largest sum of p low coordinates
    for p in range(1, p0 + 3):
        new = {}
        for om, total in table.items():
            for x in range(b):
                w = om + omega(b, x)
                if w <= b - 1:
                    new[w] = max(new.get(w, -1), total + x)
        table = new
        K = max(max(table.values()) + 1, table[0])
        if K >= b * b:
            best = min(best or p * b * b, p * b * b - K)
    good &= best == d
check("least dimension with K >= b^2 equals d*(b), by dynamic programming over all low coordinates, b=3..9", good)

# ---------------------------------------------------------------------------
# 11. Clean pairs do not chain
# ---------------------------------------------------------------------------
chains = [(W, X) for W in range(256) for X in range(256) if pdep(W) == inflate(X)]
check("a word that is both PDEP(W) and Inflate(X) is empty or the window", chains, [(0, 0), (255, 128)])
check("two consecutive clean pairs: full tile, window, {(3,3,3)}; a third one is impossible",
      (inflate(255) == FULL, pdep(255) == inflate(128) == WINMASK, pdep(128) == word((3, 3, 3)),
       any(pdep(W) == FULL for W in range(256)), any(inflate(X) == pdep(128) for X in range(256))),
      (True, True, True, False, False))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
