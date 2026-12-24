"""Finite replay for nested-tile-towers.md.

A tile is an m x m array over the alphabet {0, ..., a-1}, stored as a tuple of m rows; the window is the
last row (i0 = m - 1), the body is the tuple of the other m - 1 rows, and the corner is the last entry of
the window.  A readout q maps words of length m to letters.  The tower law says that the window of the
layer above a tile w is the coarse word (q(row 0), ..., q(row m-1)) of w.

Every count marked "tile level" is made on whole tiles from this law alone.  The reduced model of the
note (one letter y per layer, maps g_b, matrix M) supplies the predicted numbers.

  Part 1  Theorem 1 for every readout: coordinates, periodic towers, injectivity, word counts, fibres
  Part 2  Theorem 2: all binary readouts with m = 1, 2, 3
  Part 3  Theorem 1(3) and 1(5) on all ternary readouts with m = 2
  Part 4  Theorem 3: AND and OR, and the book's 64-bit instance
  Part 5  Proposition 4: the distance criterion for the scale law of (39.16.2)

Standard library only, no input, fixed random seeds.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/nested-tile-towers.py
"""

import itertools
import random
import sys
from collections import Counter, deque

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


# ---------------------------------------------------------------------------
# Generic tools
# ---------------------------------------------------------------------------

def matmul(P, Q):
    QT = list(zip(*Q))
    return [[sum(x * y for x, y in zip(row, col)) for col in QT] for row in P]


def traces(M, nmax):
    out, P = [], M
    for n in range(nmax):
        out.append(sum(P[i][i] for i in range(len(P))))
        if n + 1 < nmax:
            P = matmul(P, M)
    return out


def compose(g, h):
    """g after h"""
    return tuple(g[y] for y in h)


def composites(gens, k, a):
    """all composites of k maps from gens (k = 0 gives the identity)"""
    level = {tuple(range(a))}
    for _ in range(k):
        level = {compose(g, f) for f in level for g in gens}
    return level


def all_constant(maps):
    return all(len(set(f)) == 1 for f in maps)


def pair_graph_has_cycle(maps, n):
    """True iff two distinct points can be kept apart forever: the graph on unordered pairs of distinct
    points, with an arc {x, y} -> {g x, g y} for g in maps and g x != g y, has a cycle."""
    alive = {(x, y) for x in range(n) for y in range(x)}
    while True:
        nxt = set()
        for (x, y) in alive:
            for g in maps:
                u, v = g[x], g[y]
                if u != v and (max(u, v), min(u, v)) in alive:
                    nxt.add((x, y))
                    break
        if nxt == alive:
            return bool(alive)
        alive = nxt


def monoid(gens):
    semi, front = set(gens), set(gens)
    while front:
        front = {compose(g, h) for g in gens for h in front} - semi
        semi |= front
    return semi


class Model:
    def __init__(self, a, m, q):
        self.a, self.m, self.q = a, m, q
        self.words = list(itertools.product(range(a), repeat=m))
        self.widx = {w: i for i, w in enumerate(self.words)}
        self.bodies = list(itertools.product(self.words, repeat=m - 1))
        self.N = len(self.bodies)
        self.cnt = Counter(q[w] for w in self.words)
        self.image = sorted(self.cnt)

    # ---- tile level -------------------------------------------------------
    def coarse(self, body, u):
        return tuple(self.q[r] for r in body) + (self.q[u],)

    def G(self, body):
        """the map window -> next window for a fixed body, on window indices"""
        return tuple(self.widx[self.coarse(body, u)] for u in self.words)

    def window_matrix(self):
        W = [[0] * len(self.words) for _ in self.words]
        for b in self.bodies:
            for i, j in enumerate(self.G(b)):
                W[i][j] += 1
        return W

    # ---- reduced model ----------------------------------------------------
    def g(self, body):
        c = tuple(self.q[r] for r in body)
        return tuple(self.q[c + (x,)] for x in range(self.a))

    def g_mult(self):
        """the multiset of the maps g_b, b over all bodies, computed from coarse words and fibre sizes of q"""
        out = Counter()
        for c in itertools.product(range(self.a), repeat=self.m - 1):
            mult = 1
            for y in c:
                mult *= self.cnt[y]
            if mult:
                out[tuple(self.q[c + (x,)] for x in range(self.a))] += mult
        return out

    def M(self):
        M = [[0] * self.a for _ in range(self.a)]
        for g, mult in self.g_mult().items():
            for x in range(self.a):
                M[x][g[x]] += mult
        return M

    def Estar(self):
        gens = list(self.g_mult())
        S = set(range(self.a))
        while True:
            T = {g[x] for g in gens for x in S}
            if T == S:
                return S
            S = T


def all_readouts(a, m):
    words = list(itertools.product(range(a), repeat=m))
    for vals in itertools.product(range(a), repeat=len(words)):
        yield dict(zip(words, vals))


def AND(m):
    return {w: int(all(w)) for w in itertools.product((0, 1), repeat=m)}


def OR(m):
    return {w: int(any(w)) for w in itertools.product((0, 1), repeat=m)}


def alive_windows(mod):
    """windows that occur in a tower: the decreasing iteration of S -> union of G_b(S) (tile level)"""
    Gs = {mod.G(b) for b in mod.bodies}
    S = set(range(len(mod.words)))
    while True:
        T = {G[i] for G in Gs for i in S}
        if T == S:
            return S
        S = T


def stacks(mod, L):
    """the set of stacks of L consecutive layers that occur in a tower (tile level)"""
    out = set()
    for i in alive_windows(mod):
        for bs in itertools.product(mod.bodies, repeat=L):
            u, st = mod.words[i], []
            for b in bs:
                st.append(b + (u,))
                u = mod.coarse(b, u)
            out.add(tuple(st))
    return out


def fibre(mod, past, tail, reps):
    """towers over the body sequence ... past past past tail (left-periodic), tile level.

    All windows are pushed through past^(reps + 3) and then tail.  The set of windows shrinks under each
    period until it is stable, which takes fewer periods than there are windows; with reps at least the
    number of windows, the windows that survive the first reps periods are those of towers over the infinite
    periodic past.  Distinct towers over a left-periodic body sequence differ in every layer of the periodic
    part, so the last len(past) + len(tail) + 2 tiles, which lie above those reps periods, tell them apart."""
    bodies = list(past) * (reps + 3) + list(tail)
    keep = len(past) + len(tail) + 2
    cur = {(u, ()) for u in mod.words}
    for b in bodies:
        cur = {(mod.coarse(b, u), (hist + (b + (u,),))[-keep:]) for u, hist in cur}
    return {hist for _, hist in cur}


# ===========================================================================
print("--- Part 1. Theorem 1 for every readout")

rng = random.Random(20261223)

# 1(1): coordinates
ok = True
tests = [(2, 2, q) for q in all_readouts(2, 2)]
tests += [(3, 2, dict(zip(itertools.product(range(3), repeat=2), [rng.randrange(3) for _ in range(9)])))
          for _ in range(100)]
tests += [(2, 3, dict(zip(itertools.product((0, 1), repeat=3), [rng.randrange(2) for _ in range(8)])))
          for _ in range(50)]
for a, m, q in tests:
    mod = Model(a, m, q)
    for _ in range(5):
        bs = [rng.choice(mod.bodies) for _ in range(8)]
        u = rng.choice(mod.words)
        tiles = []
        for b in bs:
            tiles.append(b + (u,))
            u = mod.coarse(b, u)
        y = [q[t[-1]] for t in tiles]
        for k in range(1, 8):
            w, b_prev = tiles[k], bs[k - 1]
            ok &= all(w[-1][j] == q[b_prev[j]] for j in range(m - 1))
            ok &= w[-1][-1] == y[k - 1]
            ok &= y[k] == mod.g(bs[k - 1])[y[k - 1]]
check("Theorem 1(1): w_k(i0, j) = q(b_(k-1)(j, .)), corner w_k(i0, i0) = y_(k-1), y_k = g_(b_(k-1))(y_(k-1)) "
      "on random stacks (all binary m = 2, 100 ternary m = 2, 50 binary m = 3 readouts)", ok, True)

# 1(4): periodic towers, tile level against tr(M^n)
ok = True
n_tested = 0
for a, m, nmax, step in ((2, 1, 8, 1), (2, 2, 8, 1), (2, 3, 4, 1), (3, 1, 8, 1), (4, 1, 6, 1), (3, 2, 3, 9)):
    for t, q in enumerate(all_readouts(a, m)):
        if t % step:
            continue
        mod = Model(a, m, q)
        M = mod.M()
        ok &= all(sum(row) == mod.N for row in M)
        ok &= traces(mod.window_matrix(), nmax) == traces(M, nmax)
        n_tested += 1
check("Theorem 1(4): the number of n-periodic towers, counted on whole tiles, is tr(M^n), and every row of M "
      "sums to N (%d readouts: all with (|A|, m) = (2,1), (2,2), (2,3), (3,1), (4,1), every ninth with (3,2))"
      % n_tested, ok, True)

# 1(3): injectivity, tile level, against the criterion with |A| - 1 and |A|(|A| - 1)/2 maps
ok = True
counts = Counter()
for a, m, step in ((2, 1, 1), (2, 2, 1), (2, 3, 1), (3, 1, 1), (4, 1, 1), (3, 2, 9)):
    for t, q in enumerate(all_readouts(a, m)):
        if t % step:
            continue
        mod = Model(a, m, q)
        gens = set(mod.g_mult())
        crit1 = all_constant(composites(gens, a - 1, a))
        crit2 = all_constant(composites(gens, a * (a - 1) // 2, a))
        tile = not pair_graph_has_cycle({mod.G(b) for b in mod.bodies}, len(mod.words))
        ok &= crit1 == crit2 == tile
        counts[a, m] += tile
check("Theorem 1(3): beta injective (tile-level pair graph acyclic) iff all composites of |A| - 1 maps g_b are "
      "constant iff all composites of |A|(|A|-1)/2 maps are constant (same readouts)", ok, True)

ok = True
for a in range(2, 9):
    for m in ((1, 2) if a <= 4 else (1,)):
        q = {w: max(w[-1] - 1, 0) for w in itertools.product(range(a), repeat=m)}
        mod = Model(a, m, q)
        gens = set(mod.g_mult())
        ok &= all_constant(composites(gens, a - 1, a)) and not all_constant(composites(gens, a - 2, a))
        ok &= not pair_graph_has_cycle({mod.G(b) for b in mod.bodies}, len(mod.words))
check("Theorem 1(3): for q(u) = max(u(i0) - 1, 0), |A| = 2..8, beta is injective (tile level) and some "
      "composite of |A| - 2 maps is not constant, so |A| - 1 cannot be lowered", ok, True)

ok = True
inj_tested = 0
words32 = list(itertools.product(range(3), repeat=2))
for t, q in enumerate(all_readouts(3, 2)):
    if t % 7:
        continue
    mod = Model(3, 2, q)
    if pair_graph_has_cycle({mod.G(b) for b in mod.bodies}, 9):
        continue
    inj_tested += 1
    Gs = {b: mod.G(b) for b in mod.bodies}
    for b1, b2, b3 in itertools.product(mod.bodies, repeat=3):
        ok &= len({Gs[b3][Gs[b2][Gs[b1][i]]] for i in range(9)}) == 1
check("Theorem 1(3): for the %d injective readouts among every seventh ternary readout with m = 2, the window of "
      "w_k does not depend on the window of w_(k-3), for each of the 729 choices of b_(k-3), b_(k-2), b_(k-1)"
      % inj_tested,
      ok, True)

# 1(4): word counts
ok_formula = ok_onto = ok_stacks = True
n_tested = 0
for a, m, step in ((2, 1, 1), (2, 2, 1), (2, 3, 1), (3, 1, 1), (4, 1, 1), (3, 2, 1)):
    for t, q in enumerate(all_readouts(a, m)):
        if t % step:
            continue
        mod = Model(a, m, q)
        V = len(alive_windows(mod))
        E = len(mod.Estar())
        ok_formula &= V == E * len(mod.image) ** (m - 1)
        ok_onto &= (V == a ** m) == (len(mod.image) == a)
        if (a, m) in ((2, 2), (3, 1), (2, 1)) or ((a, m) == (2, 3) and t % 16 == 0):
            for L in (1, 2):
                ok_stacks &= len(stacks(mod, L)) == V * mod.N ** L
        n_tested += 1
check("Theorem 1(4): the set of windows that occur has |E*| |q(A^I)|^(m-1) elements (%d readouts: all with "
      "(|A|, m) = (2,1), (2,2), (2,3), (3,1), (4,1), (3,2))" % n_tested, ok_formula, True)
check("Theorem 1(4): it has |A|^m elements iff q is onto (same readouts)", ok_onto, True)
check("Theorem 1(4): W_L = (number of occurring windows) N^L for L = 1, 2, by listing the stacks "
      "((2,1), (2,2), (3,1) all; (2,3) every sixteenth)", ok_stacks, True)

# 1(2): fibres over left-periodic body sequences
ok_size = ok_r = ok_corner = True
n_seq = 0
cases = [Model(2, 2, q) for q in all_readouts(2, 2)]
cases += [Model(3, 2, q) for t, q in enumerate(all_readouts(3, 2)) if t % 131 == 0]
for mod in cases:
    a, m = mod.a, mod.m
    gens = set(mod.g_mult())
    r = min(len(set(f)) for f in monoid(gens))
    singles = [(b,) for b in mod.bodies]
    pasts = singles + list(itertools.product(mod.bodies, repeat=2))
    tails = [()] + singles[:3]
    for past in pasts:
        comp = tuple(range(a))
        for b in past:
            comp = compose(mod.g(b), comp)
        core = set(range(a))
        for _ in range(a):
            core = {comp[x] for x in core}
        for tail in tails:
            fib = fibre(mod, past, tail, len(mod.words))
            n_seq += 1
            ok_size &= len(fib) == len(core)
            ok_r &= len(fib) >= r and (len(set(comp)) > r or len(fib) == r)
            if len(fib) > 1:
                fl = sorted(fib)
                for s_, t_ in itertools.combinations(fl, 2):
                    for w1, w2 in zip(s_, t_):
                        ok_corner &= all(w1[i][j] == w2[i][j] for i in range(m) for j in range(m)
                                         if (i, j) != (m - 1, m - 1))
check("Theorem 1(2): over %d left-periodic body sequences (all 16 binary readouts and every 131st ternary "
      "readout, m = 2) the number of towers equals the size of the periodic core of the composite over one "
      "period" % n_seq, ok_size, True)
check("Theorem 1(2): every such fibre has at least r points, and exactly r when the period word has rank r",
      ok_r, True)
check("Theorem 1(1): towers with the same bodies agree in every cell except the corners", ok_corner, True)

# ===========================================================================
print("--- Part 2. Theorem 2: two letters")

for m, nmax in ((1, 8), (2, 8), (3, 4)):
    classes = Counter()
    ok_count = ok_inj = ok_two = ok_s = ok_fib = True
    for q in all_readouts(2, m):
        mod = Model(2, m, q)
        gm = mod.g_mult()
        s = gm[(0, 1)] - gm[(1, 0)]
        ok_count &= traces(mod.window_matrix(), nmax) == [mod.N ** n + s ** n for n in range(1, nmax + 1)]
        ignores = all(q[c + (0,)] == q[c + (1,)] for c in itertools.product((0, 1), repeat=m - 1))
        affine = all(q[c + (0,)] != q[c + (1,)] for c in itertools.product((0, 1), repeat=m - 1))
        Gs = {mod.G(b) for b in mod.bodies}
        ok_inj &= ignores == (not pair_graph_has_cycle(Gs, len(mod.words)))
        # two-to-one everywhere iff every window map is a bijection on the occurring part
        bij = all(len(set(mod.g(b))) == 2 for b in mod.bodies)
        ok_two &= affine == bij
        M = mod.M()
        ok_s &= (s == 0) == (M[0] == M[1])
        for b in mod.bodies:
            size = len(fibre(mod, (b,), (), len(mod.words)))
            ok_fib &= size == (2 if len(set(mod.g(b))) == 2 else 1)
        kind = "injective" if ignores else "two-to-one" if affine else "mixed"
        classes[kind, "s = 0" if s == 0 else "s != 0"] += 1
    check("Theorem 2(3), m = %d: the number of n-periodic towers is N^n + s^n for n <= %d (all %d readouts, tile level)"
          % (m, nmax, 2 ** 2 ** m), ok_count, True)
    check("Theorem 2(2), m = %d: beta injective (tile level) iff q ignores the coordinate i0" % m, ok_inj, True)
    check("Theorem 2(2), m = %d: every g_b bijective iff q(u) = u(i0) + h(u|I') mod 2" % m, ok_two, True)
    check("Theorem 2(4), m = %d: s = 0 iff the two rows of M are equal" % m, ok_s, True)
    check("Theorem 2(1), m = %d: the fibre over a constant body sequence has 2 points iff g_b is bijective (tile level)"
          % m, ok_fib, True)
    h = 2 ** 2 ** (m - 1)
    kinds = Counter()
    for (kind, _), c in classes.items():
        kinds[kind] += c
    check("Theorem 2, m = %d: %d readouts ignore i0, %d have the form u(i0) + h, the other %d are mixed"
          % (m, h, h, 2 ** 2 ** m - 2 * h), (kinds["injective"], kinds["two-to-one"], kinds["mixed"]),
          (h, h, 2 ** 2 ** m - 2 * h))

for m in (1, 2, 3):
    par = {w: sum(w) % 2 for w in itertools.product((0, 1), repeat=m)}
    gm = Model(2, m, par).g_mult()
    sp = gm[(0, 1)] - gm[(1, 0)]
    ga, go = Model(2, m, AND(m)).g_mult(), Model(2, m, OR(m)).g_mult()
    check("m = %d: s = %d for parity, s = 1 for AND and for OR" % (m, 1 if m == 1 else 0),
          (sp, ga[(0, 1)] - ga[(1, 0)], go[(0, 1)] - go[(1, 0)]), (1 if m == 1 else 0, 1, 1))

# ===========================================================================
print("--- Part 3. Theorem 1(3) and 1(5) on the 19683 ternary readouts with m = 2")


def charpoly3(M):
    """coefficients (c1, c2, c3) of det(x - M) = x^3 - c1 x^2 + c2 x - c3"""
    c1 = M[0][0] + M[1][1] + M[2][2]
    c2 = sum(M[i][i] * M[j][j] - M[i][j] * M[j][i] for i in range(3) for j in range(i + 1, 3))
    c3 = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
          + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    return c1, c2, c3


n_inj = n_len2 = n_full = n_settled = 0
ok_eq = ok_inj_traces = True
for q in all_readouts(3, 2):
    mod = Model(3, 2, q)
    gens = set(mod.g_mult())
    inj = all_constant(composites(gens, 2, 3))
    ok_eq &= inj == (not pair_graph_has_cycle(gens, 3))
    n_inj += inj
    n_len2 += inj and not all_constant(gens)
    M = mod.M()
    tr = traces(M, 3)
    full = tr == [9, 81, 729]
    ok_eq &= full == (charpoly3(M) == (9, 0, 0))
    if inj:
        ok_inj_traces &= full
    if full:
        n_full += 1
        n_settled += inj or M[0] == M[1] == M[2]
check("ternary m = 2: injectivity by the pair graph on letters agrees with the length-2 criterion, and the traces "
      "9, 81, 729 hold iff det(x - M) = x^2 (x - 9)", ok_eq, True)
check("ternary m = 2: 513 readouts have beta injective, and for 414 of them some g_b is not constant, so length 2 "
      "is needed", (n_inj, n_len2), (513, 414))
check("ternary m = 2: every injective readout has the period counts 9^n of the full 9-shift", ok_inj_traces, True)
check("ternary m = 2: 723 readouts have det(x - M) = x^2 (x - 9); 705 of them have equal rows of M or beta "
      "injective, so Omega is a full 9-shift; 18 are not decided", (n_full, n_settled, n_full - n_settled), (723, 705, 18))
qex = {(c, x): (x, (x + 1) % 3, (2, 1, 1)[x])[c] for c in range(3) for x in range(3)}
mex = Model(3, 2, qex)
Mex = mex.M()
check("ternary m = 2: q(0, x) = x, q(1, x) = x + 1 mod 3, q(2, x) = 2, 1, 1 gives M = [[2,4,3],[0,5,4],[4,3,2]] with "
      "det(x - M) = x^2 (x - 9), beta not injective and distinct rows, so it is one of the 18 open cases",
      (Mex, charpoly3(Mex), all_constant(composites(set(mex.g_mult()), 2, 3)), len({tuple(r) for r in Mex})),
      ([[2, 4, 3], [0, 5, 4], [4, 3, 2]], (9, 0, 0), False, 3))

# ===========================================================================
print("--- Part 4. Theorem 3: AND and OR, and the book's instance")

for m, nmax in ((1, 12), (2, 12), (3, 8)):
    for name, q in (("AND", AND(m)), ("OR", OR(m))):
        mod = Model(2, m, q)
        check("%s, m = %d: tile-level number of n-periodic towers is N^n + 1 for n <= %d, N = %d"
              % (name, m, nmax, mod.N), traces(mod.window_matrix(), nmax), [mod.N ** n + 1 for n in range(1, nmax + 1)])
    Nm = 2 ** (m * (m - 1))
    check("AND, m = %d: M = [[N, 0], [N - 1, 1]] in the order 0, 1" % m, Model(2, m, AND(m)).M(), [[Nm, 0], [Nm - 1, 1]])

ok = True
for m in (2, 3):
    mod = Model(2, m, AND(m))
    full = tuple((1,) * m for _ in range(m - 1))
    others = [b for b in mod.bodies if b != full]
    ok &= len(fibre(mod, (full,), (), 8)) == 2
    for b in others:
        ok &= len(fibre(mod, (full, b), (), 8)) == 1
        two = fibre(mod, (full,), (b, full, full), 8)
        ok &= len(two) == 2
        A_, B_ = sorted(two)
        diff = [k for k in range(len(A_)) if A_[k] != B_[k]]
        # kept layers 0..5: 0, 1, 2 periodic (full), 3 is b, 4 and 5 full; s(b) = 2, so they differ at k <= 4
        ok &= diff == [0, 1, 2, 3, 4]
check("Theorem 3(b), m = 2, 3: two towers over a full past, one over a past with infinitely many non-full bodies; "
      "the two towers differ exactly in the layers up to two above the last full body", ok, True)

# The book's instance (39.16.1): w(j, v) is bit 2 off_j + off_v of a 64-bit word
OFF = [0, 1, 4, 5, 16, 17, 20, 21]
OCT0 = sum(1 << o for o in OFF)
FULL = (1 << 64) - 1
WINDOW = OCT0 << 42
BODY = FULL ^ WINDOW
CORNER = 1 << 63
ROWMASK = [OCT0 << (2 * o) for o in OFF]


def coarsen_all(w):
    return sum(1 << j for j in range(8) if w & ROWMASK[j] == ROWMASK[j])


def coarsen_any(w):
    return sum(1 << j for j in range(8) if w & ROWMASK[j])


def pext(w):
    return sum(((w >> (42 + OFF[j])) & 1) << j for j in range(8))


def pdep(b):
    return sum(((b >> j) & 1) << (42 + OFF[j]) for j in range(8))


def inflate(b):
    return sum(ROWMASK[j] for j in range(8) if b >> j & 1)


check("book: row j is the octant 2 off_j + Oct(0); the window is row 7 = bits {42,43,46,47,58,59,62,63}",
      (OCT0, WINDOW, BODY, sorted(i for i in range(64) if WINDOW >> i & 1)),
      (0x330033, 0xCC00CC0000000000, 0x33FF33FFFFFFFFFF, [42, 43, 46, 47, 58, 59, 62, 63]))
check("book: 56 body bits, and the corner (row 7, column 7) is bit 63", (bin(BODY).count("1"), 42 + OFF[7]), (56, 63))
check("book: PEXT o PDEP = id and Coarsen o Inflate = id on 8-bit words, so every window is the coarse word of a tile",
      all(pext(pdep(b)) == b and coarsen_all(inflate(b)) == b and coarsen_any(inflate(b)) == b for b in range(256)),
      True)

brng = random.Random(11)
for name, rd, full_val in (("AND", coarsen_all, FULL), ("OR", coarsen_any, 0)):
    c1 = full_val
    c2 = full_val ^ CORNER
    fb = BODY if name == "AND" else 0
    check("book, %s: the two towers over the constant body sequence are constant: %s and %s"
          % (name, hex(c1), hex(c2)), (pext(c1) == rd(c1), pext(c2) == rd(c2), c1 & BODY == c2 & BODY == fb),
          (True, True, True))
    ok_diff = ok_corner = ok_count = ok_formula = True
    for trial in range(300):
        s = brng.randrange(0, 5)
        bod = [fb] * (s + 1)
        nb = fb
        while nb == fb:
            nb = brng.getrandbits(64) & BODY if brng.random() < .5 else fb ^ (1 << brng.choice(
                [i for i in range(64) if BODY >> i & 1]))
        bod.append(nb)
        while len(bod) < 12:
            bod.append(brng.choice([fb, brng.getrandbits(64) & BODY]))
        towers = []
        for start in (c1, c2):
            w = [start]
            for k in range(1, 12):
                w.append(pdep(rd(w[-1])) | bod[k])
            towers.append(w)
        for k in range(12):
            ok_diff &= towers[0][k] ^ towers[1][k] == (CORNER if k <= s + 2 else 0)
        for w in towers:
            for k in range(2, 12):
                ok_corner &= (w[k] >> 63 & 1) == (1 if w[k - 2] == c1 else 0) ^ (0 if name == "AND" else 1)
                rest = pdep(rd(bod[k - 1]) & 0x7F)
                ok_formula &= w[k] & ~CORNER == bod[k] | rest
        win = set(range(256))
        for k in range(12):
            win = {rd(pdep(x) | bod[k]) for x in win}
            ok_count &= len(win) == (1 if k >= s + 2 else 2)
    word = "full (all ones)" if name == "AND" else "empty (all zeros)"
    check("book, %s: 300 body sequences %s up to layer s, s < 5: the two towers differ exactly in bit 63 of "
          "the layers k <= s + 2" % (name, word), ok_diff, True)
    check("book, %s: bit 63 of w_k is [w_(k-2) = %s], and the other 63 bits are b_k | PDEP of the coarse word of b_(k-1)"
          % (name, hex(c1)), (ok_corner, ok_formula), (True, True))
    check("book, %s: pushing all 256 windows up, two survive while the bodies are %s and one after the first "
          "other body" % (name, word.split()[0]), ok_count, True)

N = 2 ** 56
W = [[0] * 256 for _ in range(256)]
for u in range(256):
    for v in range(256):
        if v >> 7 == int(u == 255):
            W[u][v] = 255 ** (7 - bin(v & 127).count("1"))
check("book, AND: the 256 x 256 window matrix (rows of the body counted by 255 ** zeros) accounts for all 2^64 tiles",
      sum(map(sum, W)), 2 ** 64)
check("book, AND: trace W = N + 1 and trace W^2 = N^2 + 1 for N = 2^56",
      (sum(W[i][i] for i in range(256)), sum(W[i][j] * W[j][i] for i in range(256) for j in range(256))),
      (N + 1, N ** 2 + 1))
Wcls = [[sum(W[u][v] for v in range(256) if int(v == 255) == b) for b in (0, 1)] for u in (0, 255)]
check("book, AND: W lumps onto the classes {window != full}, {window full} with matrix [[N, 0], [N - 1, 1]]",
      Wcls, [[N, 0], [N - 1, 1]])
check("book, AND: number of n-periodic towers N^n + 1 for n <= 12", traces(Wcls, 12), [N ** n + 1 for n in range(1, 13)])
check("book, AND: N^n + 1 is not R^n for any R (n = 1, 2), so Omega is not conjugate to a full shift",
      (N + 1) ** 2 == N ** 2 + 1, False)

mod = Model(2, 2, AND(2))
check("AND, m = 2, tile level: window-matrix entry (u, v) is (2^m - 1)^(zeros of v outside the corner) times "
      "[v(i0) = AND(u)], the formula used above for the book with 255 = 2^8 - 1", mod.window_matrix(),
      [[3 ** (1 - (v[0])) * (v[1] == int(u == (1, 1))) for v in mod.words] for u in mod.words])

# ===========================================================================
print("--- Part 5. Proposition 4: the scale law")


def world(d):
    T = list(itertools.product(range(4), repeat=d))
    ix = {x: i for i, x in enumerate(T)}
    J = list(itertools.product((0, 1), repeat=d))
    Oct = [[ix[tuple(2 * a + b for a, b in zip(j, v))] for v in J] for j in J]
    vJ = [ix[tuple(2 + a for a in j)] for j in J]
    nb = [[ix[x[:c] + (x[c] + e,) + x[c + 1:]] for c in range(d) for e in (1, -1) if 0 <= x[c] + e < 4] for x in T]
    return T, J, Oct, vJ, nb


INF = 10 ** 9


def dist_field(S, nb, n):
    D = [INF] * n
    dq = deque(S)
    for x in S:
        D[x] = 0
    while dq:
        x = dq.popleft()
        for y in nb[x]:
            if D[y] == INF:
                D[y] = D[x] + 1
                dq.append(y)
    return D


def law(P, C, Wd):
    T, J, Oct, vJ, nb = Wd
    p, c = set(P), set(C)
    expand = lambda S: S | {y for x in S for y in nb[x]}
    for _ in range(3 * len(T[0]) + 2):
        for j in range(len(J)):
            if (vJ[j] in p) != set(Oct[j]).issubset(c):
                return False
        p, c = expand(p), expand(expand(c))
    return True


def criterion(P, C, Wd):
    T, J, Oct, vJ, nb = Wd
    a, b = dist_field(P, nb, len(T)), dist_field(C, nb, len(T))
    half = lambda x: INF if x == INF else (x + 1) // 2
    return all(a[vJ[j]] == half(max(b[u] for u in Oct[j])) for j in range(len(J)))


def parent(C, body, Wd):
    T, J, Oct, vJ, nb = Wd
    return {vJ[j] for j in range(len(J)) if set(Oct[j]).issubset(set(C))} | set(body)


prng = random.Random(3)
for d in (1, 2, 3):
    Wd = world(d)
    T, J, Oct, vJ, nb = Wd
    n = len(T)
    window = set(vJ)
    bodyc = [x for x in range(n) if x not in window]
    if d == 1:
        pairs = [([x for x in range(n) if c >> x & 1], [bodyc[i] for i in range(len(bodyc)) if b >> i & 1])
                 for c in range(2 ** n) for b in range(2 ** len(bodyc))]
        rng_label = "all %d" % len(pairs)
    else:
        reps = 200 if d == 2 else 40
        pairs = [([x for x in range(n) if prng.random() < p], [x for x in bodyc if prng.random() < r])
                 for p in (.05, .2, .5, .8, .95) for r in (0, .05, .2, .5) for _ in range(reps)]
        rng_label = "%d random" % len(pairs)
    holds = 0
    ok = True
    for C, b in pairs:
        P = parent(C, b, Wd)
        lw = law(P, C, Wd)
        ok &= lw == criterion(P, C, Wd)
        holds += lw
    check("Proposition 4(1), d = %d: the law for all t holds iff the distance criterion holds (%s legal pairs of "
          "layers; the law holds for %d)" % (d, rng_label, holds), ok, True)
    ok = True
    for Wm in range(2 ** len(J)):
        C = [u for j in range(len(J)) if Wm >> j & 1 for u in Oct[j]]
        P = [vJ[j] for j in range(len(J)) if Wm >> j & 1]
        ok &= parent(C, [], Wd) == set(P) and law(P, C, Wd) and criterion(P, C, Wd)
    check("Proposition 4(2), d = %d: all %d pairs (union of Oct(J), {v_J}) over J in W obey the law for all t"
          % (d, 2 ** len(J)), ok, True)
    C = [u for u in Oct[0] if u != 0]
    P = parent(C, [], Wd)
    check("Proposition 4(3), d = %d: S_(k-1) = Oct(0) minus the voxel 0 under S_k = empty violates the law at t = 1"
          % d, (P, law(P, C, Wd)), (set(), False))
    both = []
    for Wm in range(2 ** len(J)):
        w = {vJ[j] for j in range(len(J)) if Wm >> j & 1}
        if all(set(o).issubset(w) or not set(o) & w for o in Oct):
            both.append(Wm)
    check("Proposition 4(4), d = %d: a set of window voxels {v_J : J in W} is a union of octants only for W empty "
          "and W = {all J}, i.e. the empty set and Oct(i0)" % d, both, [0, 2 ** len(J) - 1])


def F64(w):
    return (w | (w & 0x7777777777777777) << 1 | (w & 0xEEEEEEEEEEEEEEEE) >> 1 | (w & 0x0FFF0FFF0FFF0FFF) << 4
            | (w & 0xFFF0FFF0FFF0FFF0) >> 4 | (w & 0x0000FFFFFFFFFFFF) << 16 | w >> 16)


def law64(child, par, tmax=10):
    a, b = child, par
    for _ in range(tmax):
        if pext(b) != coarsen_all(a):
            return False
        a, b = F64(F64(a)), F64(b)
    return True


check("book: the 256 pairs PDEP_42(W) over Inflate(W) of (39.16.2) obey the law for t = 0, ..., 9 (all t)",
      all(law64(inflate(Wb), pdep(Wb)) for Wb in range(256)), True)
check("book: the child 0x330032 under the parent 0 is a legal pair, and the law fails at t = 1",
      (pext(0) == coarsen_all(0x330032) == 0, law64(0x330032, 0), coarsen_all(F64(F64(0x330032))) & 1), (True, False, 1))
chain = [(V, Wb) for V in range(256) for Wb in range(256) if pdep(V) == inflate(Wb)]
check("book: PDEP_42(V) = Inflate(W) only for (V, W) = (0, 0) and (255, 128), so the hypothesis of (39.16.2) "
      "holds for three consecutive pairs of adjacent layers only when all four layers are zero",
      (chain, [(a, c) for a, b in chain for b2, c in chain if b == b2]), ([(0, 0), (255, 128)], [(0, 0)]))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
