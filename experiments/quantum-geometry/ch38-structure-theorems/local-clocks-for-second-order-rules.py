#!/usr/bin/env python3
"""Finite checks for local-clocks-for-second-order-rules.md.

A network of cells is updated by a rule that archives the current frame n of a
cell in the slot p.  The program tests, directly on the definitions,

* the phase-bit protocol and the Z/3 protocol that replace the global tick
  (Theorems A and B), on all graphs with at most 4 vertices and on the
  96-bit world of Section 38.54 of "Geometric Intuition for Quantum Computing";
* reads taken at different moments (Proposition E);
* the number of worlds behind one slice when neighbours are two ticks apart
  (Theorem C) and which cells can still compute their next state (Theorem D);
* the examples of Section 7 and the counters modulo 2 (Proposition F).

Standard library only, no input files, own pseudo-random numbers, so that the
output is the same on every machine.  Exit status 1 if a check fails.
"""
import sys
from collections import Counter
from itertools import combinations, permutations, product

CHECKS = FAILURES = 0

def check(claim, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + claim)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (claim, got, expected))

class Rng:
    """64-bit linear congruential generator; the high bits are used."""

    def __init__(self, seed):
        self.s = seed

    def below(self, n):
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) & (2 ** 64 - 1)
        return (self.s >> 33) % n

    def choice(self, seq):
        return seq[self.below(len(seq))]

    def shuffled(self, seq):
        a = list(seq)
        for i in range(len(a) - 1, 0, -1):
            j = self.below(i + 1)
            a[i], a[j] = a[j], a[i]
        return a

# graphs and orientations
def neighbours(n, edges):
    return [[v for e in edges if i in e for v in e if v != i] for i in range(n)]

def all_graphs(n):
    pairs = list(combinations(range(n), 2))
    for m in range(1 << len(pairs)):
        yield [e for z, e in enumerate(pairs) if m >> z & 1]

def acyclic_orientations(n, edges):
    """Every acyclic orientation comes from a linear order of the vertices."""
    return sorted({tuple((u, v) if q[u] < q[v] else (v, u) for u, v in edges)
                   for q in permutations(range(n))})

def admissible(k, orient):
    return all(0 <= k[u] - k[v] <= 1 for u, v in orient)

def slack_one(k, edges):
    return all(-1 <= k[u] - k[v] <= 1 for u, v in edges)

def bump(k, i):
    return k[:i] + (k[i] + 1,) + k[i + 1:]

# The two protocols.  A rule sees registers only: m = 2 with an orientation, or
# m = 3 without one.  ready: the test for neighbour j; slot: the slot read from j;
# back: the test for a backward step.
class Protocol:
    def enabled(self, i, r):
        return all(self.ready(i, j, r) for j in self.nb[i])

class PhaseBit(Protocol):
    m = 2

    def __init__(self, orient, nb):
        self.out, self.nb = set(orient), nb

    def ready(self, i, j, r):
        return (r[j] == r[i]) == ((i, j) in self.out)

    def slot(self, i, j, r):
        return "n" if (i, j) in self.out else "p"

    def back(self, i, r):
        return all((r[j] != r[i]) == ((i, j) in self.out) for j in self.nb[i])

class ModThree(Protocol):
    m = 3

    def __init__(self, nb):
        self.nb = nb

    def ready(self, i, j, r):
        return (r[j] - r[i]) % 3 != 2

    def slot(self, i, j, r):
        return "n" if r[j] == r[i] else "p"

    def back(self, i, r):
        return all((r[j] - r[i]) % 3 != 1 for j in self.nb[i])

# 1. The cell of (38.53.4) and the coupling (38.54.1)
def gates(n, u):
    out = 0
    for a in range(3):
        m, x, y = u >> 2 * a & 3, n >> (a + 1) % 3 & 1, n >> (a + 2) % 3 & 1
        out |= (0, 1, x, 1 - (x & y))[m] << a
    return out

MU = (0, 2, 3, 1)
R42 = [sum((MU[(u >> 2 * a & 3) ^ 2] ^ 2) << 2 * a for a in range(3)) for u in range(64)]
R42INV = [R42[R42[u]] for u in range(64)]
F3 = [[gates(n, u) for u in range(64)] for n in range(8)]

def bit_map(order):
    return [sum((x >> order[a] & 1) << a for a in range(3)) for x in range(8)]

AXIS = {1: bit_map((1, 0, 2)), 2: bit_map((0, 2, 1)), 4: bit_map((2, 0, 1))}
AXIS_INV = {a: [t.index(v) for v in range(8)] for a, t in AXIS.items()}
CUBE_EDGES = [(i, i ^ a) for i in range(8) for a in (1, 2, 4) if i < i ^ a]
CUBE_NB = neighbours(8, CUBE_EDGES)

def phi(e, d, h):
    p, n, u = h
    return n, p ^ F3[n][u] ^ e, R42[u ^ d]

def phi_inv(e, d, h):
    p, n, u = h
    v = R42INV[u] ^ d
    return n ^ F3[p][v] ^ e, p, v

def flux(i, a):
    return AXIS[1][a[i ^ 1]] ^ AXIS[2][a[i ^ 2]] ^ AXIS[4][a[i ^ 4]]

def cube_step(c, w):
    a = [h[1] for h in w]
    return tuple(phi(flux(i, a), c[i], w[i]) for i in range(8))

def cube_history(w, controls):
    hist = [w]
    for c in controls:
        hist.append(cube_step(c, hist[-1]))
    return hist

def random_world(rng):
    return tuple((rng.below(8), rng.below(8), rng.below(64)) for _ in range(8))

def random_controls(rng, t):
    return [[rng.below(64) for _ in range(8)] for _ in range(t)]

def section_cell():
    check("R42 satisfies R^3 = 1 and fixes only 42",
          ([R42[R42INV[u]] for u in range(64)], [u for u in range(64) if R42[u] == u]),
          (list(range(64)), [42]))
    states = [(p, n, u) for u in range(64) for n in range(8) for p in range(8)]
    bad = 0
    for e in range(8):
        for d in range(64):
            images = [phi(e, d, h) for h in states]
            bad += len(set(images)) != 4096
            bad += sum(g[0] != h[1] for g, h in zip(images, states))
            bad += [phi_inv(e, d, g) for g in images] != states
    check("(38.53.4): p' = n, inverse formula and bijectivity on all 512 x 4096 transitions", bad, 0)
    w, seen = ((0, 0, 42),) * 8, []
    for t in range(5):
        w = cube_step([22 * (t == 0 and i == 0) for i in range(8)], w)
        seen.append([h[1] for h in w])
    check("the implementation reproduces the light cone (38.54.4)",
          (seen[0], seen[1], [seen[2][i] for i in (1, 2, 4)], [seen[3][i] for i in (3, 5, 6, 7)], seen[4][7]),
          ([0] * 8, [1] + [0] * 7, [2, 1, 2], [6, 5, 6, 0], 3))

# 2. Theorems A and B on all small graphs, for arbitrary cells
class System:
    """Cells with |S_i| <= 4 and random time-dependent updates with (Arch); bij=True adds (Bij).
    f[i][t][a] is the list x -> f_{i,t}(x, a)."""
    def __init__(self, rng, n, edges, horizon, bij):
        self.n, self.nb = n, neighbours(n, edges)
        self.size, self.nmap, self.pmap = [], [], []
        letters = []
        for _ in range(n):
            letters.append(1 + rng.below(3))
            s = letters[-1] + rng.below(5 - letters[-1])
            nm = [rng.below(letters[-1]) for _ in range(s)]
            pm = rng.shuffled(nm)
            while not bij:
                pm = [rng.below(letters[-1]) for _ in range(s)]
                if set(nm) <= set(pm):
                    break
            self.size.append(s)
            self.nmap.append(nm)
            self.pmap.append(pm)
        self.f = []
        for i in range(n):
            args = list(product(*[range(letters[j]) for j in self.nb[i]]))
            self.f.append([{a: self.update(rng, i, bij) for a in args} for _ in range(horizon)])

    def update(self, rng, i, bij):
        nm, pm, s = self.nmap[i], self.pmap[i], self.size[i]
        if not bij:
            return [rng.choice([y for y in range(s) if pm[y] == nm[x]]) for x in range(s)]
        out = [0] * s
        for letter in set(nm):
            targets = rng.shuffled([y for y in range(s) if pm[y] == letter])
            for x in range(s):
                if nm[x] == letter:
                    out[x] = targets.pop()
        return out

    def read(self, j, x, slot):
        return self.nmap[j][x] if slot == "n" else self.pmap[j][x]

    def step(self, t, w):
        return tuple(self.f[i][t][tuple(self.nmap[j][w[j]] for j in self.nb[i])][w[i]]
                     for i in range(self.n))

    def history(self, w, horizon):
        hist = [w]
        for t in range(horizon):
            hist.append(self.step(t, hist[-1]))
        return hist

    def fire(self, rule, i, t, r, x):
        a = tuple(self.read(j, x[j], rule.slot(i, j, r)) for j in self.nb[i])
        return self.f[i][t][a][x[i]]

def section_small_graphs():
    """Complete search over tick vectors, for all worlds at the same time."""
    rng = Rng(20261224)
    bad, moves, vectors, runs, subsets = Counter(), 0, 0, 0, 0
    for n in range(1, 5):
        horizon = 3 if n < 4 else 2
        box = list(product(range(horizon + 1), repeat=n))
        for edges in all_graphs(n):
            orients = acyclic_orientations(n, edges)
            for bij in (True, False):
                runs += 1
                system = System(rng, n, edges, horizon, bij)
                worlds = list(product(*[range(s) for s in system.size]))
                hists = [system.history(w, horizon) for w in worlds]
                slices = {k: [tuple(h[k[i]][i] for i in range(n)) for h in hists] for k in box}
                union = set()
                for orient in orients + [None]:
                    rule = PhaseBit(orient, system.nb) if orient is not None else ModThree(system.nb)
                    seen, stack = {(0,) * n: list(worlds)}, [(0,) * n]
                    while stack:
                        k = stack.pop()
                        r = [x % rule.m for x in k]
                        on = [i for i in range(n) if rule.enabled(i, r)]
                        bad["deadlock"] += not on
                        bad["adjacent"] += sum(orient is not None or k[u] != k[v]
                                               for u, v in edges if u in on and v in on)
                        on = [i for i in on if k[i] < horizon]
                        bad["terminal"] += not on and k != (horizon,) * n
                        for i in on:
                            moves += 1
                            k2 = bump(k, i)
                            new = [x[:i] + (system.fire(rule, i, k[i], r, x),) + x[i + 1:] for x in seen[k]]
                            bad["slice"] += new != slices.get(k2)
                            if k2 not in seen:
                                seen[k2] = new
                                stack.append(k2)
                        if orient is None:
                            for m in range(1 << len(on)):
                                part = [i for z, i in enumerate(on) if m >> z & 1]
                                subsets += 1
                                new = [tuple(system.fire(rule, i, k[i], r, x) if i in part else x[i]
                                             for i in range(n)) for x in seen[k]]
                                bad["atomic"] += new != slices[tuple(k[i] + (i in part) for i in range(n))]
                    vectors += len(seen)
                    want = {k for k in box if (admissible(k, orient) if orient is not None
                                               else slack_one(k, edges))}
                    bad["reachable"] += set(seen) != want
                    if bij:
                        bad["bijective"] += sum(len(set(c)) != len(worlds) for c in seen.values())
                    if orient is not None:
                        union |= set(seen)
                        for k in seen:                  # A(v): every admissible k' >= k is reached from k
                            cone, stack = {k}, [k]
                            while stack:
                                q = stack.pop()
                                new = {bump(q, i) for i in range(n)
                                       if q[i] < horizon and rule.enabled(i, [x % 2 for x in q])} - cone
                                cone |= new
                                stack += new
                            bad["cone"] += cone != {q for q in want if all(x <= y for x, y in zip(k, q))}
                    else:
                        bad["union"] += union != want
    check("all graphs on 1 to 4 vertices, one bijective and one general system each", runs, 150)
    check("size of the search: tick vectors visited, moves, concurrent steps", (vectors, moves, subsets),
          (23186, 37128, 35266))
    for key, claim in (
            ("reachable", "A(v), B(iii): the reachable tick vectors are the admissible, resp. slack-one vectors"),
            ("cone", "A(v): from k exactly the admissible k' >= k are reached"),
            ("union", "B(iii): slack-one vectors = union of the admissible vectors over all acyclic orientations"),
            ("deadlock", "A(ii), B(ii): some cell is always enabled"),
            ("terminal", "A(ii), B(ii): with a horizon T only (T,...,T) is terminal"),
            ("adjacent", "A(iii), B(iv): adjacent cells enabled together never (bit), or at equal ticks (Z/3)"),
            ("slice", "A(iv), B(i): the configuration is X_k(W) after every move, for every world W"),
            ("atomic", "B(iv): every set of enabled cells may fire in one step, with the result X_k'(W)"),
            ("bijective", "A(vi), B(v): X_k is a bijection for every reachable k when (Bij) holds")):
        check(claim, bad[key], 0)
    # a directed cycle blocks the phase-bit protocol
    rule = PhaseBit([(0, 1), (1, 2), (2, 0)], neighbours(3, [(0, 1), (1, 2), (0, 2)]))
    check("cyclic orientation of a triangle: no cell is enabled at the start",
          [i for i in range(3) if rule.enabled(i, [0, 0, 0])], [])

# 3. The 96-bit world of Section 38.54
def cube_orientation(kind, rng):
    if kind == "parity":
        rank = [bin(i).count("1") % 2 for i in range(8)]
    elif kind == "index":
        rank = list(range(8))
    else:
        rank = rng.shuffled(range(8))
    return tuple((u, v) if rank[u] < rank[v] else (v, u) for u, v in CUBE_EDGES)

def cube_fire(rule, i, control, r, x, wrong_slot=False):
    a = [0] * 8
    for j in CUBE_NB[i]:
        a[j] = x[j][1] if rule.slot(i, j, r) == "n" or wrong_slot else x[j][0]
    e = flux(i, a)
    return phi(e, control, x[i]), e

def section_cube_runs():
    rng, horizon = Rng(3854), 10
    for kind in ("parity", "index", "random", "Z/3"):
        bad, firings, together, steps = Counter(), 0, 0, 0
        for _ in range(100):
            w, controls = random_world(rng), random_controls(rng, horizon)
            hist = cube_history(w, controls)
            orient = None if kind == "Z/3" else cube_orientation(kind, rng)
            rule = ModThree(CUBE_NB) if orient is None else PhaseBit(orient, CUBE_NB)
            x, k, r = list(w), [0] * 8, [0] * 8
            while min(k) < horizon:
                on = [i for i in range(8) if k[i] < horizon and rule.enabled(i, r)]
                bad["deadlock"] += not on
                together += any(u in on and v in on for u, v in CUBE_EDGES)
                part = [i for i in on if kind == "Z/3" and rng.below(2)] or [rng.choice(on)]
                new = {}
                for i in part:
                    new[i], e = cube_fire(rule, i, controls[k[i]][i], r, x)
                    bad["inverse"] += phi_inv(e, controls[k[i]][i], new[i]) != x[i]
                for i in part:
                    x[i], k[i], r[i] = new[i], k[i] + 1, (r[i] + 1) % rule.m
                steps, firings = steps + 1, firings + len(part)
                bad["slice"] += any(x[i] != hist[k[i]][i] for i in range(8))
                bad["slack"] += not (admissible(k, orient) if orient else slack_one(k, CUBE_EDGES))
            # backwards to tick 0 with the local backward rule
            while max(k) > 0:
                i = rng.choice([i for i in range(8) if k[i] > 0 and rule.back(i, r)])
                a = [0] * 8
                for j in CUBE_NB[i]:
                    a[j] = x[j][0] if r[j] == r[i] else x[j][1]
                k[i], r[i] = k[i] - 1, (r[i] - 1) % rule.m
                x[i] = phi_inv(flux(i, a), controls[k[i]][i], x[i])
                bad["back"] += x[i] != hist[k[i]][i]
            bad["back"] += tuple(x) != w
        what = "Z/3 protocol with random concurrent steps" if kind == "Z/3" else "phase bit, %s orientation" % kind
        check("cube, %s: 100 runs of 10 ticks and back, %d steps, no deviation from the synchronous history"
              % (what, steps), (firings, sum(bad.values())), (8000, 0))
        if kind == "Z/3":
            check("cube, Z/3: adjacent cells were enabled together in most states", together > steps // 2, True)
        else:
            check("cube, %s orientation: adjacent cells are never enabled together" % kind, together, 0)
    # negative control: read the current frame of a neighbour that is one ahead
    wrong = 0
    for _ in range(20):
        w, controls = random_world(rng), random_controls(rng, 4)
        hist, rule = cube_history(w, controls), PhaseBit(cube_orientation("parity", rng), CUBE_NB)
        x, k = list(w), [0] * 8
        while min(k) < 4:
            r = [t % 2 for t in k]
            i = rng.choice([i for i in range(8) if k[i] < 4 and rule.enabled(i, r)])
            x[i], k[i] = cube_fire(rule, i, controls[k[i]][i], r, x, wrong_slot=True)[0], k[i] + 1
        wrong += tuple(x) != hist[4]
    check("negative control: reading n instead of p from a neighbour one ahead spoils all 20 runs", wrong, 20)

def section_cube_vectors():
    counts = []
    for kind in ("parity", "index", "Z/3"):
        orient = None if kind == "Z/3" else cube_orientation(kind, None)
        rule = ModThree(CUBE_NB) if orient is None else PhaseBit(orient, CUBE_NB)
        seen, stack = {(0,) * 8}, [(0,) * 8]
        while stack:
            k = stack.pop()
            r = [t % rule.m for t in k]
            new = {bump(k, i) for i in range(8) if k[i] < 3 and rule.enabled(i, r)} - seen
            seen |= new
            stack += new
        counts.append((len(seen), seen == {k for k in product(range(4), repeat=8)
                                           if (admissible(k, orient) if orient else slack_one(k, CUBE_EDGES))}))
    check("cube, ticks 0 to 3: reachable = admissible for parity and index, = slack-one for Z/3",
          counts, [(111, True), (95, True), (1238, True)])

# 4. Reverse runs, waiting times, reads at different moments
def random_case(rng, n, bit, horizon, bij):
    """A random graph with one of the two protocols, random cells and a world."""
    edges = [e for e in combinations(range(n), 2) if rng.below(5) < 3]
    rank, nb = rng.shuffled(range(n)), neighbours(n, edges)
    rule = PhaseBit([(u, v) if rank[u] < rank[v] else (v, u) for u, v in edges], nb) if bit else ModThree(nb)
    system = System(rng, n, edges, horizon, bij)
    w = tuple(rng.below(size) for size in system.size)
    return rule, system, system.history(w, horizon)

def section_reverse():
    rng, bad, moves, floor = Rng(77), 0, 0, 0
    for trial in range(600):
        n = 1 + rng.below(5)
        rule, system, hist = random_case(rng, n, trial % 2 == 0, 4, True)
        x, k, r = list(hist[4]), [4] * n, [4 % rule.m] * n
        while max(k) > 0:
            on = [i for i in range(n) if rule.back(i, r)]
            floor += any(k[i] == 0 for i in on)
            i = rng.choice([i for i in on if k[i] > 0])
            a = tuple(system.read(j, x[j], "p" if r[j] == r[i] else "n") for j in system.nb[i])
            k[i], r[i] = k[i] - 1, (r[i] - 1) % rule.m
            x[i] = system.f[i][k[i]][a].index(x[i])
            bad += any(x[l] != hist[k[l]][l] for l in range(n))
            moves += 1
    check("A(vii), B(v): %d backward moves on 600 random graphs follow the history backwards" % moves, bad, 0)
    check("the condition k_i >= 1 is needed: states in which the registers alone allow a step below 0",
          floor > 0, True)

def shortest(n, cost):
    """Least cost of a path between any two vertices; cost[x, y] of one edge."""
    d = [[0 if x == y else cost.get((x, y), 10 ** 6) for y in range(n)] for x in range(n)]
    for m, x, y in product(range(n), repeat=3):
        d[x][y] = min(d[x][y], d[x][m] + d[m][y])
    return d

def against(n, orient):
    """D(x, y): least number of edges walked against the orientation."""
    return shortest(n, {**{(u, v): 0 for u, v in orient}, **{(v, u): 1 for u, v in orient}})

def distances(n, edges):
    return shortest(n, {**{(u, v): 1 for u, v in edges}, **{(v, u): 1 for u, v in edges}})

def longest_wait(n, i, tau, legal):
    """Longest chain of single moves among legal vectors with k_i = tau."""
    ranges = [range(tau, tau + 1) if l == i else range(2 * tau + 1) for l in range(n)]
    best = {}
    for k in sorted((k for k in product(*ranges) if legal(k)), key=lambda k: -sum(k)):
        best[k] = max([1 + best[bump(k, l)] for l in range(n) if l != i and bump(k, l) in best], default=0)
    return max(best.values())

def section_waiting():
    bad, cases, strict = 0, 0, 0
    for n in range(2, 5):
        for edges in all_graphs(n):
            dist = distances(n, edges)
            if max(dist[0]) >= n:                       # not connected
                continue
            for i in range(n):
                bad += longest_wait(n, i, n - 1, lambda k: slack_one(k, edges)) != 2 * sum(dist[i])
                for orient in acyclic_orientations(n, edges):
                    cost = against(n, orient)
                    bound = sum(cost[i][l] + cost[l][i] for l in range(n))
                    bad += bound > sum(dist[i])
                    bad += longest_wait(n, i, n - 1, lambda k: admissible(k, orient)) != bound
                    cases, strict = cases + 1, strict + (bound < sum(dist[i]))
    check("A(viii), B(vi): longest waiting times on all connected graphs with 2 to 4 vertices, %d oriented cases" % cases,
          (bad, cases), (0, 1842))
    check("cases in which the phase-bit bound is smaller than the sum of the distances", strict, 192)
    costs = [against(8, cube_orientation(kind, None)) for kind in ("parity", "index")]
    sums = {sum(cost[i][l] + cost[l][i] for l in range(8)) for i in range(8) for cost in costs}
    dist = distances(8, CUBE_EDGES)
    check("cube: while one cell waits the others fire at most 12 times (bit, parity or index), 24 times (Z/3)",
          (sums, {2 * sum(row) for row in dist}), ({12}, {24}))

def section_scattered_reads():
    rng, bad, moved = Rng(5), 0, Counter()
    for trial in range(400):
        n, bit = 2 + rng.below(4), trial % 2 == 0
        rule, system, hist = random_case(rng, n, bit, 5, False)
        x, k, r, notes = list(hist[0]), [0] * n, [0] * n, [{} for _ in range(n)]
        while min(k) < 5:
            i = rng.below(n)
            if k[i] == 5:
                continue
            missing = [j for j in system.nb[i] if j not in notes[i]]
            if missing:
                j = rng.choice(missing)
                if rule.ready(i, j, r):
                    notes[i][j] = (system.read(j, x[j], rule.slot(i, j, r)), k[j])
                continue
            moved[bit] += any(notes[i][j][1] != k[j] for j in system.nb[i])
            x[i] = system.f[i][k[i]][tuple(notes[i][j][0] for j in system.nb[i])][x[i]]
            k[i], r[i], notes[i] = k[i] + 1, (r[i] + 1) % rule.m, {}
            bad += any(x[l] != hist[k[l]][l] for l in range(n))
    check("Proposition E: neighbours read one at a time, 400 random runs, same configurations", bad, 0)
    check("a neighbour moved between read and write: never with the bit, often with Z/3",
          (moved[True], moved[False] > 100), (0, True))

# 5. Theorem C: linear algebra over F_2, rows as bit masks
def rank2(rows):
    rows, r = [x for x in rows if x], 0
    while rows:
        q = rows.pop()
        low = q & -q
        rows, r = [y for y in (x ^ q if x & low else x for x in rows) if y], r + 1
    return r

def matrix_of(table, d):
    """Rows of the linear map given by its value table."""
    return [sum((table[1 << c] >> r & 1) << c for c in range(d)) for r in range(d)]

def slack_two_data(k, edges):
    """(t, D, U) if all slacks are <= 2 and all slack-two edges join t to t+2."""
    wide = [(u, v) if k[u] < k[v] else (v, u) for u, v in edges if abs(k[u] - k[v]) > 1]
    if not wide or any(k[v] - k[u] > 2 for u, v in wide) or len({k[u] for u, _ in wide}) > 1:
        return None
    return k[wide[0][0]], sorted({u for u, _ in wide}), sorted({v for _, v in wide})

def pq_kernel(d, low, high, table, nb):
    """Kernel of (z, y) -> (y + Pz, z + Qy); returns delta and, for every cell
    of D, whether (Pz)_l = 0 on the kernel."""
    cells = low + high
    pos = {l: d * a for a, l in enumerate(cells)}
    rows = []
    for l in cells:
        other = high if l in low else low
        block = [1 << (pos[l] + r) for r in range(d)]
        for m in other:
            if m in nb[l]:
                for r, row in enumerate(matrix_of(table[l, m], d)):
                    block[r] |= row << pos[m]
        rows += block
    total = d * len(cells)
    delta = total - rank2(rows)
    # y_l = (Pz)_l on the kernel; it vanishes iff adding y_l = 0 keeps the rank
    dead = {l: total - rank2(rows + [1 << (pos[l] + r) for r in range(d)]) == delta for l in low}
    return delta, dead

class Leapfrog:
    """x_i(s+1) = x_i(s-1) + F_{i,s}(x_i(s), u_i(s)) + sum_m L_{i,m} x_m(s)."""

    def __init__(self, rng, n, edges, d, words, horizon, table=None):
        self.n, self.nb, self.d, q = n, neighbours(n, edges), d, 1 << d
        self.words, self.table = words, table or {}
        for i in range(n):
            for m in self.nb[i]:
                if (i, m) not in self.table:
                    self.table[i, m] = random_invertible(rng, d)
        self.F = [[[[rng.below(q) for _ in range(words)] for _ in range(q)] for _ in range(horizon)] for _ in range(n)]
        self.R = [[rng.shuffled(range(words)) for _ in range(horizon)] for _ in range(n)]

    def step(self, t, w):
        out = []
        for i, (p, x, u) in enumerate(w):
            y = p ^ self.F[i][t][x][u]
            for m in self.nb[i]:
                y ^= self.table[i, m][w[m][1]]
            out.append((x, y, self.R[i][t][u]))
        return tuple(out)

    def histories(self, horizon):
        cells = list(product(range(1 << self.d), range(1 << self.d), range(self.words)))
        out = []
        for w in product(cells, repeat=self.n):
            hist = [w]
            for t in range(horizon):
                hist.append(self.step(t, hist[-1]))
            out.append(hist)
        return out

def random_invertible(rng, d):
    while True:
        cols, table = [rng.below(1 << d) for _ in range(d)], [0]
        for c in cols:
            table += [x ^ c for x in table]
        if len(set(table)) == 1 << d:
            return table

def slice_of(hist, k):
    return tuple(hist[t][i] for i, t in enumerate(k))

# (vertices, edges, d, number of inner words, horizon, number of random networks)
SMALL = ((2, [(0, 1)], 3, 1, 4, 3), (2, [(0, 1)], 2, 4, 4, 2), (3, [(0, 1), (1, 2)], 2, 1, 4, 3),
         (3, [(0, 1), (1, 2), (0, 2)], 2, 1, 4, 3), (4, [(0, 1), (1, 2), (2, 3)], 1, 2, 4, 2),
         (4, [(0, 1), (1, 2), (2, 3), (0, 3)], 1, 2, 3, 2), (4, list(combinations(range(4), 2)), 1, 1, 4, 3),
         (4, [(0, 1), (0, 2), (0, 3)], 1, 2, 3, 2), (5, [(0, 1), (1, 2), (2, 3), (3, 4)], 1, 1, 4, 2))

def section_fibres():
    rng, bad, tested, deltas = Rng(9), Counter(), 0, set()
    for n, edges, d, words, horizon, copies in SMALL:
        nb = neighbours(n, edges)
        for _ in range(copies):
            net = Leapfrog(rng, n, edges, d, words, horizon)
            hists = net.histories(horizon)
            for k in product(range(horizon + 1), repeat=n):
                if min(k) > 1:                          # only a later start of the same patterns
                    continue
                if slack_one(k, edges):
                    bad["slack one"] += len({slice_of(h, k) for h in hists}) != len(hists)
                    continue
                data = slack_two_data(k, edges)
                if data is None:
                    continue
                t, low, high = data
                delta, dead = pq_kernel(d, low, high, net.table, nb)
                fibre, nexts = Counter(), {}
                for h in hists:
                    y = slice_of(h, k)
                    fibre[y] += 1
                    nexts.setdefault(y, []).append(h[t + 1])
                tested += 1
                deltas.add(delta)
                bad["size"] += set(fibre.values()) != {1 << delta}
                for l in low:
                    function = all(len({s[l] for s in group}) == 1 for group in nexts.values())
                    bad["next"] += function != dead[l]
                    if len(high) == 1 or len(low) == 1:
                        injective = all(len({s[l] for s in group}) == len(group) for group in nexts.values())
                        bad["injective"] += not injective
    check("Theorem C(1): all fibres have 2^delta elements, %d slack-two vectors on 8 small graphs in 9 settings, all worlds" % tested,
          bad["size"], 0)
    check("values of delta that occurred", sorted(deltas), [0, 1, 2])
    check("Theorem C(2): next state of a lagging cell is a function of the slice iff (Pz)_l = 0 on the kernel",
          bad["next"], 0)
    check("Theorem C(2): at an exit it is injective on every fibre", bad["injective"], 0)
    check("slack-one slices of the same networks are bijections", bad["slack one"], 0)

# 6. Theorem C on the cube, with the gates of the book
def cube_fibre(inner, k, stored, top):
    """All worlds with the inner words inner[t][i] whose slice at k has the
    frames stored[i] = (p, n).  Unknown frames x_i(s), -1 <= s <= top, are
    found by using the rule in every direction and by branching over the 8
    values of a frame when nothing is forced.  Theorem C is not used."""
    frames, found = [[None] * (top + 2) for _ in range(8)], []

    def assign(x, todo):
        while todo:
            i, s, v = todo.pop()
            if x[i][s + 1] is not None:
                if x[i][s + 1] != v:
                    return False
                continue
            x[i][s + 1] = v
            for j, q in ((i, s - 1), (i, s), (i, s + 1), (i ^ 1, s), (i ^ 2, s), (i ^ 4, s)):
                if not 0 <= q < top or x[j][q + 1] is None:
                    continue
                acc, unknown = F3[x[j][q + 1]][inner[q][j]], []
                for c, z, a in ((j, q - 1, 0), (j, q + 1, 0), (j ^ 1, q, 1), (j ^ 2, q, 2), (j ^ 4, q, 4)):
                    y = x[c][z + 1]
                    if y is None:
                        unknown.append((c, z, a))
                    else:
                        acc ^= AXIS[a][y] if a else y
                if not unknown and acc:
                    return False
                if len(unknown) == 1:
                    c, z, a = unknown[0]
                    todo.append((c, z, AXIS_INV[a][acc] if a else acc))
        return True

    def search(x):
        best = None
        for j in range(8):
            for q in range(top):
                around = ((j, q), (j, q - 1), (j, q + 1), (j ^ 1, q), (j ^ 2, q), (j ^ 4, q))
                free = [(c, z) for c, z in around if x[c][z + 1] is None]
                if free and (best is None or len(free) < best[0]):
                    best = len(free), free[0]
        if best is None:
            found.append(tuple((x[i][0], x[i][1], inner[0][i]) for i in range(8)))
            return
        for v in range(8):
            y = [row[:] for row in x]
            if assign(y, [(best[1][0], best[1][1], v)]):
                search(y)

    if assign(frames, [(i, k[i] - 1 + z, stored[i][z]) for i in range(8) for z in (0, 1)]):
        search(frames)
    return found

def sample_slice(rng, k):
    top = max(k)
    controls = random_controls(rng, top)
    hist = cube_history(random_world(rng), controls)
    return controls, hist, [[h[2] for h in w] for w in hist], [list(hist[k[i]][i][:2]) for i in range(8)]

def star_vectors(axes, forward):
    """All exits at cell 0 with t = 2 and the overtaken axes given."""
    t, fixed = 2, {0: 4 if forward else 2}
    fixed.update({a: 2 if forward else 4 for a in axes})
    rest = [i for i in range(8) if i not in fixed]
    out = []
    for values in product(range(7), repeat=len(rest)):
        k = [fixed.get(i, 0) for i in range(8)]
        for i, v in zip(rest, values):
            k[i] = v
        if all(abs(k[u] - k[v]) <= 1 or (u == 0 and v in axes) for u, v in CUBE_EDGES):
            out.append(tuple(k))
    return t, out

AXES = {(1,): 3, (2,): 3, (4,): 1, (1, 2): 0, (1, 4): 0, (2, 4): 0, (1, 2, 4): 1}

def section_cube_fibres():
    table = {(i, i ^ a): AXIS[a] for i in range(8) for a in (1, 2, 4)}
    predicted = {axes: pq_kernel(3, list(axes), [0], table, CUBE_NB)[0] for axes in AXES}
    check("cube: delta = 3, 3, 1, 0, 0, 0, 1 for the overtaken axes X, Y, Z, XY, XZ, YZ, XYZ", predicted, AXES)
    rng, sizes, vectors, bad = Rng(42), {}, {}, 0
    for axes in AXES:
        for forward in (True, False):
            t, ks = star_vectors(axes, forward)
            vectors.setdefault(len(axes), set()).add(len(ks))
            lagging = axes if forward else (0,)
            for k in ks:
                controls, hist, inner, stored = sample_slice(rng, k)
                found = cube_fibre(inner, k, stored, max(k))
                sizes.setdefault(axes, set()).add(len(found))
                bad += hist[0] not in found
                ends = [cube_history(w, controls[:t + 1])[t + 1] for w in found]
                bad += any(len({e[l] for e in ends}) != len(found) for l in lagging)
    check("cube: numbers of exits at one cell with one, two, three overtaken neighbours", vectors,
          {1: {45}, 2: {29}, 3: {45}})
    check("cube, gates of the book: fibre sizes 8, 8, 2, 1, 1, 1, 2 at every exit, both directions",
          sizes, {axes: {1 << d} for axes, d in AXES.items()})
    check("cube: the next state of a lagging cell separates all worlds of a fibre", bad, 0)
    # one level with several centres: all vectors with ticks 0, 1, 2
    spectrum, samples = Counter(), []
    for k in product(range(3), repeat=8):
        data = slack_two_data(k, CUBE_EDGES)
        if data:
            delta = pq_kernel(3, data[1], data[2], table, CUBE_NB)[0]
            spectrum[delta] += 1
            if 0 < delta <= 6 or delta == 8 or rng.below(8) == 0 and delta == 0:
                samples.append((k, delta))
    check("cube, ticks 0, 1, 2: distribution of delta over the 5818 vectors with a slack-two edge",
          dict(spectrum),
          {0: 1776, 1: 1320, 2: 388, 3: 1472, 4: 376, 5: 64, 6: 352, 7: 16, 8: 2, 9: 48, 12: 4})
    wrong = tried = 0
    for z, (k, delta) in enumerate(samples):
        if z % 12 and delta != 8:
            continue
        _, _, inner, stored = sample_slice(rng, k)
        tried += 1
        wrong += len(cube_fibre(inner, k, stored, max(k))) != 1 << delta
    check("cube, ticks 0, 1, 2: fibre size 2^delta on %d sampled vectors" % tried, wrong, 0)

# 7. Theorem D: a lagging cell cannot decode from its closed neighbourhood
def section_locality():
    rng, tried, bad = Rng(6), 0, 0
    for axes in ((1, 2), (1, 4), (2, 4)):
        third = 7 - axes[0] - axes[1]
        for forward in (True, False):
            t, ks = star_vectors(axes, forward)
            for k in ks:
                for i in (axes if forward else (0,)):
                    other = axes[0] if i == axes[1] else axes[1]
                    w = other | third
                    slot = (0 if k[w] == t + 1 else 1) if forward else (0 if k[w] == t + 2 else 1)
                    for x in range(1, 8):
                        controls, hist, inner, stored = sample_slice(rng, k)
                        stored[w][slot] ^= x
                        found = cube_fibre(inner, k, stored, max(k))
                        tried += 1
                        if len(found) != 1:
                            bad += 1
                            continue
                        hist2 = cube_history(found[0], controls)
                        same = all(hist2[k[l]][l] == hist[k[l]][l] for l in (i, i ^ 1, i ^ 2, i ^ 4))
                        bad += not same or hist2[t + 1][i] == hist[t + 1][i]
    check("Theorem D, cube, two overtaken neighbours: %d flips far from a lagging cell, at all exits, "
          "change its next state" % tried, bad, 0)
    # criteria (a), (b), (c) on small networks
    graphs = [(3, [(0, 1), (1, 2)], 2), (4, [(0, 1), (1, 2), (2, 3)], 1), (5, [(0, 1), (1, 2), (2, 3), (3, 4)], 1),
              (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)], 1), (5, [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4)], 1)]
    used, bad = Counter(), 0
    for n, edges, d in graphs:
        nb = neighbours(n, edges)
        for _ in range(3):
            net = Leapfrog(rng, n, edges, d, 1, 4)
            hists = net.histories(4)
            for k in product(range(5), repeat=n):
                data = slack_two_data(k, edges)
                if data is None or min(k) > 1 or min(len(data[1]), len(data[2])) > 1 or max(k) > 4:
                    continue
                t, low, high = data
                if pq_kernel(d, low, high, net.table, nb)[0]:
                    continue
                world = {slice_of(h, k): h for h in hists}
                for kind, i, w, slot, xs in local_flips(net, k, t, low, high, nb):
                    used[kind] += 1
                    for h in hists[::37]:
                        y = slice_of(h, k)
                        for x in xs:
                            cell = list(y[w])
                            cell[slot] ^= x
                            h2 = world[y[:w] + (tuple(cell),) + y[w + 1:]]
                            bad += h2[t + 1][i] == h[t + 1][i]
    check("Theorem D on 5 small graphs: every flip allowed by (a), (b), (c) changes the next state", bad, 0)
    check("each of the criteria (a), (b), (c) was used", all(used[c] > 20 for c in "abc"), True)

def local_flips(net, k, t, low, high, nb):
    """(criterion, lagging cell, changed cell, slot, admissible changes)."""
    out, q = [], range(1, 1 << net.d)
    for forward in (True, False):
        centre, group = (high, low) if forward else (low, high)
        if len(centre) > 1:
            continue
        j, first = centre[0], t if forward else t + 1
        for i in low:
            for w in range(net.n):
                if w == i or w in nb[i]:
                    continue
                if forward and w in low and all(k[m] >= t for m in nb[w]):
                    out.append(("a", i, w, 0, q))
                if w not in nb[j] + [j] and k[w] in (first, first + 1):
                    xs = [x for x in q if carried(net, j, group, w, nb, x)]
                    if xs:
                        out.append(("b" if forward else "c", i, w, int(k[w] == first), xs))
    return out

def carried(net, j, group, w, nb, x):
    y = 0
    for l in group:
        if w in nb[l]:
            y ^= net.table[j, l][net.table[l, w][x]]
    return y

# 8. Couplings without loss, slack three, Proposition F
def section_examples():
    rng = Rng(8)
    omega = [(x << 1 ^ (11 if x & 4 else 0)) & 15 for x in range(8)]       # times w in F_2[w]/(w^3+w+1)
    net = Leapfrog(rng, 2, [(0, 1)], 3, 1, 5, {(0, 1): list(range(8)), (1, 0): omega})
    hists = net.histories(5)
    sizes = {len({slice_of(h, k) for h in hists}) for k in product(range(6), repeat=2) if abs(k[0] - k[1]) == 2}
    check("K2 with couplings 1 and multiplication by a generator of F_8: all slack-two slices are bijections",
          sizes, {4096})
    # slack three on K2 with mutually inverse couplings, gates of the book
    bad, seen = 0, Counter()
    for _ in range(6):
        net = Leapfrog(rng, 2, [(0, 1)], 3, 1, 3, {(0, 1): AXIS[1], (1, 0): AXIS[1]})
        words = [[rng.below(64) for _ in range(3)] for _ in range(2)]
        net.F = [[[[F3[n][words[i][t]]] for n in range(8)] for t in range(3)] for i in range(2)]
        fibre = Counter(slice_of(h, (0, 3)) for h in net.histories(3))
        gate = [[net.F[i][t][x][0] for x in range(8)] for i, t in ((0, 1), (1, 1))]
        # the fibre of a world with free frames y, z has |F_0^-1(F_0(y))| * |F_1^-1(F_1(z))| elements
        sizes = Counter(gate[0].count(gate[0][y]) * gate[1].count(gate[1][z]) for y, z in product(range(8), repeat=2))
        got = Counter()
        for size in fibre.values():
            got[size] += size
        bad += got != Counter({s: 64 * c for s, c in sizes.items()})
        seen.update(fibre.values())
    check("K2, ticks t and t+3, sigma_XY both ways: fibre sizes are products of the fibre sizes of two gates", bad, 0)
    check("so fibres of different sizes occur in one slice map", len(seen) > 1, True)
    net = Leapfrog(rng, 3, [(0, 1), (1, 2)], 2, 1, 4, {e: [0, 1, 2, 3] for e in ((0, 1), (1, 0), (1, 2), (2, 1))})
    seen = set(Counter(slice_of(h, (0, 2, 4)) for h in net.histories(4)).values())
    check("path of 3 cells, ticks 0, 2, 4: fibres of different sizes occur, so one level is needed in Theorem C",
          len(seen) > 1, True)
    k, sizes = (3, 0, 1, 1, 1, 1, 1, 1), set()
    for _ in range(60):
        _, _, inner, stored = sample_slice(rng, k)
        sizes.add(len(cube_fibre(inner, k, stored, 3)))
    check("cube, k = (3,0,1,1,1,1,1,1): fibre sizes that are not powers of two occur", bool(sizes & {3, 5, 6, 12}), True)

def section_counter_size():
    """All enabling rules on K2 that see the two counters modulo m."""
    counts = []
    for m in (2, 3):
        good = live = 0
        for code in range(4 ** (m * m)):
            seen, stack, ok = {(0, 0)}, [(0, 0)], True             # (k_u - k_v, k_v mod m)
            while stack and ok:
                diff, v = stack.pop()
                on = code >> 2 * ((v + diff) % m * m + v) & 3
                ok = on != 0
                for new in ([(diff + 1, v)] if on & 1 else []) + ([(diff - 1, (v + 1) % m)] if on & 2 else []):
                    if abs(new[0]) > 1:
                        ok = False
                    elif new not in seen:
                        seen.add(new)
                        stack.append(new)
            live += ok
            good += ok and {diff for diff, _ in seen} == {-1, 0, 1}
        counts.append((live, good))
    check("Proposition F: rules on K2 that are safe and live, and those that also reach both orders, for m = 2, 3",
          counts, [(2, 0), (729, 601)])

for section in (section_cell, section_small_graphs, section_cube_runs, section_cube_vectors, section_reverse,
                section_waiting, section_scattered_reads, section_fibres, section_cube_fibres, section_locality,
                section_examples, section_counter_size):
    section()

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
