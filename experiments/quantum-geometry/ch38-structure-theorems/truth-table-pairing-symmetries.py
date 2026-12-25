"""Finite replay for truth-table-pairing-symmetries.md.

X is a finite set of rows, A = Z/q, and a table is a map f: X -> A.  A permutation g of X acts by
(gf)(gx) = f(x), and c(f) = f + 1.  A pairing for a group G of permutations of X is a bijection
Phi from the tables to Y x A, where G acts on the set Y, such that Phi(f) = (y, t) implies
Phi(gf) = (gy, t) and Phi(cf) = (y, t + 1).  G is admissible if a pairing exists.

  Part 1  Theorems 1, 2 and 6, Proposition 3: all subgroups of Sym(k)
  Part 2  Theorem 2: layer condition, affine bijections
  Part 3  Theorem 4: multiplicative and NAND-preserving maps
  Part 4  Theorem 5: gaps between the levels, affine groups
  Part 5  Theorem 7: largest admissible groups
  Part 6  Theorem 6: all pairings of small tables
  Part 7  Theorem 8: general linear groups
  Part 8  Corollaries 9 and 10: two-input gates and the chart of section 38.51
  Part 9  Proposition 11: no condition on output negation

A table f is stored as the number sum f(x) q^x.  Whether a map t with t(gf) = t(f) and
t(cf) = t(f) + 1 exists is decided directly on the set of all tables: a value is chosen once in
every component and propagated, and every equation is then tested.  Standard library only, no
input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/truth-table-pairing-symmetries.py
"""

import itertools
import math
import sys
from collections import Counter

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


# ---------------------------------------------------------------------------
# Permutations and permutation groups
# ---------------------------------------------------------------------------

def compose(a, b):
    """first b, then a"""
    return tuple([a[x] for x in b])


def cycle_lengths(p):
    seen, out = [False] * len(p), []
    for x in range(len(p)):
        n = 0
        while not seen[x]:
            seen[x] = True
            x = p[x]
            n += 1
        if n:
            out.append(n)
    return sorted(out)


def order(p):
    return math.lcm(*cycle_lengths(p))


def primes_of(q):
    return [p for p in range(2, q + 1) if q % p == 0 and all(p % r for r in range(2, p))]


def p_part(n, p):
    r = 1
    while n % p == 0:
        n //= p
        r *= p
    return r


def orbits(gens, k):
    seen, out = [False] * k, []
    for x in range(k):
        if not seen[x]:
            seen[x] = True
            orb = [x]
            for y in orb:
                for g in gens:
                    if not seen[g[y]]:
                        seen[g[y]] = True
                        orb.append(g[y])
            out.append(orb)
    return out


def generated(gens, k, limit=None):
    one = tuple(range(k))
    seen, todo = {one}, [one]
    for a in todo:
        for g in gens:
            b = compose(g, a)
            if b not in seen:
                seen.add(b)
                todo.append(b)
                if limit and len(todo) > limit:
                    return todo
    return todo


def has_fixed_point(p):
    return any(p[x] == x for x in range(len(p)))


class Group:
    """A permutation group given by all its elements, with all its subgroups.

    A subgroup is an integer whose bit i says whether element number i belongs to it.  Starting from
    the trivial group, generators of cyclic groups of prime power order are added one at a time, so
    every subgroup is reached.  classes = [(mask, generators, number of conjugates)]."""

    def __init__(self, elements):
        self.elements = sorted(elements)
        self.k = len(self.elements[0])
        self.index = {g: i for i, g in enumerate(self.elements)}
        n = len(self.elements)
        self.table = [[self.index[compose(a, b)] for b in self.elements] for a in self.elements]
        self.one = self.index[tuple(range(self.k))]
        self.inverse = [row.index(self.one) for row in self.table]
        self.order = [order(g) for g in self.elements]
        self.cycles = [cycle_lengths(g) for g in self.elements]
        # conj[x][h] = x h x^-1
        self.conj = [[self.table[self.table[x][h]][self.inverse[x]] for h in range(n)]
                     for x in range(n)]
        cyclic = {}
        for g in range(n):
            if len(primes_of(self.order[g])) == 1:
                m, h = 0, g
                while h != self.one:
                    m |= 1 << h
                    h = self.table[h][g]
                cyclic.setdefault(m, g)
        cyclic = list(cyclic.values())
        self.subgroups = set()
        self.classes = []
        self._add([])
        for mask, gens, _ in self.classes:
            for g in cyclic:
                if not mask >> g & 1:
                    self._add(gens + [g])

    def _add(self, gens):
        seen, todo = 1 << self.one, [self.one]
        rows = [self.table[g] for g in gens]
        for a in todo:
            for row in rows:
                b = row[a]
                if not seen >> b & 1:
                    seen |= 1 << b
                    todo.append(b)
        if seen in self.subgroups:
            return
        conjugates = set()
        for row in self.conj:
            m = 0
            for h in todo:
                m |= 1 << row[h]
            conjugates.add(m)
        self.subgroups |= conjugates
        self.classes.append((seen, gens, len(conjugates)))

    def members(self, mask):
        return [i for i in range(len(self.elements)) if mask >> i & 1]

    def perms(self, indices):
        return [self.elements[i] for i in indices]


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def tables(k, q):
    """list of all tables as tuples, position = number of the table"""
    return [tuple(reversed(f)) for f in itertools.product(range(q), repeat=k)]


def action(g, tab, q):
    """number of f -> number of gf"""
    w = [q ** y for y in g]
    return [sum([v * z for v, z in zip(f, w)]) for f in tab]


def shift(a, tab, q):
    w = [q ** x for x in range(len(tab[0]))]
    return [sum([(v + a) % q * z for v, z in zip(f, w)]) for f in tab]


def solve_t(maps, plus, q):
    """Decide whether t exists with t(m[f]) = t(f) and t(plus[f]) = t(f)+1.

    Returns (exists, number of components, one such t with value 0 on the first table of each)."""
    n = len(plus)
    t, comps = [None] * n, 0
    for s in range(n):
        if t[s] is None:
            comps += 1
            t[s] = 0
            todo = [s]
            for f in todo:
                for m in maps:
                    if t[m[f]] is None:
                        t[m[f]] = t[f]
                        todo.append(m[f])
                if t[plus[f]] is None:
                    t[plus[f]] = (t[f] + 1) % q
                    todo.append(plus[f])
    good = all(t[m[f]] == t[f] for m in maps for f in range(n)) \
        and all(t[plus[f]] == (t[f] + 1) % q for f in range(n))
    return good, comps, t


def is_pairing(phi, maps, y_maps, plus, q):
    """phi: list of pairs (y, t) for all tables, literally the definition"""
    n = len(plus)
    if len(set(phi)) != n:
        return False
    for f in range(n):
        y, t = phi[f]
        if phi[plus[f]] != (y, (t + 1) % q):
            return False
        for m, ym in zip(maps, y_maps):
            if phi[m[f]] != (ym[y], t):
                return False
    return True


# ---------------------------------------------------------------------------
# Part 1  all subgroups of Sym(k)
# ---------------------------------------------------------------------------

SYM = {k: Group(list(itertools.permutations(range(k)))) for k in range(1, 7)}
check("number of subgroups of Sym(k), k = 1..6", [len(SYM[k].subgroups) for k in range(1, 7)],
      [1, 2, 6, 30, 156, 1455])

RANGE = {1: (2, 3, 4, 5, 6), 2: (2, 3, 4, 5, 6), 3: (2, 3, 4, 5, 6), 4: (2, 3, 4, 5, 6),
         5: (2, 3, 4, 5, 6), 6: (2, 3, 4)}
admissible = {}          # (k, q) -> list of (generators, members, class length) of admissible classes
gap = {}                 # (k, q) -> admissible classes that violate the orbit criterion
bad = Counter()
for k, qs in RANGE.items():
    S = SYM[k]
    for q in qs:
        tab = tables(k, q)
        n = len(tab)
        plus = shift(1, tab, q)
        shifts = [shift(a, tab, q) for a in range(1, q)]
        const = [f[0] for f in tab]
        ps = primes_of(q)
        admissible[k, q], gap[k, q] = [], []
        for mask, gens, size in S.classes:
            H = S.members(mask)
            maps = [action(g, tab, q) for g in S.perms(gens)]
            exists, comps, t = solve_t(maps, plus, q)
            # condition (3): gf = f + a only for a = 0
            label = [0] * n
            orbs = orbits(maps, n)
            for i, o in enumerate(orbs):
                for f in o:
                    label[f] = i
            three = all(label[s[f]] != label[f] for s in shifts for f in range(n))
            four = all(math.gcd(q, *S.cycles[i]) == 1 for i in H)
            five = all(1 in S.cycles[i] for i in H for p in ps if p_part(S.order[i], p) == S.order[i])
            bad["criterion"] += not (exists == three == four == five)
            # Burnside: number of components = N and number of orbits = qN
            total = sum(q ** len(S.cycles[i]) for i in H)
            bad["burnside"] += len(orbs) * len(H) != total
            if exists:
                bad["count"] += total != q * len(H) * comps
                # the pairing Phi(f) = (f - t(f), t(f)) with Y = {f : t(f) = 0}
                y = [([f] + [None] * (q - 1)) for f in range(n)]
                for a, s in enumerate(shifts, 1):
                    for f in range(n):
                        y[f][a] = s[f]
                phi = [(y[f][-t[f] % q], t[f]) for f in range(n)]
                bad["pairing"] += not is_pairing(phi, maps, maps, plus, q) \
                    or len({p[0] for p in phi}) * q != n
                admissible[k, q].append((gens, H, size))
            if q == 2:
                stable = sum(1 for o in orbs if label[plus[o[0]]] == label[o[0]])
                formula = sum(2 ** len(S.cycles[i]) for i in H if all(c % 2 == 0 for c in S.cycles[i]))
                bad["stable"] += stable * len(H) != formula or exists != (stable == 0)
            # Theorem 2: orbit sizes, Sylow subgroup, invariant functional, invariant vector
            row_orbits = orbits(S.perms(gens), k)
            by_orbits = math.gcd(q, *[len(o) for o in row_orbits]) == 1
            invariant = [f for f in range(n) if all(m[f] == f for m in maps)]
            # the functional f -> sum l(x) f(x) is invariant iff the table l is; its value at 1 is sum l
            by_functional = any(sum(tab[l]) % q == 1 for l in invariant)
            bad["additive"] += by_orbits != by_functional
            bad["order"] += by_orbits and not exists
            if exists and not by_orbits:
                gap[k, q].append((len(H), sorted(len(o) for o in row_orbits), size))

cases = "all subgroups of Sym(k), k <= 5 with q = 2..6, k = 6 with q = 2,3,4"
check("Theorem 1: exhaustive search for t agrees with conditions (3), (4), (5); " + cases,
      bad["criterion"], 0)
check("Theorem 1: Phi(f) = (f - t(f), t(f)) satisfies the definition for every admissible group in this range",
      bad["pairing"], 0)
check("Theorem 6(a): number of components of the search is N = sum q^cycles / (q|G|), same range",
      (bad["burnside"], bad["count"]), (0, 0))
check("Proposition 3(a): number of orbits stable under output negation, against the formula, q = 2, k <= 6",
      bad["stable"], 0)
check("Theorem 2: an invariant linear t with t(1) = 1 exists iff gcd(q, orbit sizes) = 1, same range",
      bad["additive"], 0)
check("Theorem 2 implies Theorem 1: gcd(q, orbit sizes) = 1 makes the group admissible, same range",
      bad["order"], 0)
count = {key: sum(size for _, _, size in v) for key, v in admissible.items()}
check("q = 2: number of admissible subgroups of Sym(k), k = 1..6",
      [count[k, 2] for k in range(1, 7)], [1, 1, 6, 15, 156, 747])
check("q = 3: number of admissible subgroups of Sym(k), k = 1..6",
      [count[k, 3] for k in range(1, 7)], [1, 2, 4, 30, 156, 1046])
check("gcd(q, k) = 1: every subgroup of Sym(k) is admissible, same range",
      [key for key in count if math.gcd(*key) == 1 and count[key] != len(SYM[key[0]].subgroups)], [])

# Sylow form of Theorem 2, condition (5)
wrong = 0
for k in range(1, 7):
    S = SYM[k]
    for p in (2, 3, 5):
        stab = [sum(1 << i for i, g in enumerate(S.elements) if g[x] == x) for x in range(k)]
        for mask, gens, size in S.classes:
            H = S.members(mask)
            syl = p_part(len(H), p)
            # some subgroup of H of order syl fixes a point iff p does not divide [H : H_x] for some x
            fixes = any(p_part(bin(mask & s).count("1"), p) == syl for s in stab)
            sizes = [len(o) for o in orbits(S.perms(gens), k)]
            wrong += fixes != any(s % p for s in sizes)
check("Theorem 2: a point stabiliser contains a Sylow p-subgroup iff some orbit size is prime to p; "
      "all subgroups of Sym(k), k <= 6, p = 2,3,5", wrong, 0)

# monotone t for q = 2
wrong, built = 0, 0
for k in range(1, 7):
    N = 2 ** k
    tab = tables(k, 2)
    for gens, H, size in admissible[k, 2]:
        maps = [action(g, tab, 2) for g in SYM[k].perms(H)]
        family = [False] * N
        while True:
            missing = [s for s in range(N) if not family[s] and not family[N - 1 - s]
                       and 2 * bin(s).count("1") >= k]
            if not missing:
                break
            for s in {m[missing[0]] for m in maps}:
                for r in range(N):
                    if r & s == s:
                        family[r] = True
        ok = all(family[s] != family[N - 1 - s] for s in range(N))
        ok &= all(family[s | 1 << x] for s in range(N) if family[s] for x in range(k))
        ok &= all(family[m[s]] == family[s] for m in maps for s in range(N))
        wrong += not ok
        built += 1
check("Theorem 1: the greedy construction of a monotone t succeeds for every class of admissible "
      "subgroups of Sym(k), k = 1..6; (failures, classes)", (wrong, built),
      (0, 57))
for n in (1, 2, 3):
    N = 2 ** n
    tab = tables(N, 2)
    maps = [action(tuple(x ^ 1 << i for x in range(N)), tab, 2) for i in range(n)]
    lab = {}
    for i, o in enumerate(orbits(maps, 2 ** N)):
        for f in o:
            lab[f] = i
    stable = {lab[f] for f in range(2 ** N) if lab[f] == lab[2 ** N - 1 - f]}
    check("Proposition 3(a): all input negations, n = %d: number of classes of gates stable under output negation" % n,
          (len(stable), (N - 1) * 2 ** (N // 2 - n)), ({1: 1, 2: 3, 3: 14}[n],) * 2)

# ---------------------------------------------------------------------------
# Part 2  affine bijections
# ---------------------------------------------------------------------------

for k, q in ((1, 2), (1, 3), (1, 4), (1, 6), (2, 2), (2, 3), (2, 4), (3, 2)):
    tab = tables(k, q)
    number = {f: i for i, f in enumerate(tab)}
    n = len(tab)
    linear = []
    for cols in itertools.product(range(n), repeat=k):
        image = []
        for v in tab:
            image.append(number[tuple(sum(v[j] * tab[cols[j]][x] for j in range(k)) % q
                                      for x in range(k))])
        if len(set(image)) == n:
            linear.append(image)
    plus = shift(1, tab, q)
    # Y + A isomorphic to A^k implies Y isomorphic to A^(k-1), so Y = A^(k-1) loses nothing;
    # the last coordinate is the A-coordinate
    layer = n // q
    results = []
    for mask, gens, size in SYM[k].classes:
        maps = [action(g, tab, q) for g in SYM[k].perms(gens)]
        some_layer, some_pairing = False, False
        for lin in linear:
            for e0 in range(n):
                add = [number[tuple((a + b) % q for a, b in zip(f, tab[e0]))] for f in tab]
                e = [add[v] for v in lin]
                inv = [0] * n
                for i, v in enumerate(e):
                    inv[v] = i
                good = all(inv[m[e[y + layer * s]]] == inv[m[e[y]]] % layer + layer * s
                           for m in maps for s in range(q) for y in range(layer))
                if good:
                    some_layer = True
                    if all(inv[plus[e[i]]] == (i + layer) % n for i in range(n)):
                        some_pairing = True
                        break
            if some_pairing:
                break
        by_orbits = math.gcd(q, *[len(o) for o in orbits(SYM[k].perms(gens), k)]) == 1
        results.append(some_layer == some_pairing == by_orbits)
    check("Theorem 2, conditions (1), (2), (4): all affine bijections for |X| = %d, q = %d (%d linear ones)"
          % (k, q, len(linear)), all(results), True)

# ---------------------------------------------------------------------------
# Part 3  multiplicative maps
# ---------------------------------------------------------------------------

for k, q in ((1, 2), (1, 3), (1, 4), (1, 6), (2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (3, 2), (3, 3), (4, 2)):
    tab = tables(k, q)
    n = len(tab)
    w = [q ** x for x in range(k)]
    number = {f: i for i, f in enumerate(tab)}
    # a shift-compatible t is given by its values on the tables with f(0) = 0
    base = [f for f in range(n) if tab[f][0] == 0]
    position = {f: i for i, f in enumerate(base)}
    where = [(position[number[tuple((v - f[0]) % q for v in f)]], f[0]) for f in tab]
    products = [(a, b, number[tuple(u * v % q for u, v in zip(tab[a], tab[b]))])
                for a in range(n) for b in range(a, n)]
    products.sort(key=lambda z: where[z[0]][0] + where[z[1]][0] + where[z[2]][0])
    found = []
    for values in itertools.product(range(q), repeat=len(base)):
        t = [(values[i] + a) % q for i, a in where]
        if all(t[c] == t[a] * t[b] % q for a, b, c in products):
            found.append(tuple(t))
    factors = [p_part(q, p) for p in primes_of(q)]
    expected = set()
    for points in itertools.product(range(k), repeat=len(factors)):
        expected.add(tuple(next(v for v in range(q) if all(v % m == f[x] % m
                                                           for m, x in zip(factors, points)))
                           for f in tab))
    check("Theorem 4(a): all %d^%d shift-compatible t, |X| = %d, q = %d: the multiplicative ones are the "
          "|X|^%d choices of a point per prime of q" % (q, len(base), k, q, len(factors)),
          (set(found) == expected, len(found)), (True, k ** len(factors)))

nand = [[15 - (a & b) for b in range(16)] for a in range(16)]
found = []
for bits in range(2 ** 16):
    for a in range(16):
        u = bits >> a & 1
        if any(bits >> nand[a][b] & 1 != 1 - (u & bits >> b) for b in range(a, 16)):
            break
    else:
        found.append(bits)
evaluations = [sum(1 << f for f in range(16) if f >> x & 1) for x in range(4)]
check("Theorem 4(b): among all 65536 maps from two-input gates to a bit exactly the 4 evaluations preserve NAND",
      sorted(found), sorted(evaluations))
S = SYM[4]
tab4 = tables(4, 2)
wrong = 0
for mask in S.subgroups:
    G = S.perms(S.members(mask))
    maps = [action(g, tab4, 2) for g in G]
    inv = [x for x in range(4) if all(evaluations[x] >> m[f] & 1 == f >> x & 1 for m in maps for f in range(16))]
    wrong += inv != [x for x in range(4) if all(g[x] == x for g in G)]
check("Theorem 4(b): evaluation at x is G-invariant iff G fixes x; all 30 subgroups of Sym(4)", wrong, 0)

# ---------------------------------------------------------------------------
# Part 4  gaps between the levels
# ---------------------------------------------------------------------------

check("Theorem 5(a): q a power of a prime p, |X| < p(p+1): every admissible group has an orbit of size prime to p; "
      "same range as Theorem 1",
      [key for key, v in gap.items() if v and len(primes_of(key[1])) == 1
       and key[0] < primes_of(key[1])[0] * (primes_of(key[1])[0] + 1)], [])
check("|X| = 6, q = 2: admissible groups without an orbit of odd size, (order, orbit sizes, number of conjugates)",
      sorted(gap[6, 2]), [(4, [2, 2, 2], 15), (12, [6], 15), (60, [6], 6)])

for p in (2, 3, 5):
    lines = [(1, m) for m in range(p)] + [(0, 1)]
    points = []
    for i, (u, v) in enumerate(lines):
        for a in range(p):
            for b in range(p):
                coset = (i, frozenset(((a + s * u) % p, (b + s * v) % p) for s in range(p)))
                if coset not in points:
                    points.append(coset)
    where = {c: i for i, c in enumerate(points)}
    G = [tuple(where[i, frozenset(((x + a) % p, (y + b) % p) for x, y in s)] for i, s in points)
         for a in range(p) for b in range(p)]
    check("Theorem 5(a): C_%d x C_%d on %d points: faithful, every element fixes a point, no common fixed point"
          % (p, p, p * (p + 1)),
          (len(points), len(set(G)), all(map(has_fixed_point, G)),
           any(all(g[x] == x for g in G) for x in range(len(points)))),
          (p * (p + 1), p * p, True, False))

wrong, tested = 0, 0
for k in (3, 4, 5, 6):
    S = SYM[k]
    for mask, gens, size in S.classes:
        H = S.members(mask)
        below = [m for m in S.subgroups if m & mask == m]
        for p in primes_of(len(H)):
            syl = p_part(len(H), p)
            # the union of all H/K with p | [H:K] is the largest H-set (up to repetition) in which a
            # Sylow p-subgroup fixes no point; h fixes a point of H/K iff h has a conjugate in K
            covered = 0
            for m in below:
                if p_part(bin(m).count("1"), p) != syl:
                    covered |= m
            p_elements = sum(1 << i for i in H if p_part(S.order[i], p) == S.order[i])
            implication = covered & p_elements != p_elements
            cyclic = any(S.order[i] == syl for i in H)
            wrong += implication != cyclic
            tested += 1
check("Theorem 5(b): the implication holds for all H-sets iff the Sylow p-subgroups of H are cyclic; "
      "all classes of subgroups H of Sym(k), k = 3..6; (failures, pairs H,p)", (wrong, tested), (0, 141))


def vectors(p, n):
    return list(itertools.product(range(p), repeat=n))


def affine(M, b, p):
    """permutation of F_p^n, x -> Mx + b"""
    n = len(M)
    V = vectors(p, n)
    pos = {v: i for i, v in enumerate(V)}
    return tuple([pos[tuple([(sum([r * x for r, x in zip(row, v)]) + b[i]) % p for i, row in enumerate(M)])]
                  for v in V])


def general_linear(p, n):
    zero = (0,) * n
    out = []
    for entries in itertools.product(range(p), repeat=n * n):
        M = [entries[i * n:(i + 1) * n] for i in range(n)]
        g = affine(M, zero, p)
        if len(set(g)) == p ** n:
            out.append(M)
    return out


def unitriangular(p, n):
    slots = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = []
    for values in itertools.product(range(p), repeat=len(slots)):
        M = [[int(i == j) for j in range(n)] for i in range(n)]
        for (i, j), v in zip(slots, values):
            M[i][j] = v
        out.append(M)
    return out


def affine_survey(group, p):
    """(number of subgroups, number with a fixed row for every p-element, exceptions, largest order)"""
    total, good, exceptions, largest = 0, 0, 0, 0
    for mask, gens, size in group.classes:
        H = group.members(mask)
        total += size
        if all(1 in group.cycles[i] for i in H if p_part(group.order[i], p) == group.order[i]):
            good += size
            largest = max(largest, len(H))
            G = group.perms(gens)
            exceptions += not any(all(g[x] == x for g in G) for x in range(group.k))
    return total, good, exceptions, largest


for p, n, kind, expected in ((2, 1, "all", (2, 1, 0, 1)), (3, 1, "all", (6, 4, 0, 2)),
                             (5, 1, "all", (14, 11, 0, 4)), (7, 1, "all", (26, 22, 0, 6)),
                             (3, 2, "all", (646, 367, 0, 48)), (5, 2, "Sylow", (39, 6, 0)), (2, 3, "Sylow", (225, 25, 0))):
    matrices = general_linear(p, n) if kind == "all" else unitriangular(p, n)
    group = Group([affine(M, b, p) for M in matrices for b in vectors(p, n)])
    result = affine_survey(group, p)
    if kind == "all":
        check("Theorems 5(c), 7(b): all subgroups of AGL_%d(%d): (number, admissible for q = %d, admissible without "
              "fixed row, largest admissible order)" % (n, p, p), result, expected)
    else:
        check("Theorem 5(c): all subgroups of a Sylow %d-subgroup of AGL_%d(%d), order %d: (number, those whose "
              "elements all fix a row, exceptions)" % (p, n, p, len(group.elements)), result[:3], expected)

V = vectors(2, 4)
pos = {v: i for i, v in enumerate(V)}
a = tuple(pos[u1, u2, w1 ^ u1, w2 ^ u2] for u1, u2, w1, w2 in V)
b = tuple(pos[u1, u2, w1 ^ u2 ^ 1, w2] for u1, u2, w1, w2 in V)
G = generated([a, b], 16)
check("Theorem 5(c), p = 2, n = 4: the group {1,a,b,ab} has 4 elements, each fixes a row, none is fixed by all",
      (len(G), [sum(g[x] == x for x in range(16)) for g in (a, b, compose(a, b))],
       any(a[x] == x == b[x] for x in range(16))), (4, [4, 8, 4], False))


def table_map(g):
    """action of a permutation g of 16 rows on all 65536 gates with four inputs, two bytes at a time"""
    low = [sum(1 << g[x] for x in range(8) if f >> x & 1) for f in range(256)]
    high = [sum(1 << g[x + 8] for x in range(8) if f >> x & 1) for f in range(256)]
    return [u | v for v in high for u in low]


maps = [table_map(a), table_map(b)]
plus = [65535 - f for f in range(65536)]
exists, comps, t = solve_t(maps, plus, 2)
phi = [(65535 - f if t[f] else f, t[f]) for f in range(65536)]
check("Theorem 5(c): for this group a pairing of all 65536 gates exists and satisfies the definition",
      (exists, is_pairing(phi, maps, maps, plus, 2)), (True, True))
check("Theorem 5(c): all orbits of this group on the 16 rows have even size, so no pairing preserves XOR",
      {len(o) % 2 for o in orbits([a, b], 16)}, {0})
for p in (3, 5, 7):
    V = vectors(p, 3)
    pos = {v: i for i, v in enumerate(V)}
    z = tuple(pos[(x + w) % p, y, w] for x, y, w in V)
    m = tuple(pos[(x + y) % p, (y + w + 1) % p, w] for x, y, w in V)
    G = generated([z, m], p ** 3)
    check("Theorem 5(c), p = %d, n = 3: <z,m> has %d elements, each fixes a row, none is fixed by all" % (p, p * p),
          (len(G), all(map(has_fixed_point, G)), any(z[x] == x == m[x] for x in range(p ** 3))),
          (p * p, True, False))

# ---------------------------------------------------------------------------
# Part 5  largest admissible groups
# ---------------------------------------------------------------------------

largest = {}
for (k, q), found in admissible.items():
    if any(k % p == 0 for p in primes_of(q)):
        top = max(len(H) for _, H, _ in found)
        kinds = [(sum(len(o) == 1 for o in orbits(SYM[k].perms(gens), k)) >= 1, size)
                 for gens, H, size in found if len(H) == top]
        largest[k, q] = (top == math.factorial(k - 1), all(fixed for fixed, _ in kinds),
                         sum(size for _, size in kinds) == (k if k > 2 else 1))
check("Theorem 7(a): a prime of q divides k: the largest admissible subgroups of Sym(k) have order (k-1)! and are "
      "the point stabilisers; k <= 6", {key for key, v in largest.items() if v != (True, True, True)}, set())
check("cases (k,q) covered by the last check", sorted(largest),
      [(2, 2), (2, 4), (2, 6), (3, 3), (3, 6), (4, 2), (4, 4), (4, 6), (5, 5), (6, 2), (6, 3), (6, 4)])


def complements(p, n):
    """all subgroups of AGL_n(p) that map bijectively to GL_n(p), as sets of permutations"""
    GL = general_linear(p, n)
    zero = (0,) * n
    size = p ** n
    perms = {affine(M, zero, p): M for M in GL}
    items = sorted(perms)
    pair = next((g, h) for g in items for h in items if len(generated([g, h], size)) == len(GL))
    V = vectors(p, n)
    out = set()
    for s in V:
        for t in V:
            G = generated([affine(perms[pair[0]], s, p), affine(perms[pair[1]], t, p)], size, len(GL))
            if len(G) == len(GL):
                out.add(frozenset(G))
    return out


for p, n, expected in ((2, 2, (4, 4, 4)), (3, 2, (9, 9, 9)), (2, 3, (16, 8, 8))):
    comp = complements(p, n)
    fixed = [G for G in comp if any(all(g[x] == x for g in G) for x in range(p ** n))]
    adm = [G for G in comp if all(has_fixed_point(g) for g in G if p_part(order(g), p) == order(g))]
    check("Theorem 7(b): subgroups of AGL_%d(%d) that map bijectively to GL_%d(%d): (all, admissible, fixing a row), "
          "and the last two sets agree" % (n, p, n, p),
          (len(comp), len(adm), len(fixed), set(adm) == set(fixed)), expected + (True,))

# ---------------------------------------------------------------------------
# Part 6  counting all pairings
# ---------------------------------------------------------------------------

for k, q in ((1, 2), (1, 3), (1, 4), (2, 2), (2, 3), (3, 2)):
    tab = tables(k, q)
    n = len(tab)
    plus = shift(1, tab, q)
    results = []
    for mask, gens, size in SYM[k].classes:
        H = SYM[k].members(mask)
        maps = [action(g, tab, q) for g in SYM[k].perms(gens)]
        # Y = tables modulo constants, as a G-set
        cls = orbits([plus], n)
        lab = [0] * n
        for i, o in enumerate(cls):
            for f in o:
                lab[f] = i
        y_maps = [[lab[m[o[0]]] for o in cls] for m in maps]
        pairs = [(y, t) for y in range(len(cls)) for t in range(q)]
        number = sum(is_pairing(list(phi), maps, y_maps, plus, q) for phi in itertools.permutations(pairs))
        aut = sum(all(s[ym[y]] == ym[s[y]] for ym in y_maps for y in range(len(cls)))
                  for s in itertools.permutations(range(len(cls))))
        exists, comps, _ = solve_t(maps, plus, q)
        results.append(number == (q ** comps * aut if exists else 0))
    check("Theorem 6(b): |X| = %d, q = %d: among all %d! bijections the number of pairings is q^N |Aut_G(Y)|, "
          "or 0 if G is not admissible; all G" % (k, q, n), all(results), True)

# ---------------------------------------------------------------------------
# Part 7  general linear groups
# ---------------------------------------------------------------------------

for n in (2, 3, 4):
    N = 2 ** n
    # generators of GL_n(2): one transvection and all permutations of the coordinates
    gens = [tuple(x ^ (x >> 1 & 1) for x in range(N))]
    for i in range(n - 1):
        def swap(x, i=i):
            u, v = x >> i & 1, x >> i + 1 & 1
            return x ^ (3 << i) if u != v else x
        gens.append(tuple(swap(x) for x in range(N)))
    pair_orbits = [o for o in orbits([tuple(g[z] * N + g[x] for z in range(N) for x in range(N)) for g in gens], N * N)
                   if o[0] >= N]
    good = []
    for choice in range(2 ** len(pair_orbits)):
        rows = [0] * N
        for i, o in enumerate(pair_orbits):
            if choice >> i & 1:
                for zx in o:
                    rows[zx // N] |= 1 << zx % N
        rank, pool = 0, rows[1:]
        while pool:
            r = pool.pop()
            if r:
                rank += 1
                low = r & -r
                pool = [s ^ r if s & low else s for s in pool]
        if rank == N - 1 and all(bin(r).count("1") % 2 == 0 for r in rows):
            good.append(rows[1:])
    check("Theorem 8(a), n = %d: 3 orbits on pairs; the only equivariant linear y with kernel {0,1} is f(z) + f(0)" % n,
          (len(pair_orbits), good), (3, [[1 | 1 << z for z in range(1, N)]]))
    functionals = [sum(1 << x for o in c for x in o) for r in range(3)
                   for c in itertools.combinations(orbits(gens, N), r)]
    check("Theorem 8(a), n = %d: the invariant linear t with t(1) = 1 are f(0) and the sum over the nonzero rows" % n,
          sorted(l for l in functionals if bin(l).count("1") % 2), [1, 2 ** N - 2])

for n in (2, 3):
    N = 2 ** n
    tab = tables(N, 2)
    plus = shift(1, tab, 2)

    def phi_a(a):
        return [(tuple(f[a ^ z] ^ f[a] for z in range(1, N)), f[a]) for f in tab]
    charts = [phi_a(a) for a in range(N)]
    good = True
    for a in range(N):
        for g in [tuple(x ^ (x >> 1 & 1) for x in range(N))] + \
                [tuple(x ^ (3 << i) if (x >> i ^ x >> i + 1) & 1 else x for x in range(N)) for i in range(n - 1)]:
            moved = tuple(g[x ^ a] ^ a for x in range(N))
            m = action(moved, tab, 2)
            for f in range(2 ** N):
                y, t = charts[a][f]
                y2 = [0] * (N - 1)
                for z in range(1, N):
                    y2[g[z] - 1] = y[z - 1]
                good &= charts[a][m[f]] == (tuple(y2), t)
        good &= all(charts[a][plus[f]] == (charts[a][f][0], 1 - charts[a][f][1]) for f in range(2 ** N))
        good &= len(set(charts[a])) == 2 ** N
        for b in range(N):
            m = action(tuple(x ^ b for x in range(N)), tab, 2)
            good &= all(charts[a][m[f]] == charts[a ^ b][f] for f in range(2 ** N))
    check("Theorem 8(c), n = %d: every Phi_a is a pairing for the stabiliser of a, and Phi_a after the negation b "
          "is Phi_(a+b)" % n, (good, len({tuple(c) for c in charts})), (True, N))

# ---------------------------------------------------------------------------
# Part 8  two-input gates
# ---------------------------------------------------------------------------

S = SYM[4]
plus4 = shift(1, tab4, 2)
translations = [tuple(x ^ a for x in range(4)) for a in range(1, 4)]
orders, weak, extra, agree, negation = Counter(), 0, [], True, 0
for mask in S.subgroups:
    H = S.members(mask)
    G = S.perms(H)
    maps = [action(g, tab4, 2) for g in G]
    exists = solve_t(maps, plus4, 2)[0]
    row_orbits = [len(o) for o in orbits(G, 4)]
    agree &= exists == any(s % 2 for s in row_orbits) == (1 in row_orbits)
    if exists:
        orders[len(H)] += 1
        negation += any(tr in G for tr in translations)
    kinds = Counter()
    for o in orbits(maps, 16):
        stabiliser = sum(1 << i for i, m in zip(H, maps) if m[o[0]] == o[0])
        kinds[min(sum(1 << S.conj[x][h] for h in S.members(stabiliser)) for x in H)] += 1
    if all(v % 2 == 0 for v in kinds.values()):
        weak += 1
        if not exists:
            extra.append(sorted(set(G) - {(0, 1, 2, 3)}))
check("Corollary 9: for all 30 subgroups of Sym(4): admissible iff some orbit is odd iff some row is fixed", agree, True)
check("Corollary 9: admissible subgroups by order", dict(orders), {1: 1, 2: 6, 3: 4, 6: 4})
check("Corollary 9: admissible groups that contain an input negation", negation, 0)
check("Proposition 11: groups with a bijection when nothing is asked about output negation", weak, 18)
check("Proposition 11: the three groups that are not admissible are generated by one input negation",
      sorted(extra), sorted([tr] for tr in translations))

G0 = [g for g in S.elements if g[0] == 0]
gl2 = sorted(affine(M, (0, 0), 2) for M in general_linear(2, 2))
check("Corollary 9: GL_2(2) is the stabiliser of the row (0,0) and AGL_2(2) = Sym(4)",
      (gl2 == sorted(G0), len({affine(M, b, 2) for M in general_linear(2, 2) for b in vectors(2, 2)})), (True, 24))
maps = [action(g, tab4, 2) for g in G0]
comps = orbits(maps + [plus4], 16)
base = solve_t(maps, plus4, 2)[2]
all_t = []
for flips in itertools.product((0, 1), repeat=len(comps)):
    t = list(base)
    for o, s in zip(comps, flips):
        for f in o:
            t[f] ^= s
    all_t.append(t)
direct = 0
for bits in range(2 ** 16):
    if all(bits >> 15 - f & 1 != bits >> f & 1 for f in range(8)) and \
            all(bits >> m[f] & 1 == bits >> f & 1 for m in maps for f in range(16)):
        direct += 1
check("Corollary 9: maps t for GL_2(2), by components and by a search over all 65536 maps", (len(all_t), direct), (16, 16))
check("Corollary 9: among them affine / monotone / NAND-preserving",
      (sum(all(t[a ^ b] ^ t[0] == t[a] ^ t[b] for a in range(16) for b in range(16)) for t in all_t),
       sum(all(t[a] <= t[b] for a in range(16) for b in range(16) if a & b == a) for t in all_t),
       sum(all(t[nand[a][b]] == 1 - t[a] * t[b] for a in range(16) for b in range(16)) for t in all_t)), (4, 3, 1))

# all pairings for G0 and Y = {0,1}^3 with permuted coordinates, by a search over images of representatives
y_maps = [[sum((y >> i & 1) << g[i + 1] - 1 for i in range(3)) for y in range(8)] for g in G0]
pairings = []


def extend(phi, used, rest):
    if not rest:
        pairings.append(tuple(phi))
        return
    f0 = rest[0][0]
    for y0 in range(8):
        for t0 in (0, 1):
            new, ok = dict(), True
            for m, ym in zip(maps, y_maps):
                for f, value in ((m[f0], (ym[y0], t0)), (plus4[m[f0]], (ym[y0], 1 - t0))):
                    ok &= new.setdefault(f, value) == value
            values = set(new.values())
            if ok and len(values) == len(new) and not values & used:
                phi2 = list(phi)
                for f, value in new.items():
                    phi2[f] = value
                extend(phi2, used | values, rest[1:])


extend([None] * 16, set(), comps)
check("Theorem 6, Corollary 9: exhaustive search for all pairings for GL_2(2) with Y = {0,1}^3",
      (len(pairings), all(is_pairing(p, maps, y_maps, plus4, 2) for p in pairings)), (64, True))
linear = [p for p in pairings if all(p[a ^ b] == (p[a][0] ^ p[b][0], p[a][1] ^ p[b][1])
                                     for a in range(16) for b in range(16))]


def y_part(f):
    return sum((f >> x & 1 ^ f & 1) << x - 1 for x in (1, 2, 3))


check("Theorem 8, Corollary 9: exactly 2 of the 64 pairings are linear, y = f(x) + f(0), t = f(0) or the sum of the others",
      sorted(linear), sorted([tuple((y_part(f), f & 1) for f in range(16)),
                              tuple((y_part(f), bin(f >> 1).count("1") % 2) for f in range(16))]))
keeps = [p for p in linear if all(p[nand[a][b]][1] == 1 - p[a][1] * p[b][1] for a in range(16) for b in range(16))]
check("Theorem 8(b): exactly one of the two has a throat bit that preserves NAND, and it is f(0,0)",
      [[t for _, t in p] for p in keeps], [[f & 1 for f in range(16)]])
check("Theorem 8: pairings among the 64 that preserve NAND on all four output bits",
      sum(all(p[nand[a][b]] == (7 - (p[a][0] & p[b][0]), 1 - p[a][1] * p[b][1])
              for a in range(16) for b in range(16)) for p in pairings), 0)

# the chart of the book: rows 0,1,2,3 = (0,0),(0,1),(1,0),(1,1); cell = (first three bits, last bit)
book = [(f & 7, f >> 3) for f in range(16)]
repaired = [((f & 7) ^ 7 * (f >> 3), f >> 3) for f in range(16)]


def symmetric(chart):
    out = []
    for g in S.elements:
        m = action(g, tab4, 2)
        images = {}
        if all(chart[m[f]][1] == chart[f][1] and images.setdefault(chart[f][0], chart[m[f]][0]) == chart[m[f]][0]
               for f in range(16)):
            out.append(g)
    return out


G3 = [g for g in S.elements if g[3] == 3]
check("section 38.51: the row permutations that act on the chart (38.51.5) by one permutation of the box states are "
      "the 6 that fix the row (1,1); the same holds for the repaired chart",
      (symmetric(book) == G3, symmetric(repaired) == G3), (True, True))
check("section 38.51: output negation sends (b, tau) to (7 - b, tau + 1) in the chart and to (b, tau + 1) after the repair",
      (all(book[15 - f] == (7 - book[f][0], 1 - book[f][1]) for f in range(16)),
       all(repaired[15 - f] == (repaired[f][0], 1 - repaired[f][1]) for f in range(16))), (True, True))
check("section 38.51: the repaired box state of a gate with index i is i for i < 8 and 15 - i for i >= 8",
      [repaired[f][0] for f in range(16)], [f if f < 8 else 15 - f for f in range(16)])
twisted = [15 - v for v in action((3, 2, 1, 0), tab4, 2)]
check("Proposition 3(b): the De Morgan dual f -> 1 + f(x + (1,1)) admits no invariant t", solve_t([twisted], plus4, 2)[0], False)
check("Corollary 10: 2^d * 2 = 2^(2^n) for d <= 70, n <= 6 only at d = 2^n - 1",
      [(n, d) for n in range(7) for d in range(71) if 2 ** d * 2 == 2 ** 2 ** n], [(n, 2 ** n - 1) for n in range(7)])

# ---------------------------------------------------------------------------
# Part 9  no condition on output negation
# ---------------------------------------------------------------------------

for k, q in ((1, 2), (1, 3), (2, 2), (2, 3), (3, 2)):
    tab = tables(k, q)
    n = len(tab)
    layer = n // q
    results = []
    for mask, gens, size in SYM[k].classes:
        H = SYM[k].members(mask)
        maps = [action(g, tab, q) for g in SYM[k].perms(gens)]
        full = [action(g, tab, q) for g in SYM[k].perms(H)]
        kinds = Counter()
        for o in orbits(maps, n):
            stabiliser = [i for i, m in zip(H, full) if m[o[0]] == o[0]]
            kinds[min(sum(1 << SYM[k].conj[x][h] for h in stabiliser) for x in H)] += 1
        criterion = all(v % q == 0 for v in kinds.values())
        found = False
        for e in itertools.permutations(range(n)):       # e(y, s) = e[y + layer s]
            inv = [0] * n
            for i, v in enumerate(e):
                inv[v] = i
            if all(inv[m[e[y + layer * s]]] == inv[m[e[y]]] % layer + layer * s
                   for m in maps for y in range(layer) for s in range(q)):
                found = True
                break
        results.append(found == criterion)
    check("Proposition 11: all %d! bijections for |X| = %d, q = %d against the criterion" % (n, k, q),
          all(results), True)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
