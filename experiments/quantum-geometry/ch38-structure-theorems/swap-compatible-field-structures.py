"""Finite replay for swap-compatible-field-structures.md.

Let W be a finite module, V = W + W with elements (r, c), and let tau exchange r and c.

  structure   an operator J on V with J^2 - tJ + d = 0 and tau J tau = t - J
  bridge      an operator L on V with L^2 = 1 that maps the diagonal {(x, x)} onto {(0, y)}

Operators are 2 x 2 block matrices over the ring S of all endomorphisms of W.  An endomorphism is
stored as the tuple of its values, so sums and products come from the module itself.  Every family is
found by a search over the defining equations and is then compared with the formulas of the note.

  Part 1  the rings and the unit condition
  Part 2  Theorem 1: structures
  Part 3  Theorem 2: the common family of structures and bridges
  Part 4  Theorems 3 and 4: the zero row {(0, y)}, the centraliser of tau, descent
  Part 5  Theorem 5: symmetry
  Part 6  Theorem 6: bridges against structures
  Part 7  Theorem 7: lines and hyperplanes over the field with two elements
  Part 8  the labels used in sections 38.24, 38.27, 38.50 and 38.58 of the book

"Search over (A,B)" means: tau J tau = t - J is used in the form D = t - A, C = -B, and all pairs of
blocks A, B are tried.  "Search over all blocks" uses nothing.  Standard library only, no input, no
random numbers.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/swap-compatible-field-structures.py
"""

import itertools
import sys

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
# Small commutative rings R as tables, 0 is the zero element
# ---------------------------------------------------------------------------

class Ring:
    def __init__(self, name, size, add, mul, one):
        self.name, self.size, self.one = name, size, one
        self.add = [[add(a, b) for b in range(size)] for a in range(size)]
        self.mul = [[mul(a, b) for b in range(size)] for a in range(size)]
        self.neg = [row.index(0) for row in self.add]
        self.units = {a for a in range(size) if one in self.mul[a]}

    def discriminant(self, t, d):
        """t^2 - 4d"""
        d2 = self.add[d][d]
        return self.add[self.mul[t][t]][self.neg[self.add[d2][d2]]]


def integers_mod(m):
    name = "F_%d" % m if m in (2, 3, 5, 7) else "Z/%d" % m
    return Ring(name, m, lambda a, b: (a + b) % m, lambda a, b: a * b % m, 1)


def quadratic(name, p, s, e):
    """F_p[x]/(x^2 - s x + e); the element a + bx has the number a + p b."""
    def add(u, v):
        return (u % p + v % p) % p + p * ((u // p + v // p) % p)

    def mul(u, v):
        a, b, c, d = u % p, u // p, v % p, v // p
        return (a * c - e * b * d) % p + p * ((a * d + b * c + s * b * d) % p)
    return Ring(name, p * p, add, mul, 1)


F2, F3, F5 = integers_mod(2), integers_mod(3), integers_mod(5)
F4 = quadratic("F_4", 2, 1, 1)
F9 = quadratic("F_9", 3, 0, 1)
DUAL2 = quadratic("F_2[x]/(x^2)", 2, 0, 0)
DUAL3 = quadratic("F_3[x]/(x^2)", 3, 0, 0)
SPLIT2 = quadratic("F_2 x F_2", 2, 1, 0)


# ---------------------------------------------------------------------------
# The endomorphism ring S of a finite module W
# ---------------------------------------------------------------------------

class Endo:
    """S = End_R(W), elements numbered 0, 1, ...  value[s][w] is s(w)."""

    def __init__(self, name, ring, points, plus, scalar, maps):
        self.name, self.ring, self.points = name, ring, points
        self.plus = plus                                      # addition table of W
        self.value = maps
        self.index = {f: k for k, f in enumerate(maps)}
        self.size = len(maps)
        size, value, index = self.size, self.value, self.index
        self.add = [[index[tuple(plus[x][y] for x, y in zip(f, g))] for g in value] for f in value]
        self.mul = [[index[tuple([f[y] for y in g])] for g in value] for f in value]
        self.zero = index[tuple([0] * len(points))]
        self.one = index[tuple(range(len(points)))]
        self.neg = [row.index(self.zero) for row in self.add]
        self.scalar = [index[f] for f in scalar]              # the scalars of R inside S
        self.inverse = {a: self.mul[a].index(self.one) for a in range(size)
                        if len(set(value[a])) == len(points)}
        self.units = set(self.inverse)

    def sub(self, a, b):
        return self.add[a][self.neg[b]]


def free_module(R, n):
    """W = R^n; S is the ring of n x n matrices over R."""
    points = list(itertools.product(range(R.size), repeat=n))
    number = {w: k for k, w in enumerate(points)}
    plus = [[number[tuple(R.add[a][b] for a, b in zip(u, v))] for v in points] for u in points]
    times = [[number[tuple(R.mul[s][a] for a in w)] for w in points] for s in range(R.size)]
    maps = []
    for images in itertools.product(range(len(points)), repeat=n):
        f = []
        for w in points:
            total = 0
            for coefficient, image in zip(w, images):
                total = plus[total][times[coefficient][image]]
            f.append(total)
        maps.append(tuple(f))
    S = Endo("%s^%d" % (R.name, n) if n > 1 else R.name, R, points, plus, map(tuple, times), maps)
    S.rank, S.number = n, number
    return S


def torsion_module(R, orders):
    """W = Z/orders[0] + ... as a module over R = Z/m, where every order divides m."""
    points = list(itertools.product(*map(range, orders)))
    number = {w: k for k, w in enumerate(points)}
    plus = [[number[tuple((a + b) % m for a, b, m in zip(u, v, orders))] for v in points] for u in points]

    def multiple(k, w):
        return number[tuple(k * a % m for a, m in zip(points[w], orders))]
    choices = [[w for w in range(len(points)) if multiple(m, w) == 0] for m in orders]
    maps = []
    for images in itertools.product(*choices):
        f = []
        for w in points:
            total = 0
            for k, image in zip(w, images):
                total = plus[total][multiple(k, image)]
            f.append(total)
        maps.append(tuple(f))
    scalar = [tuple(multiple(k, w) for w in range(len(points))) for k in range(R.size)]
    return Endo("+".join("Z/%d" % m for m in orders) + " over " + R.name, R, points, plus, scalar, maps)


# ---------------------------------------------------------------------------
# Operators on V as blocks (A, B, C, D):  (r, c) -> (Ar + Bc, Cr + Dc)
# ---------------------------------------------------------------------------

def product(S, X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    m, p = S.mul, S.add
    return (p[m[a][e]][m[b][g]], p[m[a][f]][m[b][h]], p[m[c][e]][m[d][g]], p[m[c][f]][m[d][h]])


def total(S, X, Y):
    return tuple(S.add[a][b] for a, b in zip(X, Y))


def minus(S, X):
    return tuple(S.neg[a] for a in X)


def diagonal(S, a):
    return (a, S.zero, S.zero, a)


def swap(S):
    return (S.zero, S.one, S.one, S.zero)


def image(S, X, r, c):
    v, p = S.value, S.plus
    return p[v[X[0]][r]][v[X[1]][c]], p[v[X[2]][r]][v[X[3]][c]]


def satisfies(S, X, t, d):
    """X^2 - tX + d = 0 for scalars t, d of S"""
    m, p, n = S.mul, S.add, S.neg
    a, b, c, e = X
    return (p[p[p[m[a][a]][m[b][c]]][n[m[t][a]]]][d] == S.zero
            and p[p[m[a][b]][m[b][e]]][n[m[t][b]]] == S.zero
            and p[p[m[c][a]][m[e][c]]][n[m[t][c]]] == S.zero
            and p[p[p[m[c][b]][m[e][e]]][n[m[t][e]]]][d] == S.zero)


def is_compatible(S, X, t, d):
    a, b, c, e = X                                            # tau X tau = (e, c, b, a)
    return (e == S.sub(t, a) and c == S.neg[b] and b == S.neg[c] and a == S.sub(t, e)
            and satisfies(S, X, t, d))


def structures(S, t, d, all_blocks):
    every = range(S.size)
    if all_blocks:
        return {X for X in itertools.product(every, repeat=4) if is_compatible(S, X, t, d)}
    found = set()
    for a in every:
        e = S.sub(t, a)
        for b in every:
            X = (a, b, S.neg[b], e)
            if satisfies(S, X, t, d):
                found.add(X)
    return found


def two_minus(S, N, t):
    return S.sub(S.add[N][N], t)


def formula_J(S, N, t, d):
    a = S.mul[S.inverse[two_minus(S, N, t)]][S.sub(S.mul[N][N], d)]
    return (a, S.sub(N, a), S.sub(a, N), S.sub(t, a))


def formula_L(S, G):
    return (S.neg[G], G, S.sub(S.inverse[G], G), G)


def parameter(S, J):
    """first component of J on the diagonal"""
    return S.add[J[0]][J[1]]


def bridges(S, all_blocks):
    """L^2 = 1 and L(diagonal) = {(0, y)}, by the action on the elements of V."""
    size, one, found = len(S.points), (S.one, S.zero, S.zero, S.one), set()
    target = {(0, y) for y in range(size)}
    if all_blocks:
        candidates = itertools.product(range(S.size), repeat=4)
    else:                                                     # L maps the two subspaces to each other
        candidates = ((a, S.neg[a], c, S.neg[a]) for a in range(S.size) for c in range(S.size))
    for L in candidates:
        if L[1] == S.neg[L[0]] and product(S, L, L) == one:
            if {image(S, L, x, x) for x in range(size)} == target:
                found.add(L)
    return found


def gl_order(n, q):
    result = 1
    for i in range(n):
        result *= q ** n - q ** i
    return result


# ---------------------------------------------------------------------------
# Part 1  rings
# ---------------------------------------------------------------------------

SMALL = [free_module(R, 1) for R in
         [integers_mod(m) for m in range(2, 10)] + [F4, F9, DUAL2, SPLIT2, DUAL3]]
Z4, Z6 = integers_mod(4), integers_mod(6)
TORSION = [torsion_module(Z4, (2,)), torsion_module(Z4, (4, 2)), torsion_module(Z4, (2, 2)),
           torsion_module(Z6, (2, 3))]
M2F2, M2F3, M2F4, M2F5, M3F2 = (free_module(R, n) for R, n in ((F2, 2), (F3, 2), (F4, 2), (F5, 2), (F2, 3)))

check("numbers of endomorphisms of F_2^2, F_3^2, F_4^2, F_5^2, F_2^3: 16, 81, 256, 625, 512",
      [S.size for S in (M2F2, M2F3, M2F4, M2F5, M3F2)], [16, 81, 256, 625, 512])
check("numbers of invertible ones: 6, 48, 180, 480, 168, the orders of GL_n(q)",
      [len(S.units) for S in (M2F2, M2F3, M2F4, M2F5, M3F2)],
      [gl_order(2, 2), gl_order(2, 3), gl_order(2, 4), gl_order(2, 5), gl_order(3, 2)])


def parameters(S):
    """all (t, d) in R with t^2 - 4d a unit, as pairs of scalars of S"""
    R = S.ring
    return [(S.scalar[t], S.scalar[d]) for t in range(R.size) for d in range(R.size)
            if R.discriminant(t, d) in R.units]


# ---------------------------------------------------------------------------
# Part 2  Theorem 1
# ---------------------------------------------------------------------------

def compare_structures(S, pairs, all_blocks):
    """number of (t, d), whether search = formula everywhere, set of counts"""
    good, counts, nonempty = True, [], True
    for t, d in pairs:
        found = structures(S, t, d, all_blocks)
        allowed = [N for N in range(S.size) if two_minus(S, N, t) in S.units]
        family = {N: formula_J(S, N, t, d) for N in allowed}
        good &= set(family.values()) == found and len(set(family.values())) == len(allowed)
        for N, J in family.items():
            for x in range(len(S.points)):
                u, v = image(S, J, x, x)
                good &= u == S.value[N][x] and v == S.value[S.sub(t, N)][x]
            conjugate = total(S, diagonal(S, t), minus(S, J))
            good &= conjugate in found and parameter(S, conjugate) == S.sub(t, N) and conjugate != J
        counts.append(len(found))
        nonempty &= bool(found)
    return good, counts, nonempty


for S in SMALL:
    pairs = parameters(S)
    good, counts, nonempty = compare_structures(S, pairs, True)
    if S.name in ("F_3", "F_5", "F_7", "Z/9", "F_9", "F_3[x]/(x^2)"):
        expected = [len(S.units)] * len(pairs)                # 2 is a unit: as many as units
    elif S.name in ("F_2", "Z/4", "Z/8", "F_4", "F_2[x]/(x^2)", "F_2 x F_2"):
        expected = [S.size] * len(pairs)                      # 2 is nilpotent: every N
    else:
        expected = [sum(two_minus(S, N, t) in S.units for N in range(S.size)) for t, d in pairs]
    check("Theorem 1: W = R = %s, search over all blocks for the %d pairs (t,d) with t^2-4d a unit finds "
          "exactly the J_N; counts %s" % (S.name, len(pairs), sorted(set(counts))),
          (good, counts, nonempty), (True, expected, True))
for S in TORSION:
    pairs = parameters(S)
    good, counts, nonempty = compare_structures(S, pairs, S.size <= 6)
    check("Theorem 1: W = %s (%d endomorphisms, not free), all %d pairs (t,d): exactly the J_N; counts %s"
          % (S.name, S.size, len(pairs), sorted(set(counts))), (good, nonempty), (True, True))


def scalars(S, *numbers):
    return tuple(S.scalar[k] for k in numbers)


good, counts, _ = compare_structures(M2F2, [scalars(M2F2, 1, 1), scalars(M2F2, 1, 0)], True)
check("Theorem 1: F_2^2, all 65536 matrices of size 4, x^2+x+1 and x^2+x: 16 structures each",
      (good, counts), (True, [16, 16]))
good, counts, _ = compare_structures(M3F2, [scalars(M3F2, 1, 1)], False)
check("Theorem 1: F_2^3, search over (A,B), x^2+x+1: 512 structures", (good, counts), (True, [512]))
good, counts, _ = compare_structures(M2F4, [scalars(M2F4, 1, 2)], False)
check("Theorem 1: F_4^2, search over (A,B), x^2+x+w: 256 structures", (good, counts), (True, [256]))
check("the polynomial x^2+x+w has no root in F_4",
      [z for z in range(4) if F4.add[F4.add[F4.mul[z][z]][z]][2] == 0], [])
odd3 = [scalars(M2F3, *p) for p in ((0, 1), (1, 2), (2, 2), (0, 2), (1, 0))]
good, counts, _ = compare_structures(M2F3, odd3, False)
check("Theorem 1: F_3^2, search over (A,B), five polynomials (three irreducible, two split): 48 = |GL_2(3)| each",
      (good, counts), (True, [48] * 5))
odd5 = [scalars(M2F5, *p) for p in ((0, 2), (1, 1))]
good, counts, _ = compare_structures(M2F5, odd5, False)
check("Theorem 1: F_5^2, search over (A,B), two irreducible polynomials: 480 = |GL_2(5)| each",
      (good, counts), (True, [480] * 2))
for S in (M2F2, M3F2):
    one = S.one
    good = True
    for N in range(S.size):
        N2 = S.mul[N][N]
        mixed = S.add[S.add[N2][N]][one]
        good &= formula_J(S, N, one, one) == (S.add[N2][one], mixed, mixed, N2)
    check("Theorem 1(b): %s, J_N = [[N^2+1, N^2+N+1], [N^2+N+1, N^2]] for all N" % S.name, good, True)
good = True
for t in range(1, 4):
    for d in range(4):
        S, (ts, ds) = M2F4, scalars(M2F4, t, d)
        ti = S.inverse[ts]
        for N in range(S.size):
            a = S.add[S.mul[N][N]][ds]
            b = S.add[a][S.mul[ts][N]]
            e = S.add[a][S.mul[ts][ts]]
            good &= formula_J(S, N, ts, ds) == tuple(S.mul[ti][x] for x in (a, b, b, e))
check("Theorem 1(b): F_4^2, the formula with 1/t for all t != 0, all d and all N", good, True)

# ---------------------------------------------------------------------------
# Part 3  Theorem 2
# ---------------------------------------------------------------------------


def common_family(S):
    """For all monic quadratics x^2 - sx + e: search over all blocks, restriction to the diagonal, action of P."""
    size, everything = len(S.points), len(S.points) ** 2
    transversal = []
    for T in itertools.product(range(S.size), repeat=4):      # V is the direct sum of diagonal and image
        on_diagonal = [image(S, T, x, x) for x in range(size)]
        if len(set(on_diagonal)) < size:
            continue
        sums = {(S.plus[x][u], S.plus[x][v]) for x in range(size) for u, v in on_diagonal}
        if len(sums) == everything:
            transversal.append(T)
    unit_pairs = {(X, Y) for X in range(S.size) for Y in S.units}
    # P: identity on the diagonal, (0,y) -> (X'y, X'y) + (0, Y'y)
    group = []
    for X1 in range(S.size):
        for Y1 in S.units:
            g = (S.sub(S.one, X1), X1, S.sub(S.sub(S.one, X1), Y1), S.add[X1][Y1])
            Yi = S.inverse[Y1]
            X2 = S.neg[S.mul[X1][Yi]]
            h = (S.sub(S.one, X2), X2, S.sub(S.sub(S.one, X2), Yi), S.add[X2][Yi])
            if product(S, g, h) != (S.one, S.zero, S.zero, S.one):
                return None
            group.append((X1, Y1, g, h))

    def coordinates(T):
        X = S.add[T[0]][T[1]]
        return X, S.sub(S.add[T[2]][T[3]], X)
    sizes, good = [], True
    for s in range(S.ring.size):
        for e in range(S.ring.size):
            ss, es = scalars(S, s, e)
            family = {T for T in transversal if satisfies(S, T, ss, es)}
            sizes.append(len(family))
            good &= {coordinates(T) for T in family} == unit_pairs and len(family) == len(unit_pairs)
            base = min(family)
            X, Y = coordinates(base)
            moved = set()
            for X1, Y1, g, h in group:
                T = product(S, product(S, g, base), h)
                good &= coordinates(T) == (S.add[X][S.mul[X1][Y]], S.mul[Y1][Y])
                moved.add(T)
            good &= moved == family and len(group) == len(family)
            if S.ring.discriminant(s, e) in S.ring.units:     # Theorem 2(c)
                locus = {T for T in family if coordinates(T)[1] == S.sub(ss, S.add[coordinates(T)[0]][coordinates(T)[0]])}
                good &= locus == structures(S, ss, es, True)
    return len(unit_pairs), sorted(set(sizes)), good


for S in SMALL[:8] + SMALL[8:9] + SMALL[10:12] + TORSION[:1] + TORSION[3:] + [M2F2]:
    result = common_family(S)
    expected = S.size * len(S.units)
    check("Theorem 2: W = %s, search over all blocks for all %d monic quadratics: |T_f| = |S||S*| = %d, "
          "P acts simply transitively, structures are the locus Y = t-2X"
          % (S.name, S.ring.size ** 2, expected), result, (expected, [expected], True))

BRIDGES = {}
for S in SMALL + TORSION + [M2F2, M2F3, M3F2]:
    all_blocks = S.size <= 16
    found = bridges(S, all_blocks)
    BRIDGES[S.name] = found
    if S in (M2F2, M2F3, M3F2) or S in TORSION:
        check("Theorem 2(d): W = %s, the involutions that map the diagonal onto 0+W are the L_G, number %d"
              % (S.name, len(S.units)), (found == {formula_L(S, G) for G in S.units}, len(found)),
              (True, len(S.units)))
check("Theorem 2(d): W = R for the 13 small rings, the bridges are the L_G, one for each unit",
      [BRIDGES[S.name] == {formula_L(S, G) for G in S.units} and len(BRIDGES[S.name]) == len(S.units)
       for S in SMALL], [True] * 13)

for S, expected in ((SMALL[0], (6, 2, 1)), (M2F2, (20160, 576, 6))):
    size, invertible, carry, involutions = len(S.points), 0, 0, 0
    target = {(0, y) for y in range(size)}
    for L in itertools.product(range(S.size), repeat=4):
        if len({image(S, L, r, c) for r in range(size) for c in range(size)}) == size ** 2:
            invertible += 1
            if {image(S, L, x, x) for x in range(size)} == target:
                carry += 1
                involutions += product(S, L, L) == (S.one, S.zero, S.zero, S.one)
    check("Theorem 2(d): W = %s, all blocks: %d invertible maps, %d of them map the diagonal onto 0+W, "
          "involutions among these: %d" % ((S.name,) + expected), (invertible, carry, involutions), expected)

good = []
for S in SMALL + TORSION + [M2F2, M2F3]:
    for t, d in parameters(S)[:9]:
        loci = structures(S, t, d, False)
        # a bridge and a structure agree at a point of the common family if they agree on the diagonal
        restricted = {tuple(image(S, J, x, x) for x in range(len(S.points))) for J in loci}
        met = [L for L in BRIDGES[S.name] if tuple(image(S, L, x, x) for x in range(len(S.points))) in restricted]
        good.append(len(met) == (1 if t in S.units else 0)
                    and all(L == formula_L(S, S.inverse[t]) for L in met))
check("Theorem 2(e): %d cases (W,t,d): the two loci meet in one point if t is a unit of S and nowhere otherwise"
      % len(good), all(good), True)

# ---------------------------------------------------------------------------
# Part 4  Theorems 3 and 4
# ---------------------------------------------------------------------------

good = []
for S in SMALL + TORSION + [M2F2, M2F3, M3F2]:
    pairs = parameters(S) if S.size < 100 else [scalars(S, 1, 1)]
    size = len(S.points)
    first, second = {(0, y) for y in range(size)}, {(y, 0) for y in range(size)}
    for t, d in pairs:
        to_first, to_second = [], []
        for J in structures(S, t, d, False):
            img = {image(S, J, x, x) for x in range(size)}
            if img == first:
                to_first.append(J)
            if img == second:
                to_second.append(J)
        if t in S.units:
            J0 = formula_J(S, S.zero, t, d)
            good.append(to_first == [J0] and to_second == [total(S, diagonal(S, t), minus(S, J0))])
        else:
            good.append(to_first == [] and to_second == [])
check("Theorem 3: %d cases (W,t,d): J maps the diagonal onto 0+W for J_0 only, onto W+0 for its conjugate only "
      "(for neither if t is not a unit of S)" % len(good), all(good), True)


def centraliser_check(S, t, d):
    """search for C(tau) over all blocks (or over a, b if S is large), then P, orbits and stabilisers"""
    tau, one = swap(S), (S.one, S.zero, S.zero, S.one)
    size = len(S.points)
    every = range(S.size)
    if S.size <= 16:
        commuting = [g for g in itertools.product(every, repeat=4) if product(S, g, tau) == product(S, tau, g)]
    else:
        commuting = [(a, b, b, a) for a in every for b in every]
    C = [g for g in commuting
         if len({image(S, g, r, c) for r in range(size) for c in range(size)}) == size ** 2]
    J = structures(S, t, d, False)
    fixing = [g for g in C if S.add[g[0]][g[1]] == S.one and S.add[g[2]][g[3]] == S.one]
    good = len(C) == len(fixing) * len(S.units)
    for g in fixing:                                          # g = 1 + b(tau - 1)
        b = g[1]
        good &= g == (S.sub(S.one, b), b, b, S.sub(S.one, b)) and S.sub(S.one, S.add[b][b]) in S.units
    good &= len(fixing) == sum(S.sub(S.one, S.add[b][b]) in S.units for b in every) == len(J)

    def inverse(g):
        a, b = g[0], g[1]                                     # (a b; b a) is determined by a+b and a-b
        h = next(h for h in C_by_sum[S.inverse[S.add[a][b]]] if product(S, g, h) == one)
        return h
    C_by_sum = {}
    for g in C:
        C_by_sum.setdefault(S.add[g[0]][g[1]], []).append(g)
    base = min(J)
    N = parameter(S, base)
    moved = []
    for g in fixing:
        image_J = product(S, product(S, g, base), inverse(g))
        good &= parameter(S, image_J) == S.add[N][S.mul[g[1]][S.sub(t, S.add[N][N])]]
        moved.append(image_J)
    good &= len(set(moved)) == len(moved) and set(moved) == J
    for X in (J if S.size <= 81 else list(J)[:4]):
        stabiliser = [g for g in C if product(S, g, X) == product(S, X, g)]
        good &= sorted(S.add[g[0]][g[1]] for g in stabiliser) == sorted(S.units)
        copy = {diagonal(S, h) for h in S.units}
        central = all(S.mul[h][parameter(S, X)] == S.mul[parameter(S, X)][h] for h in S.units)
        good &= (set(stabiliser) == copy) == central
        pairs = {tuple(S.plus[u][v] for u, v in zip((x, x), image(S, X, y, y)))
                 for x in range(size) for y in range(size)}
        good &= len(pairs) == size ** 2                       # descent: (u, u') -> u + J u'
    return good, len(C), len(fixing), len(J)


for S, pair, expected in ((M2F2, (1, 1), (True, 96, 16, 16)), (M2F3, (0, 1), (True, 2304, 48, 48))):
    result = centraliser_check(S, *scalars(S, *pair))
    check("Theorem 4: %s: |C(tau)| = %d, |P cap C(tau)| = %d acts simply transitively on the %d structures; stabilisers "
          "restrict to GL_2, diagonal copy exactly for central N, descent" % ((S.name,) + expected[1:]), result, expected)
good = []
for S in SMALL + TORSION:
    for t, d in parameters(S):
        good.append(centraliser_check(S, t, d)[0])
check("Theorem 4: the same for %d cases (W,t,d) with the small rings and the four modules that are not free"
      % len(good), all(good), True)
S = M3F2
J0 = formula_J(S, S.zero, S.one, S.one)
moved = set()
for b in range(S.size):
    g = (S.add[S.one][b], b, b, S.add[S.one][b])
    if product(S, g, g) == (S.one, S.zero, S.zero, S.one) and product(S, g, swap(S)) == product(S, swap(S), g):
        moved.add(product(S, product(S, g, J0), g))
check("Theorem 4: F_2^3, the 512 involutions 1+b(tau+1) carry J_0 to the 512 different structures",
      (len(moved), moved == structures(S, S.one, S.one, False)), (512, True))
check("Theorem 4(d): in Z[sqrt(-5)] with t = sqrt(-5), d = -1 one has t^2-4d = -1 and no N with 2N-t = 1 or -1 "
      "(coordinates of N up to 20)",
      (-5 + 4, [(a, b) for a in range(-20, 21) for b in range(-20, 21) if (2 * a, 2 * b - 1) in ((1, 0), (-1, 0))]),
      (-1, []))

# ---------------------------------------------------------------------------
# Part 5  Theorem 5
# ---------------------------------------------------------------------------


def permutation_map(S, p):
    """the endomorphism e_i -> e_p(i) of R^n"""
    values = []
    for w in S.points:
        v = [0] * S.rank
        for i, x in enumerate(w):
            v[p[i]] = x
        values.append(S.number[tuple(v)])
    return S.index[tuple(values)]


def preserves_axis_planes(S, X):
    n = S.rank
    for i in range(n):
        axis = [k for k, w in enumerate(S.points) if all(x == 0 for j, x in enumerate(w) if j != i)]
        inside = set(axis)
        for r in axis:
            for c in axis:
                u, v = image(S, X, r, c)
                if u not in inside or v not in inside:
                    return False
    return True


def equivariant(S, operators, group):
    return {X for X in operators if all(S.mul[g][x] == S.mul[x][g] for g in group for x in X)}


def symmetry_census(S, operators):
    n = S.rank
    rotation = [permutation_map(S, [(i + 1) % n for i in range(n)])]
    symmetric = [permutation_map(S, p) for p in itertools.permutations(range(n))]
    axis = {X for X in operators if preserves_axis_planes(S, X)}
    rotated = equivariant(S, operators, rotation)
    return (len(axis), len(rotated), len(equivariant(S, operators, symmetric)),
            len(equivariant(S, operators, S.units)), len(axis & rotated))


M1F2 = SMALL[0]
for S, pair, q, n in ((M1F2, (1, 1), 2, 1), (M2F2, (1, 1), 2, 2), (M3F2, (1, 1), 2, 3), (M2F4, (1, 2), 4, 2)):
    J = structures(S, *scalars(S, *pair), False)
    expected = (q ** n, q ** n, q ** min(n, 2), q, q)
    check("Theorem 5: structures on F_%d^%d: axis-diagonal, rotation, S_n, GL_n, axis-diagonal with rotation: %s"
          % (q, n, expected), symmetry_census(S, J), expected)
for S, pair, q in ((M2F3, (0, 1), 3), (M2F5, (0, 2), 5)):
    J = structures(S, *scalars(S, *pair), False)
    expected = ((q - 1) ** 2,) * 3 + (q - 1,) * 2
    check("Theorem 5: structures on F_%d^2, the same five counts: %s" % (q, expected), symmetry_census(S, J), expected)
    check("Theorem 5: bridges on F_%d^2, the same five counts: %s" % (q, expected),
          symmetry_census(S, {formula_L(S, G) for G in S.units}), expected)
check("Theorem 5: bridges on F_4^2, the same five counts: (9, 12, 12, 3, 3), with u_2 = 4*3 because 2 divides n = 2",
      symmetry_census(M2F4, {formula_L(M2F4, G) for G in M2F4.units}), (9, 12, 12, 3, 3))
for S, expected in ((M2F2, (1, 2, 2, 1, 1)), (M3F2, (1, 3, 1, 1, 1))):
    check("Theorem 5(d): bridges on %s, the same five counts: %s" % (S.name, expected),
          symmetry_census(S, BRIDGES[S.name]), expected)

S = M3F2
J = structures(S, S.one, S.one, False)
J0, J1 = formula_J(S, S.zero, S.one, S.one), formula_J(S, S.one, S.one, S.one)
rotation = [permutation_map(S, [1, 2, 0])]
check("Theorem 5(d): on F_2^3 the axis-diagonal structures commuting with the rotation are J_0 and J_0+1, "
      "and so are the ones commuting with GL_3(2)",
      ({X for X in equivariant(S, J, rotation) if preserves_axis_planes(S, X)}, equivariant(S, J, S.units)),
      ({J0, J1}, {J0, J1}))
ones = [S.index[tuple(sum(w) % 2 and S.number[(1, 1, 1)] for w in S.points)]]
check("Theorem 5(d): on F_2^3 the parameters N of the four structures commuting with S_3 are 0, 1, E, 1+E "
      "(E the all-ones matrix)",
      {parameter(S, X) for X in equivariant(S, J, [permutation_map(S, p) for p in itertools.permutations(range(3))])},
      {S.zero, S.one, ones[0], S.add[S.one][ones[0]]})
cycle = next(g for g in S.units if g != S.one and S.mul[g][S.mul[g][g]] == S.add[g][S.one])
frobenius = next(f for f in S.units if S.mul[f][cycle] == S.mul[S.mul[cycle][cycle]][f]
                 and S.mul[f][S.mul[f][f]] == S.one)
group, queue = {S.one}, [S.one]
while queue:
    g = queue.pop()
    for h in (cycle, frobenius):
        if S.mul[g][h] not in group:
            group.add(S.mul[g][h])
            queue.append(S.mul[g][h])
check("Theorem 5(d): a group of order 21 leaves only J_0 and J_0+1; its subgroup of order 7 leaves 8 structures",
      (len(group), equivariant(S, J, group), len(equivariant(S, J, [cycle]))), (21, {J0, J1}, 8))


# parameter level: all matrices commuting with a permutation group, for more fields and sizes

def invertible(R, M):
    M, n = [list(row) for row in M], len(M)
    for c in range(n):
        pivot = next((i for i in range(c, n) if M[i][c]), None)
        if pivot is None:
            return False
        M[c], M[pivot] = M[pivot], M[c]
        inverse = R.mul[M[c][c]].index(R.one)
        for i in range(c + 1, n):
            if M[i][c]:
                k = R.neg[R.mul[M[i][c]][inverse]]
                M[i] = [R.add[x][R.mul[k][y]] for x, y in zip(M[i], M[c])]
    return True


def commutant_count(R, n, group, t):
    """matrices N commuting with the permutations; how many are invertible, how many have 2N-t invertible"""
    orbit, classes = {}, 0
    for start in itertools.product(range(n), repeat=2):
        if start not in orbit:
            orbit[start], stack = classes, [start]
            while stack:
                i, j = stack.pop()
                for p in group:
                    if (p[i], p[j]) not in orbit:
                        orbit[p[i], p[j]] = classes
                        stack.append((p[i], p[j]))
            classes += 1
    units = shifted = 0
    for v in itertools.product(range(R.size), repeat=classes):
        N = [[v[orbit[i, j]] for j in range(n)] for i in range(n)]
        units += invertible(R, N)
        shifted += invertible(R, [[R.add[R.add[x][x]][R.neg[t]] if i == j else R.add[x][x]
                                   for j, x in enumerate(row)] for i, row in enumerate(N)])
    return units, shifted


def rotation_units(q, p, n):
    """q^n times the product of 1 - q^(-|O|) over the orbits O of x -> qx on Z/m, m the part of n prime to p"""
    m = n
    while m % p == 0:
        m //= p
    value, seen = q ** n, set()
    for x in range(m):
        length = 0
        while x not in seen:
            seen.add(x)
            x, length = x * q % m, length + 1
        if length:
            value = value // q ** length * (q ** length - 1)
    return value


rotation_rows, symmetric_rows, rotation_expected, symmetric_expected = [], [], [], []
for R, q, p in ((F2, 2, 2), (F3, 3, 3), (F4, 4, 2), (F5, 5, 5), (integers_mod(7), 7, 7), (F9, 9, 3)):
    t = R.one if p == 2 else 0
    for n in range(1, 8):
        turn = [tuple((i + 1) % n for i in range(n))]
        if q ** n <= 5000:
            rotation_rows.append((q, n) + commutant_count(R, n, turn, t))
            v = rotation_units(q, p, n)
            rotation_expected.append((q, n, v, q ** n if p == 2 else v))
        if n >= 2:
            symmetric_rows.append((q, n) + commutant_count(R, n, turn + [(1, 0) + tuple(range(2, n))], t))
            u = q * (q - 1) if n % p == 0 else (q - 1) ** 2
            symmetric_expected.append((q, n, u, q * q if p == 2 else u))
check("Theorem 5(c), rotation: v_n and the number of structures for %d pairs (q,n) with q = 2,3,4,5,7,9, q^n <= 5000"
      % len(rotation_rows), rotation_rows, rotation_expected)
check("Theorem 5(c), S_n: u_n and the number of structures for q = 2,3,4,5,7,9 and n = 2..7",
      symmetric_rows, symmetric_expected)

# ---------------------------------------------------------------------------
# Part 6  Theorem 6
# ---------------------------------------------------------------------------

good = []
for S in SMALL + TORSION + [M2F2, M2F3, M3F2]:
    tau, one = swap(S), (S.one, S.zero, S.zero, S.one)
    for L in BRIDGES[S.name]:
        M = product(S, L, tau)
        G = L[1]
        good.append(total(S, M, product(S, tau, L)) == diagonal(S, S.inverse[G])
                    and (product(S, M, product(S, M, M)) == one) == (G == S.neg[S.one]))
check("Theorem 6(a),(c): L tau + tau L = 1/G and (L tau)^3 = 1 exactly for G = -1, for all %d bridges found"
      % len(good), all(good), True)

good = []
for S in SMALL + TORSION + [M2F2, M2F3]:
    tau, one, R = swap(S), (S.one, S.zero, S.zero, S.one), S.ring
    for t in range(R.size):
        if R.discriminant(t, R.one) not in R.units:
            continue
        ts = S.scalar[t]
        J = structures(S, ts, S.one, False)
        # L tau + tau L = t in blocks: B+C = t, A+D = 0
        found = {L for a in range(S.size) for b in range(S.size)
                 for L in [(a, b, S.sub(ts, b), S.neg[a])] if product(S, L, L) == one}
        good.append({product(S, X, tau) for X in J} == found and len(found) == len(J))
check("Theorem 6(b): %d cases (W,t) with d = 1: J -> J tau is a bijection onto the involutions L with L tau + tau L = t"
      % len(good), all(good), True)

for S in (M1F2, M2F2, M3F2):
    tau, one = swap(S), (S.one, S.zero, S.zero, S.one)
    J = structures(S, S.one, S.one, False)
    rows = []
    for L in sorted(BRIDGES[S.name]):
        group, queue = {one}, [one]
        while queue:
            g = queue.pop()
            for h in (L, tau):
                k = product(S, g, h)
                if k not in group:
                    group.add(k)
                    queue.append(k)
        a_b = product(S, L, tau) != product(S, tau, L)
        rows.append((L == (S.one, S.one, S.zero, S.one), product(S, L, tau) in J, len(group) == 6 and a_b))
    check("Theorem 6(d): bridges on %s: being CNOT on every axis, L tau being a structure, and generating S_3 with "
          "tau hold for the same single bridge" % S.name,
          (all(len(set(row)) == 1 for row in rows), sum(row[0] for row in rows)), (True, 1))
    check("Theorem 6(d): on %s, CNOT tau = J_0 and both agree with CNOT on the diagonal" % S.name,
          (product(S, (S.one, S.one, S.zero, S.one), tau), [image(S, (S.one, S.one, S.zero, S.one), x, x) ==
                                                           image(S, formula_J(S, S.zero, S.one, S.one), x, x)
                                                           for x in range(len(S.points))]),
          (formula_J(S, S.zero, S.one, S.one), [True] * len(S.points)))

# ---------------------------------------------------------------------------
# Part 7  Theorem 7: q = 2, vectors of V are the numbers r + 2^n c
# ---------------------------------------------------------------------------


def rank(rows):
    rows, r = list(rows), 0
    while rows:
        pivot = rows.pop()
        if pivot:
            r += 1
            low = pivot & -pivot
            rows = [x ^ pivot if x & low else x for x in rows]
    return r


def as_number(w):
    return sum(x << i for i, x in enumerate(w))


def table(S, X):
    """the operator X as a list: vector -> vector"""
    n = S.rank if hasattr(S, "rank") else 1
    code = [as_number(w) for w in S.points]
    out = [0] * 4 ** n
    for r in range(2 ** n):
        for c in range(2 ** n):
            u, v = image(S, X, r, c)
            out[code[r] + (code[c] << n)] = code[u] + (code[v] << n)
    return out


def rows_of(S, a):
    """the images of the unit vectors as bit masks (transposed matrix, same rank)"""
    units = [w for w in S.points if sum(w) == 1]
    return [as_number(S.points[S.value[a][S.number[w]]]) for w in units]


def subspace_mask(vectors):
    mask = 0
    for v in vectors:
        mask |= 1 << v
    return mask


def lines_of(J):
    return frozenset(subspace_mask((0, v, J[v], v ^ J[v])) for v in range(1, len(J)))


def hyperplanes_of(J, n):
    """codimension 1 over the field with four elements: n = 1 zero, n = 2 the lines, n = 3 sums of two lines"""
    if n == 1:
        return frozenset([1])
    if n == 2:
        return lines_of(J)
    result = set()
    for v in range(1, len(J)):
        a = (0, v, J[v], v ^ J[v])
        for w in range(v + 1, len(J)):
            if w not in a:
                b = (0, w, J[w], w ^ J[w])
                result.add(subspace_mask([x ^ y for x in a for y in b]))
        if len(result) == 21:
            break
    return frozenset(result)


def on_vectors(h, n):
    """h given by the images of the unit vectors; the map (r, c) -> (hr, hc)"""
    small = [0] * 2 ** n
    for x in range(1, 2 ** n):
        low = (x & -x).bit_length() - 1
        small[x] = small[x & (x - 1)] ^ h[low]
    return [small[v & (2 ** n - 1)] | small[v >> n] << n for v in range(4 ** n)]


def maps_lines(H, lines):
    """image of a set of lines under the linear map H"""
    result = set()
    for line in lines:
        v = [x for x in range(len(H)) if line >> x & 1]
        result.add(subspace_mask([H[x] for x in v]))
    return frozenset(result)


def generators(n):
    """transvections generate GL_n(2) for n >= 2; a transposition and a cycle generate S_n"""
    linear = [[(1 << i) | ((1 << b) if i == a else 0) for i in range(n)] for a in range(n) for b in range(n) if a != b]
    if n == 1:
        return linear, []
    return linear, [[1 << ((i + 1) % n) for i in range(n)], [2, 1] + [1 << i for i in range(2, n)]]


for S, n in ((M1F2, 1), (M2F2, 2), (M3F2, 3)):
    found = sorted(structures(S, S.one, S.one, False))
    N = [parameter(S, X) for X in found]
    J = [table(S, X) for X in found]
    lines = [lines_of(X) for X in J]
    planes = [hyperplanes_of(X, n) for X in J]
    points = (4 ** n - 1) // 3
    check("Theorem 7: F_2^%d, %d structures, number of lines and of hyperplanes of each: %d" % (n, len(J), points),
          ({len(x) for x in lines}, {len(x) for x in planes}), ({points}, {points}))
    kernel = {a: n - rank(rows_of(S, a)) for a in range(S.size)} if n > 1 else {S.zero: 1, S.one: 0}
    bad, coincide, values, frames = 0, 0, set(), 0
    for i, j in itertools.combinations_with_replacement(range(len(J)), 2):
        D = S.add[N[i]][N[j]]
        a, b = kernel[D], kernel[S.add[D][S.one]]
        expected = (4 ** a - 1) // 3 + (4 ** b - 1) // 3
        common = len(lines[i] & lines[j])
        bad += common != expected or len(planes[i] & planes[j]) != expected
        same = lines[i] == lines[j]
        coincide += same != (D in (S.zero, S.one))
        if not same:
            values.add(common)
    check("Theorem 7(a): F_2^%d, the numbers of common lines and hyperplanes agree with formula (6) for all %d pairs"
          % (n, len(J) * (len(J) + 1) // 2), bad, 0)
    check("Theorem 7(b): F_2^%d, number of different sets of lines %d; equal exactly for N' = N or N+1; numbers of "
          "lines shared by different ones %s" % (n, 2 ** (n * n - 1), sorted(values) or "(none)"),
          (len(set(lines)), coincide, sorted(values)),
          (2 ** (n * n - 1), 0, {1: [], 2: [0, 1, 2], 3: [0, 1, 2, 5, 6]}[n]))
    axis = [i for i, X in enumerate(found) if preserves_axis_planes(S, X)] if n > 1 else [0, 1]
    axis_planes = frozenset(subspace_mask((0, 1 << i, 1 << (i + n), (1 << i) | (1 << (i + n)))) for i in range(n))
    check("Theorem 7(b),(c): F_2^%d, %d axis-diagonal structures with %d sets of lines, their common lines are the axis "
          "planes; lines common to all structures: %d" % (n, 2 ** n, 2 ** (n - 1), 1 if n == 1 else 0),
          (len(axis), len({lines[i] for i in axis}), frozenset.intersection(*(lines[i] for i in axis)) == axis_planes,
           len(frozenset.intersection(*lines))), (2 ** n, 2 ** (n - 1), True, 1 if n == 1 else 0))
    linear, permutations = generators(n)
    counts = []
    for group in (linear, permutations):
        maps = [on_vectors(h, n) for h in group]
        counts.append(sum(all(maps_lines(H, L) == L for H in maps) for L in set(lines)))
    expected = {1: (1, 1), 2: (2, 4), 3: (1, 2)}[n]
    check("Theorem 7(d): F_2^%d, sets of lines invariant under GL_n(2): %d, under S_n: %d" % ((n,) + expected),
          tuple(counts), expected)
    monoids = set()
    for i in axis:
        per_axis = []
        for k in range(n):
            part = (1 << k) | (1 << (k + n))
            per_axis.append([[0] * 4 ** n, [v & part for v in range(4 ** n)], [J[i][v & part] for v in range(4 ** n)],
                             [J[i][v & part] ^ (v & part) for v in range(4 ** n)]])
        maps = set()
        for choice in itertools.product(*per_axis):
            linear_part = [0] * 4 ** n
            for f in choice:
                linear_part = [x ^ y for x, y in zip(linear_part, f)]
            for w in range(4 ** n):
                maps.add(bytes(x ^ w for x in linear_part))
        monoids.add(frozenset(maps))
    check("Theorem 7(e): F_2^%d, the axiswise affine maps are the same %d maps for all axis-diagonal structures"
          % (n, 16 ** n), (len(monoids), {len(m) for m in monoids}), (1, {16 ** n}))
    if n == 3:
        kinds = sorted({lines[i]: i for i in axis}.values())
        pairs = list(itertools.combinations(kinds, 2))
        coordinate_planes = frozenset.intersection(*(planes[i] for i in axis))
        check("Corollary 8: the 4 axis-diagonal sets share pairwise 6 lines and 6 planes, all four share 3 and 3",
              ([len(lines[i] & lines[j]) for i, j in pairs], [len(planes[i] & planes[j]) for i, j in pairs],
               len(axis_planes), len(coordinate_planes)), ([6] * 6, [6] * 6, 3, 3))

        def cosets(subspaces):
            result = set()
            for m in subspaces:
                elements = [v for v in range(64) if m >> v & 1]
                result |= {subspace_mask([v ^ w for v in elements]) for w in range(64)}
            return result
        oblique_lines = {i: cosets(lines[i] - axis_planes) for i in kinds}
        oblique_planes = {i: cosets(planes[i] - coordinate_planes) for i in kinds}
        check("Corollary 8: each set has 288 oblique affine lines and 72 oblique affine planes; two sets share 48 and 12",
              ({len(x) for x in oblique_lines.values()}, {len(x) for x in oblique_planes.values()},
               {len(oblique_lines[i] & oblique_lines[j]) for i, j in pairs},
               {len(oblique_planes[i] & oblique_planes[j]) for i, j in pairs}), ({288}, {72}, {48}, {12}))

# n = 4: a set of lines is invariant under h exactly if J(hv) lies in {h(Jv), h(v+Jv)} for all v
n = 4
size = 2 ** n
half = []
for row in range(size):
    half.append([bin(row & x).count("1") & 1 for x in range(size)])


def apply_rows(rows, x):
    return sum(half[row][x] << i for i, row in enumerate(rows))


def structure_table(rows):
    """J_N from the formula, N given by its rows"""
    N = [apply_rows(rows, x) for x in range(size)]
    N2 = [N[y] for y in N]
    first = [N2[x] ^ x for x in range(size)]
    mixed = [N2[x] ^ N[x] ^ x for x in range(size)]
    return [(first[v & 15] ^ mixed[v >> 4]) | (mixed[v & 15] ^ N2[v >> 4]) << 4 for v in range(size * size)]


linear, permutations = generators(n)
linear = [on_vectors(h, n) for h in linear]
permutations = [on_vectors(h, n) for h in permutations]
invariant = {"S": set(), "GL": set()}
order = [1 << i for i in range(2 * n)] + [v for v in range(1, size * size) if v & (v - 1)]
for rows in itertools.product(range(size), repeat=n):
    # two quick necessary conditions on the diagonal are enough to discard most N before J is tabulated
    N = [apply_rows(rows, x) for x in (1, 2, 4, 8)]
    turned = permutations[0]
    if any((apply_rows(rows, turned[1 << i]) ^ turned[N[i]]) not in (0, turned[1 << i]) for i in range(4)):
        continue
    J = structure_table(rows)

    def stable(H):
        return all(J[H[v]] in (H[J[v]], H[v ^ J[v]]) for v in order)
    if all(stable(H) for H in permutations):
        invariant["S"].add(lines_of(J))
        if all(stable(H) for H in linear):
            invariant["GL"].add(lines_of(J))
check("Theorem 7(d): F_2^4, all 65536 matrices N: sets of lines invariant under GL_4(2): 1, under S_4: 2",
      (len(invariant["GL"]), len(invariant["S"])), (1, 2))

# ---------------------------------------------------------------------------
# Part 8  the labels of the book, n = 3
# ---------------------------------------------------------------------------

LABELS = (("38.24: r + (r+c)w", lambda r, c: r + 2 * (r ^ c), 0),
          ("38.27: c + (r+c)w", lambda r, c: c + 2 * (r ^ c), 1),
          ("38.50 and 38.58: c + rw", lambda r, c: c + 2 * r, 0))
S = M3F2
for name, label, N in LABELS:
    X = formula_J(S, S.one if N else S.zero, S.one, S.one)
    good = True
    for r in range(8):
        for c in range(8):
            u, v = image(S, X, r, c)
            for a, b, x, y in zip(S.points[r], S.points[c], S.points[u], S.points[v]):
                good &= label(x, y) == F4.mul[2][label(a, b)]
                if name.startswith("38.24") or name.startswith("38.27"):
                    z = label(a, b)
                    good &= label(b, a) == (F4.mul[z][z])
    check("label %s on every axis: multiplication by w is J_%d on all 64 pairs" % (name, N), good, True)
raw = [2 * g + p for g in (0, 1) for p in (0, 1)]
bridge = [2 * (g ^ p) + p for g in (0, 1) for p in (0, 1)]
check("38.27: the bridge 2(g+p)+p sends the raw digits 0,1,2,3 to 0,3,2,1, so the diagonal digits 0,3 go to 0,1",
      (raw, bridge), ([0, 1, 2, 3], [0, 3, 2, 1]))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
