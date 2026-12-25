#!/usr/bin/env python3
"""Exact finite checks for the note fano-plane-partitions-over-f4.md.

The 63 nonzero vectors of F_4^3 are split into three channels of 21.  Each channel
is the set of multiples of the seven nonzero vectors of a binary subspace, that is,
a Fano plane inside the projective plane PG(2,4).  Each line names the statement of
the note it tests:

  Thm 1-4      the channels, the forced weight-3 step, phases, axis permutations
  Thm 5, 6     pairs of disjoint Baer subplanes, the 960 partitions of PG(2,4)
  Cor 7        number of subplanes disjoint from a given one, for q = 2 and 3
  Thm 8, 9     the nine binary subspaces and the field with eight elements
  Thm 10, 11   all dimensions, largest disjoint families, their complement
  Thm 12       a partition of PG(4,4) that does not come from a field
  Section 4    the nine seven-voxel chairs of the 4 x 4 x 4 board

Elements of F_4 are 0, 1, 2 = omega, 3 = omega^2 with addition xor.  Elements of
F_9 are a + 3b for a + bi with i^2 = -1.  Subsets of a projective space are stored
as bit masks.  All arithmetic is exact and nothing is random.

Standard library only, no input files.  Exit status 1 if any check fails.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd
import sys

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print(f"ok   {claim}")
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}")
    sys.stdout.flush()


# ------------------------------------------------------------------ small fields

class Field:
    """A field with tables; the bar is the automorphism of order 2."""

    def __init__(self, size, add, mul, bar):
        self.size = size
        R = range(size)
        self.add = [[add(a, b) for b in R] for a in R]
        self.mul = [[mul(a, b) for b in R] for a in R]
        self.bar = [bar(a) for a in R]
        self.neg = [self.add[a].index(0) for a in R]
        self.inv = [None] + [self.mul[a].index(1) for a in range(1, size)]

    def vadd(self, u, v):
        return tuple(self.add[a][b] for a, b in zip(u, v))

    def vmul(self, c, v):
        return tuple(self.mul[c][a] for a in v)

    def vbar(self, v):
        return tuple(self.bar[a] for a in v)

    def comb(self, coeffs, vectors):
        s = (0,) * len(vectors[0])
        for c, v in zip(coeffs, vectors):
            if c:
                s = self.vadd(s, self.vmul(c, v))
        return s

    def point(self, v):
        """The multiple of v whose first nonzero coordinate is 1."""
        return self.vmul(self.inv[next(a for a in v if a)], v)

    # a linear map is stored as the tuple of the images of the basis vectors
    def compose(self, A, B):
        return tuple(self.comb(b, A) for b in B)

    def det(self, A):
        s = 0
        for p in permutations(range(3)):
            t = self.mul[self.mul[A[0][p[0]]][A[1][p[1]]]][A[2][p[2]]]
            odd = sum(p[i] > p[j] for i, j in combinations(range(3), 2)) % 2
            s = self.add[s][self.neg[t] if odd else t]
        return s

    def inverse(self, A):
        """Inverse of a 3 x 3 matrix by cofactors."""
        d, out = self.inv[self.det(A)], []
        for i in range(3):
            row = []
            for j in range(3):
                a, b = [r for r in range(3) if r != j]
                u, v = [r for r in range(3) if r != i]
                m = self.add[self.mul[A[a][u]][A[b][v]]][self.neg[self.mul[A[a][v]][A[b][u]]]]
                row.append(self.mul[d][m if (i + j) % 2 == 0 else self.neg[m]])
            out.append(tuple(row))
        return tuple(out)


class Space:
    """Points of PG(n-1, F) with masks of point sets and point permutations."""

    def __init__(self, F, n):
        self.F, self.n = F, n
        self.points = sorted({F.point(v) for v in product(range(F.size), repeat=n) if any(v)})
        self.index = {p: i for i, p in enumerate(self.points)}
        self.full = (1 << len(self.points)) - 1
        self.unit = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))

    def mask(self, vectors):
        m = 0
        for v in vectors:
            if any(v):
                m |= 1 << self.index[self.F.point(v)]
        return m

    def perm(self, f):
        return [self.index[self.F.point(f(p))] for p in self.points]

    def linear(self, A):
        return self.perm(lambda v: self.F.comb(v, A))


def move(perm, mask):
    out = 0
    while mask:
        low = mask & -mask
        out |= 1 << perm[low.bit_length() - 1]
        mask ^= low
    return out


def orbit(start, maps):
    seen, todo = {start}, [start]
    while todo:
        x = todo.pop()
        for f in maps:
            y = f(x)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


F4 = Field(4, lambda a, b: a ^ b,
           lambda a, b: 0 if a == 0 or b == 0 else (a + b - 2) % 3 + 1,
           lambda a: [0, 1, 3, 2][a])
F9 = Field(9, lambda a, b: (a + b) % 3 + 3 * ((a // 3 + b // 3) % 3),
           lambda a, b: ((a % 3) * (b % 3) - (a // 3) * (b // 3)) % 3
           + 3 * (((a % 3) * (b // 3) + (a // 3) * (b % 3)) % 3),
           lambda a: a % 3 + 3 * (-(a // 3) % 3))
for F, q in ((F4, 2), (F9, 3)):
    R = range(q * q)
    check(f"tables of F_{q * q}: distributive, bar is x -> x^{q} and additive",
          all(F.mul[a][F.add[b][c]] == F.add[F.mul[a][b]][F.mul[a][c]] for a in R for b in R for c in R)
          and all(F.bar[F.add[a][b]] == F.add[F.bar[a]][F.bar[b]] for a in R for b in R)
          and all(F.bar[a] == (F.mul[a][a] if q == 2 else F.mul[a][F.mul[a][a]]) for a in R))

# ------------------------------------------------------------- the three channels

P2 = Space(F4, 3)
V = list(product(range(4), repeat=3))
VX = [v for v in V if any(v)]
weight = lambda v: sum(a > 0 for a in v)
coordinate_product = lambda v: F4.mul[F4.mul[v[0]][v[1]]][v[2]]
POWER = [1, 2, 3]                                   # omega^0, omega^1, omega^2

channel, origin = [set(), set(), set()], []
for w in range(64):
    d = tuple((w >> 2 * i & 3) ^ 2 for i in range(3))
    if weight(d) == 0:
        origin.append(w)
    elif weight(d) == 1:
        channel[next(i for i in range(3) if d[i])].add(d)
    elif weight(d) == 2:
        channel[d.index(0)].add(d)
    else:
        channel[sum(d) % 3].add(d)
state = lambda d: sum((a ^ 2) << 2 * i for i, a in enumerate(d))
A = [{v for v in VX if (weight(v) == 1 and v[k]) or (weight(v) == 2 and not v[k])} for k in range(3)]
T = {c: {v for v in VX if coordinate_product(v) == c} for c in (1, 2, 3)}

check("channels: 42 is the only state with offset 0", origin, [42])
check("channels: weight-1 states as listed in the book",
      [sorted(state(d) for d in c if weight(d) == 1) for c in channel],
      [[40, 41, 43], [34, 38, 46], [10, 26, 58]])
check("channels: three disjoint sets of 21 states", ([len(c) for c in channel], len(set().union(*channel))), ([21] * 3, 63))
check("channels: Ch_k = A_k u T_c with c = omega^k", channel, [A[k] | T[POWER[k]] for k in range(3)])
check("PG(2,4) has 21 points", len(P2.points), 21)


def binary_span(vectors):
    S = {(0,) * len(vectors[0])}
    for v in vectors:
        if v not in S:
            S |= {F4.vadd(s, v) for s in S}
    return frozenset(S)


def wform(i, j, k, c):
    out = set()
    for a in (0, 1):
        for u in range(4):
            v = [0] * 3
            v[k], v[i], v[j] = a, u, F4.mul[c][F4.bar[u]]
            out.add(tuple(v))
    return frozenset(out)


phases = lambda S: {F4.vmul(l, v) for l in (1, 2, 3) for v in S if any(v)}
bases = [b for b in product(VX, repeat=3) if F4.det(b)]
forms = {binary_span(b) for b in bases}
check("|GL_3(4)| = 181440, 1080 binary forms of F_4^3", (len(bases), len(forms)), (181440, 1080))
check("Thm 1: W(k,c) is a form and its multiples are A_k u T_c, all 18 presentations",
      all(wform(i, j, k, c) in forms and phases(wform(i, j, k, c)) == A[k] | T[c]
          for i, j, k in permutations(range(3)) for c in (1, 2, 3)))
W = [wform((k + 1) % 3, (k + 2) % 3, k, POWER[k]) for k in range(3)]
nine = [frozenset(F4.vmul(l, v) for v in W[k]) for k in range(3) for l in (1, 2, 3)]
check("Thm 1: the nine sets W_i minus 0 are disjoint and cover the 63 states",
      sorted(v for S in nine for v in S if any(v)), sorted(VX))
fano = {P2.mask(S) for S in forms}
book = frozenset(P2.mask(c) for c in channel)
check("360 Fano subplanes, 7 points each", (len(fano), {f.bit_count() for f in fano}), (360, {7}))
check("Thm 1: the channels are three disjoint Fano subplanes covering PG(2,4)",
      (book <= fano, len(book), sum(book)), (True, 3, P2.full))

# ------------------------------------------------------ the weight-3 step is forced

heavy = [p for p in P2.points if all(p)]
AM = [P2.mask(a) for a in A]
TM = {c: P2.mask(t) for c, t in T.items()}
for k in range(3):
    good = {P2.mask(s) for s in combinations(heavy, 3) if AM[k] | P2.mask(s) in fano}
    check(f"Thm 2: axis {k}: of the 84 triples exactly the three level sets complete A_{k}", good, set(TM.values()))
total, three, two = 0, [], []
for s0 in combinations(heavy, 3):
    rest = [p for p in heavy if p not in s0]
    for s1 in combinations(rest, 3):
        s = [P2.mask(x) for x in (s0, s1, [p for p in rest if p not in s1])]
        n = sum(AM[k] | s[k] in fano for k in range(3))
        total += 1
        if n >= 2:
            two.append(tuple(s))
        if n == 3:
            three.append(tuple(s))
check("Thm 2: 1680 labelled splittings, 6 with three Fano channels", (total, len(three)), (1680, 6))
check("Thm 2: they are the level sets in any order", set(three), set(permutations(TM.values())))
check("Thm 2: two Fano channels force the third", two, three)
axis = {s: P2.perm(lambda v, s=s: tuple(v[s.index(i)] for i in range(3))) for s in permutations(range(3))}
image = lambda perm, part: frozenset(move(perm, f) for f in part)
six = {frozenset(AM[k] | t[k] for k in range(3)) for t in three}
check("Thm 2: the axis permutations act simply transitively on the six",
      all({image(p, part) for p in axis.values()} == six for part in six) and len(six) == 6)

# ----------------------------------------------------- partitions and invariance

partitions, partners = set(), set()
closed = True
for f in fano:
    n = 0
    for h in fano:
        if not f & h:
            n += 1
            rest = P2.full ^ f ^ h
            closed = closed and rest in fano
            partitions.add(frozenset((f, h, rest)))
    partners.add(n)
check("Thm 6: the complement of two disjoint Fano subplanes is Fano", closed)
check("Thm 6, Cor 7: every Fano subplane is disjoint from exactly 16 others", partners, {16})
check("Thm 6: exactly 960 partitions of PG(2,4) into three Fano subplanes", len(partitions), 960)
check("Thm 6: every Fano subplane lies in 8 partitions", set(Counter(f for p in partitions for f in p).values()), {8})
phase = P2.linear(((1, 0, 0), (0, 2, 0), (0, 0, 3)))
check("Thm 3: diag(1,w,w^2) fixes exactly the nine subplanes A_k u T_c",
      {f for f in fano if move(phase, f) == f}, {AM[k] | TM[c] for k in range(3) for c in (1, 2, 3)})
check("Thm 3: it fixes exactly the six partitions of Theorem 2", {p for p in partitions if image(phase, p) == p}, six)
check("Remark: the axis transpositions fix no partition, each 3-cycle fixes six",
      [sum(image(axis[s], p) == p for p in partitions) for s in permutations(range(3))], [960, 0, 0, 6, 6, 0])
check("Thm 2: no axis permutation except the identity preserves the book's partition",
      [s for s in axis if image(axis[s], book) == book], [(0, 1, 2)])

# ------------------------------------------------------------ twisted axis symmetry


def monomial(s, d, v):
    out = [0] * 3
    for k in range(3):
        out[s[k]] = F4.mul[d[s[k]]][v[k]]
    return tuple(out)


count, agree_first, agree_last, only = Counter(), True, True, True
channel_sets = [frozenset(c) for c in channel]
for s in permutations(range(3)):
    for d in product((1, 2, 3), repeat=3):
        t = POWER.index(coordinate_product(d))
        maps = {"linear": lambda v: monomial(s, d, v),
                "first": lambda v: monomial(s, d, F4.vbar(v)),
                "last": lambda v: F4.vbar(monomial(s, d, v))}
        rule = {"linear": all(s[k] == (k + t) % 3 for k in range(3)),
                "first": all(s[k] == (-k + t) % 3 for k in range(3)),
                "last": all(s[k] == (-k - t) % 3 for k in range(3))}
        for name, f in maps.items():
            im = [frozenset(map(f, c)) for c in channel_sets]
            hit = all(im[k] == channel_sets[s[k]] for k in range(3))
            only = only and hit == (set(im) == set(channel_sets))
            if name == "last":
                agree_last = agree_last and hit == rule[name]
            else:
                agree_first = agree_first and hit == rule[name]
                count[name, s] += hit
check("Thm 4: criterion for all 324 maps d P_s and d P_s kappa (conjugation first)", agree_first)
check("Thm 4: with conjugation applied last the condition is det d = w^(-t)", agree_last)
check("Thm 4: a monomial map that preserves the partition moves channels as it moves axes", only)
check("Thm 4: 27 linear maps over the rotations, 27 with conjugation over the transpositions",
      {key: n for key, n in count.items() if n},
      {**{("linear", s): 9 for s in ((0, 1, 2), (1, 2, 0), (2, 0, 1))},
       **{("first", s): 9 for s in ((0, 2, 1), (1, 0, 2), (2, 1, 0))}})

# --------------------------------------------------------- the hidden field, q = 2

I3 = P2.unit
s0 = lambda v: (F4.bar[v[0]], F4.bar[v[2]], F4.bar[v[1]])
s1 = lambda v: (F4.mul[2][F4.bar[v[2]]], F4.bar[v[1]], F4.mul[2][F4.bar[v[0]]])
g_map = lambda v: (F4.mul[2][v[1]], v[2], F4.mul[2][v[0]])
g = tuple(map(g_map, I3))
check("Baer involutions of the book's W_0 and W_1", ({v for v in V if s0(v) == v}, {v for v in V if s1(v) == v}), (set(W[0]), set(W[1])))
check("their product is g(x,y,z) = (w y, z, w x)", [s1(s0(v)) for v in V], [g_map(v) for v in V])
g2 = F4.compose(g, g)
check("g^3 = w^2", F4.compose(g, g2), tuple(F4.vmul(3, e) for e in I3))
KF = {tuple(F4.comb(c, (I3[i], g[i], g2[i])) for i in range(3)) for c in product(range(4), repeat=3)}
KX = [X for X in KF if any(map(any, X))]


def order(X):
    n, Y = 1, X
    while Y != I3:
        Y, n = F4.compose(Y, X), n + 1
    return n


check("F_4[g] has 64 elements, is closed under products, and has no singular nonzero element",
      (len(KF), all(F4.compose(X, Y) in KF for X in KX for Y in KX), all(F4.det(X) for X in KX)), (64, True, True))
check("its unit group is cyclic of order 63", Counter(map(order, KX))[63], 36)
check("Thm 6: K^x is regular on the 63 states", len({F4.comb((1, 0, 0), X) for X in KX}), 63)
nine_orbit = [W[0]]
for _ in range(8):
    nine_orbit.append(frozenset(map(g_map, nine_orbit[-1])))
check("g sends Ch_k to Ch_(k-1) and permutes the nine W_i in one 9-cycle",
      ([frozenset(map(g_map, c)) == channel_sets[k - 1] for k, c in enumerate(channel_sets)], set(nine_orbit)),
      ([True] * 3, set(nine)))

label = {v: k for k, c in enumerate(channel) for v in c}


def preserves(B, conj):
    """Does v -> B(v), or v -> B(bar v), permute the channels?"""
    to = [None] * 3
    for v, k in label.items():
        m = label[F4.comb(F4.vbar(v) if conj else v, B)]
        if to[k] is None:
            to[k] = m
        elif to[k] != m:
            return False
    return True


stabiliser = [B for B in bases if preserves(B, False)]
semilinear = sum(preserves(B, True) for B in bases)
check("Thm 6: stabiliser of the book's partition: 189 in GL_3(4), 189 more with conjugation",
      (len(stabiliser), semilinear), (189, 189))
check("Thm 6: it contains exactly 36 elements of order 63", Counter(map(order, stabiliser))[63], 36)
# B g = k B with B = (b0, b1, b2) as images of e0, e1, e2: g e0 = w e2, g e2 = e1, g e1 = w e0
normaliser = set()
for k in KX:
    for b0 in VX:
        b2 = F4.vmul(3, F4.comb(b0, k))
        b1 = F4.comb(b2, k)
        if F4.vmul(2, b0) == F4.comb(b1, k) and F4.det((b0, b1, b2)):
            normaliser.add((b0, b1, b2))
check("Thm 6: the stabiliser is the normaliser of K^x", normaliser, set(stabiliser))
generators = [P2.linear(M) for M in (((2, 0, 0), (0, 1, 0), (0, 0, 1)), ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
                                    ((1, 1, 0), (0, 1, 0), (0, 0, 1)))]
check("Thm 6: the 960 partitions form one orbit", orbit(book, [lambda p, h=h: image(h, p) for h in generators]), partitions)

# --------------------------------------------------- the nine subspaces and F_8

pack = lambda v: sum(a << 2 * i for i, a in enumerate(v))
NINE = [frozenset(map(pack, S)) for S in nine]


def basis(vectors):
    out, span = [], {0}
    for x in sorted(vectors):
        if x not in span:
            out.append(x)
            span |= {x ^ s for s in span}
    return out


def stable_maps(subspaces, m):
    """Basis of {A : A U <= U for all U}, matrices over F_2 as m*m-bit integers."""
    pivots = {}
    for U in subspaces:
        B = basis(U)
        for f in basis(f for f in range(1, 1 << m) if all((f & b).bit_count() % 2 == 0 for b in B)):
            for b in B:                                             # f(A b) = 0
                row = sum(b << m * r for r in range(m) if f >> r & 1)
                while row and row.bit_length() - 1 in pivots:
                    row ^= pivots[row.bit_length() - 1]
                if row:
                    pivots[row.bit_length() - 1] = row
    for p in sorted(pivots):                                        # reduce fully
        for r in pivots:
            if r != p and pivots[r] >> p & 1:
                pivots[r] ^= pivots[p]
    free = [i for i in range(m * m) if i not in pivots]
    return [1 << i | sum(1 << p for p, row in pivots.items() if row >> i & 1) for i in free]


def columns(M, m):
    """Images of the unit vectors under the matrix M."""
    return tuple(sum((M >> m * r + c & 1) << r for r in range(m)) for c in range(m))


for size, dim in ((1, 27), (2, 18), (3, 9), (4, 3), (9, 3)):
    check(f"Thm 8: maps preserving {size} of the nine subspaces: dimension {dim} for every choice",
          {len(stable_maps(c, 6)) for c in combinations(NINE, size)}, {dim})
for triple in ((0, 1, 2), (0, 3, 6), (1, 4, 8)):
    span = [0]
    for M in stable_maps([NINE[i] for i in triple], 6):
        span += [M ^ s for s in span]
    check(f"Thm 8: subspaces {triple}: ranks 0, 2, 4, 6 occur 1, 49, 294, 168 times, as in M_3(F_2) acting twice",
          Counter(len(basis(columns(M, 6))) for M in span), {0: 1, 2: 49, 4: 294, 6: 168})
f8 = [0]
for M in stable_maps(NINE, 6):
    f8 += [M ^ s for s in f8]


def apply2(C, x):
    """The matrix over F_2 with columns C applied to the bit vector x."""
    y = 0
    for c, col in enumerate(C):
        if x >> c & 1:
            y ^= col
    return y


f8 = {columns(M, 6) for M in f8}
unit6 = [(1 << i % 2) for i in range(6)]
K6 = {tuple(pack(F4.comb(tuple(unit6[c] if i == c // 2 else 0 for i in range(3)), X)) for c in range(6)) for X in KF}
check("Thm 8: the 8 maps preserving all nine subspaces lie in K and form its subfield with 8 elements",
      (len(f8), f8 <= K6, all(tuple(apply2(a, x) for x in b) in f8 for a in f8 for b in f8)), (8, True, True))

# all F_2-linear bijections that permute the nine subspaces, by search
where = {x: i for i, S in enumerate(NINE) for x in S if x}
B0, B1 = basis(NINE[0]), basis(NINE[1])
span6 = lambda b: [apply2(b, m) for m in range(1 << len(b))]
code = {x: m for m, x in enumerate(span6(B0 + B1))}
tests = [[code[x] for x in S if x] for S in NINE[2:]]
frames = [[span6(t) for t in permutations([x for x in S if x], 3) if t[0] ^ t[1] != t[2]] for S in NINE]
image_group = Counter()
for i, j in permutations(range(9), 2):
    for a in frames[i]:
        for b in frames[j]:
            p = [i, j]
            for test in tests:
                hits = iter(test)
                m = next(hits)
                to = where[a[m & 7] ^ b[m >> 3]]
                if any(where[a[m & 7] ^ b[m >> 3]] != to for m in hits):
                    break
                p.append(to)
            else:
                image_group[tuple(p)] += 1
check("Thm 9: 10584 linear bijections permute the nine subspaces, 7 for each of 1512 permutations",
      (sum(image_group.values()), len(image_group), set(image_group.values())), (10584, 1512, {7}))
after = lambda p, r: tuple(p[i] for i in r)
ident = tuple(range(9))
free3 = [p for p in image_group if all(p[i] != i for i in range(9)) and after(p, after(p, p)) == ident]
check("Thm 9: 56 of them have order 3 and no fixed subspace; two that commute generate the same Z_3",
      (len(free3), all(r in (p, after(p, p)) for p in free3 for r in free3 if after(p, r) == after(r, p))), (56, True))

# ------------------------------------------------ pairs of Baer subplanes, q = 3

P9 = Space(F9, 3)
start = (P9.mask(v for v in product(range(3), repeat=3)), P9.unit)
gens = [((4, 0, 0), (0, 1, 0), (0, 0, 1)), ((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((1, 1, 0), (0, 1, 0), (0, 0, 1))]
gen_perms = [(P9.linear(M), M) for M in gens]
baer, todo = {start[0]: P9.unit}, [start[0]]        # subplane -> matrix that maps the standard one to it
while todo:
    m = todo.pop()
    for p, M in gen_perms:
        n = move(p, m)
        if n not in baer:
            baer[n] = F9.compose(M, baer[m])
            todo.append(n)
base = start[0]
far = [m for m in baer if not m & base]
check("PG(2,9): 7560 Baer subplanes", len(baer), 7560)
check("Cor 7, q = 3: 864 of them are disjoint from the standard one", len(far), 864)


def product_of_involutions(m):
    """g = s_1 s_0 as a matrix: s_0 is the bar, s_1 = M bar M^-1."""
    M = baer[m]
    return F9.compose(M, F9.inverse(tuple(F9.vbar(v) for v in M)))


def has_eigenvalue(G):
    return any(F9.det(tuple(tuple(F9.add[G[i][j]][F9.neg[l]] if i == j else G[i][j] for j in range(3))
                            for i in range(3))) == 0 for l in range(1, 9))


check("Thm 5, q = 3: a subplane meets the standard one exactly if s_1 s_0 has an eigenvalue in F_9 (all 7560)",
      all(has_eigenvalue(product_of_involutions(m)) == bool(m & base) for m in baer))
field_part = {}
for m in far:
    p = P9.linear(product_of_involutions(m))
    field_part[m] = orbit(base, [lambda x, p=p: move(p, x)])
check("Thm 5, q = 3: for each of the 864 the orbit under s_1 s_0 consists of 7 disjoint subplanes, one of them the given one",
      all(m in O and len(O) == 7 and sum(O) == P9.full for m, O in field_part.items()))


def exact_covers(done, candidates):
    if done == P9.full:
        return [[]]
    low = ~done & P9.full
    low &= -low
    return [[m] + r for m in candidates if m & low
            for r in exact_covers(done | m, [x for x in candidates if not x & m])]


def commuting(part):
    """Do the products s_i s_0 commute?  This characterises partitions that come from a field."""
    ps = [P9.linear(product_of_involutions(m)) for m in part if m != base]
    return all([p[i] for i in r] == [r[i] for i in p] for p, r in combinations(ps, 2))


stab_gens = [P9.linear(M) for M in (((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((2, 0, 0), (0, 1, 0), (0, 0, 1)))]
left, orbits3 = set(far), []
while left:
    O = orbit(min(left), [lambda x, p=p: move(p, x) for p in stab_gens])
    orbits3.append(O)
    left -= O
check("PG(2,9): PGL_3(3) has two orbits of 432 on the 864 subplanes", sorted(map(len, orbits3)), [432, 432])
for n, O in enumerate(orbits3, 1):
    m = min(O)
    covers = [frozenset([base, m] + r) for r in exact_covers(base | m, [x for x in far if not x & m])]
    check(f"PG(2,9), orbit {n}: the pair lies in 27 partitions, one of them from a field, the orbit under s_1 s_0",
          (len(covers), [c for c in covers if commuting(c)]), (27, [frozenset(field_part[m])]))

# --------------------------------------------------------------- all dimensions

prime_power = lambda q: len([p for p in range(2, q + 1) if q % p == 0 and all(p % r for r in range(2, p))]) == 1
bad = [(q, m, n) for q in range(2, 33) if prime_power(q) for m in range(1, 13) for n in range(1, 13)
       if ((q ** (m * n) - 1) * (q - 1) % ((q ** m - 1) * (q ** n - 1)) == 0) != (gcd(m, n) == 1)]
check("Thm 10: (q^m-1)(q^n-1) divides (q^(mn)-1)(q-1) iff gcd(m,n) = 1, prime powers q <= 32, m,n <= 12", bad, [])
check("Cor 13(a): (8^K+1)/3 is an integer iff K is odd and equals 3 only for K = 1 (K < 100)",
      ([K for K in range(1, 100) if (8 ** K + 1) % 3 == 0], [K for K in range(1, 100) if 8 ** K + 1 == 9]),
      (list(range(1, 100, 2)), [1]))

PRIMITIVE = {2: 0b111, 4: 0b10011, 6: 0b1000011, 8: 0b100011101, 10: 0b10000001001, 12: 0b1000001010011,
             14: 0b100010001000011, 15: 0b1000000000000011}


def binary_field(d):
    """Powers of a root of the listed polynomial and their logarithms."""
    exp, log, x = [], {}, 1
    for i in range((1 << d) - 1):
        exp.append(x)
        log[x] = i
        x <<= 1
        if x >> d:
            x ^= PRIMITIVE[d]
    return exp, log


def rank(vectors):
    piv = {}
    for v in vectors:
        while v and v.bit_length() in piv:
            v ^= piv[v.bit_length()]
        if v:
            piv[v.bit_length()] = v
    return len(piv)


check("the listed polynomials are primitive", all(len(binary_field(d)[1]) == (1 << d) - 1 for d in PRIMITIVE))
for m, n in ((2, 1), (2, 3), (2, 5), (2, 7), (3, 2), (3, 4), (3, 5), (4, 3), (5, 2), (5, 3)):
    exp, log = binary_field(m * n)
    Q, e_step, k_step = (1 << m * n) - 1, ((1 << m * n) - 1) // ((1 << m) - 1), ((1 << m * n) - 1) // ((1 << n) - 1)
    sub = [exp[k_step * i] for i in range((1 << n) - 1)]
    spans = rank(sub) == n and rank(exp[(log[x] + e_step * j) % Q] for x in basis(sub) for j in range((1 << m) - 1)) == m * n
    covered = Counter(frozenset((k_step * i + r) % e_step for i in range((1 << n) - 1)) for r in range(e_step))
    number = Q // (((1 << m) - 1) * ((1 << n) - 1))
    check(f"Thm 10: PG({n - 1},{1 << m}) is a disjoint union of {number} cop{'y' if number == 1 else 'ies'} of PG({n - 1},2)",
          (spans, len(covered), sum(map(len, covered)), {len(c) for c in covered}), (True, number, e_step, {(1 << n) - 1}))

for n in (2, 4, 6, 8):
    exp, log = binary_field(n)
    Q = (1 << n) - 1
    graph = lambda c: [(x, exp[(c + 2 * log[x]) % Q]) for x in exp]
    copies = Counter()
    seen = Counter()
    additive = True
    for c in range(Q):
        S = graph(c)
        copies[c % (Q // 3)] += 1
        seen.update(S)
        val = dict(S)
        additive = additive and all(val[1 << i] ^ val[x] == val.get((1 << i) ^ x, 0) for i in range(n) for x in exp)
    number = (2 ** n - 1) // 3
    check(f"Thm 11: n = {n}: the graphs (x, c x^2) give {number} disjoint cop{'y' if number == 1 else 'ies'} of PG({n - 1},2) in PG({n - 1},4); "
          f"the {2 * Q // 3} points with a zero half are left",
          (additive, len(copies), set(copies.values()), len(seen) == Q * Q, set(seen.values())), (True, number, {3}, True, {1}))
check("Cor 13(b): 4095 = 21 * 189 + 126 and 21 * 189 = 63^2", (21 * 189 + 126, 21 * 189), (4095, 63 ** 2))

# the count behind the proof of Theorem 11(c): sums of two uncovered vectors, n = 2 and 4
for n in (2, 4):
    N = 1 << n
    hole = [x for x in range(1, N)] + [x << n for x in range(1, N)]
    sums = Counter(x ^ y for x in hole for y in hole)
    inside = set(hole)
    check(f"Thm 11(c): n = {n}: an uncovered vector is a sum of two uncovered ones in {N - 2} ways, a covered one in 2",
          ({sums[u] for u in range(1, N * N) if u in inside}, {sums[u] for u in range(1, N * N) if u not in inside}),
          ({N - 2}, {2}))

# every largest family in PG(3,4)
P3 = Space(F4, 4)
gens4 = [((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 0, 0, 0)), ((1, 1, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)),
         ((2, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
perms4 = [P3.linear(M) for M in gens4]
first = P3.mask(product((0, 1), repeat=4))
solids = orbit(first, [lambda x, p=p: move(p, x) for p in perms4])
rest1 = sorted(s for s in solids if not s & first)
second_orbit = orbit(rest1[0], [lambda x, p=p: move(p, x) for p in perms4[:2]])
check("PG(3,4): 48960 copies of PG(3,2), 1344 disjoint from a given one, and PGL_4(2) permutes these transitively",
      (len(solids), len(rest1), second_orbit == set(rest1)), (48960, 1344, True))


def line(a, b):
    return P3.mask(F4.comb((s, t), (P3.points[a], P3.points[b])) for s in range(4) for t in range(4))


def two_skew_lines(hole):
    pts = [i for i in range(85) if hole >> i & 1]
    lines = {l for l in (line(a, b) for a, b in combinations(pts, 2)) if l & ~hole == 0}
    return len(pts) == 10 and len(lines) == 2 and sum(lines) == hole


second = rest1[0]
rest2 = [s for s in rest1 if not s & second]
families = [(a, b, c) for a, b, c in combinations(rest2, 3) if not (a & b or a & c or b & c)]
check("PG(3,4): 23 copies are disjoint from both members of a disjoint pair, and exactly one family of 5 contains the pair",
      (len(rest2), len(families)), (23, 1))
check("Thm 11: that family leaves exactly two skew lines, so all largest families in PG(3,4) do",
      [two_skew_lines(P3.full ^ first ^ second ^ a ^ b ^ c) for a, b, c in families], [True])

# ----------------------------------------- a partition of PG(4,4) without a field

exp, log = binary_field(10)
norm_class = [None] + [log[x] % 31 for x in range(1, 1024)]
W5 = {0}
for e in (0, 4, 202, 280, 212):
    W5 |= {x ^ exp[e] for x in W5}
exponents = sorted(log[x] for x in W5 if x)
check("Thm 12: exponents of the 31 nonzero elements of W, as printed in the note", exponents,
      [0, 4, 135, 136, 169, 180, 182, 188, 202, 205, 212, 268, 280, 308, 334, 369,
       433, 442, 483, 499, 532, 565, 580, 598, 692, 697, 730, 757, 796, 829, 936])
check("Thm 12: they are different modulo 31", sorted(e % 31 for e in exponents), list(range(31)))
times = lambda e, S: frozenset(exp[(log[x] + e) % 1023] for x in S if x)
members = [times(31 * j, W5) for j in range(33)]
check("Thm 12: the 33 multiples of W minus 0 by 33rd roots of unity are disjoint and cover F_1024^x",
      Counter(x for S in members for x in S), Counter(exp))
copies5 = {frozenset(log[x] % 341 for x in S) for S in members}
check("Thm 12: they give 11 disjoint copies of PG(4,2) covering the 341 points of PG(4,4)",
      (len(copies5), {len(c) for c in copies5}, len(set().union(*copies5))), (11, {31}, 341))
check("Thm 12: maps preserving the 33 subspaces: dimension 1", len(stable_maps(members, 10)), 1)
F32 = {exp[33 * i] for i in range(31)}
check("Thm 12: for W = F_32 the dimension is 5", len(stable_maps([times(31 * j, F32) for j in range(33)], 10)), 5)


def injective_subspaces():
    """All 5-dimensional binary subspaces of F_1024 that contain 1 and on which x -> x^33 is injective."""
    found = set()

    def extend(S, used, candidates):
        if len(S) == 32:
            found.add(frozenset(S))
            return
        free = next(i for i in range(31) if not used >> i & 1)
        for v in candidates:
            if norm_class[v] == free:
                u = used
                for s in S:
                    bit = 1 << norm_class[v ^ s]
                    if u & bit:
                        break
                    u |= bit
                else:
                    T2 = S + [v ^ s for s in S]
                    extend(T2, u, [x for x in candidates if not u >> norm_class[x] & 1])

    extend([0, 1], 1 << norm_class[1], [x for x in range(2, 1024) if norm_class[x] != norm_class[1]])
    return found


found = injective_subspaces()
check("Thm 12: 63 binary subspaces of dimension 5 contain 1 and have different norms; one of them is F_32",
      (len(found), frozenset(F32 | {0}) in found, frozenset(W5) in found), (63, True, True))

# ------------------------------------------------- the nine chairs of the board

bit = lambda x, y, z: x + 4 * y + 16 * z
cube = lambda lo: {tuple(l + d for l, d in zip(lo, e)) for e in product((0, 1), repeat=3)}
chairs = {"centre": cube((1, 1, 1)) - {(2, 2, 2)}, "collar": cube((2, 2, 2)) - {(2, 2, 2)}}
for m in range(7):
    e = (m & 1, m >> 1 & 1, m >> 2)
    chairs[f"arm {m}"] = cube(tuple(2 * a for a in e)) - {tuple(1 + a for a in e)}
masks = {name: sum(1 << bit(*v) for v in S) for name, S in chairs.items()}
check("Section 4: nine chairs of 7 voxels tile the board without voxel 42",
      (sum(masks.values()), {m.bit_count() for m in masks.values()}), ((1 << 64) - 1 - (1 << 42), {7}))
offsets = {name: {tuple(a ^ 2 for a in v) for v in S} for name, S in chairs.items()}
closed_sets = [n for n, S in offsets.items() if all(F4.vadd(a, b) in S | {(0, 0, 0)} for a in S for b in S)]
check("Section 4: only the centre and the collar have the form U minus 0 with U a binary subspace", closed_sets, ["centre", "collar"])
check("Section 4: these two lie over the same Fano subplane, which is not a channel",
      (P2.mask(offsets["centre"]) == P2.mask(offsets["collar"]), P2.mask(offsets["collar"]) in fano, P2.mask(offsets["collar"]) in book),
      (True, True, False))
X21 = masks["arm 1"] | masks["arm 6"] | masks["arm 0"]
Y21 = masks["arm 2"] | masks["arm 5"] | masks["centre"]
Z21 = masks["arm 4"] | masks["arm 3"] | masks["collar"]
check("Section 4: the three bundles are the masks of equation (38.50.2)", [hex(m) for m in (X21, Y21, Z21)],
      ["0x33003100009f00ff", "0xcc02ec37603300", "0xcc33c813c800cc00"])
turn = lambda w: state(F4.vmul(2, tuple((w >> 2 * i & 3) ^ 2 for i in range(3))))
check("Section 4: the phase sends voxel 0 in the X bundle to voxel 21 in the Y bundle",
      (turn(0), X21 & 1, Y21 >> 21 & 1), (21, 1, 1))

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
