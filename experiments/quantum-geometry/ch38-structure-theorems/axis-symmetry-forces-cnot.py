"""Finite replay for axis-symmetry-forces-cnot.md.

Let V = F_2^n + F_2^n with elements (g, p).  The axis i carries the digit 2 g_i + p_i.

  Delta     the pairs (g, g), that is, all digits are 0 or 3
  Q         the pairs (0, p), that is, all digits are 0 or 1
  bridge    a linear map L on V with L^2 = 1 and L(Delta) = Q
  L_A       the block matrix [[A, A], [A + A^-1, A]] for an invertible n x n matrix A over F_2
  CNOT      (g, p) -> (g + p, p) on every axis, equal to L_1
  R(G)      the ring of all n x n matrices over F_2 that commute with a group G of permutations of
            the axes.  It has the orbital matrices as a basis: the 0/1 matrices of the orbits of G
            on ordered pairs of axes.

A group G forces CNOT if CNOT is the only bridge that commutes with G.

  Part 1  Theorem 1: the bridges, all bridges found by search
  Part 2  Theorem 2: 2-transitive groups, other rings
  Part 3  Theorem 3: which groups of axes force CNOT
  Part 4  Theorem 4: conditions without symmetry
  Part 5  Theorem 5: maps that act axis by axis, not assumed linear
  Part 6  Theorem 6: what the hypotheses do
  Part 7  section 38.27.1 of the book

An F_2 matrix is a tuple of rows, a row is a bit mask, and bit j is column j.  A vector (g, p) is
the number g + 2^n p.  Standard library only, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/axis-symmetry-forces-cnot.py
"""

import sys
from itertools import combinations, permutations, product
from math import factorial, gcd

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
# Matrices over F_2
# ---------------------------------------------------------------------------

def one(n):
    return tuple(1 << i for i in range(n))


def zero(n):
    return (0,) * n


def ones(n):
    return ((1 << n) - 1,) * n


def mul(A, B):
    out = []
    for row in A:
        value = 0
        while row:
            low = row & -row
            value ^= B[low.bit_length() - 1]
            row ^= low
        out.append(value)
    return tuple(out)


def add(*matrices):
    out = matrices[0]
    for M in matrices[1:]:
        out = tuple(a ^ b for a, b in zip(out, M))
    return out


def apply(A, x):
    value = 0
    for i, row in enumerate(A):
        value |= ((row & x).bit_count() & 1) << i
    return value


def rank(rows):
    basis = []
    for row in rows:
        for b in basis:
            row = min(row, row ^ b)
        if row:
            basis.append(row)
    return len(basis)


def inverse(A):
    n = len(A)
    M = [A[i] | 1 << (n + i) for i in range(n)]
    for c in range(n):
        pivot = next((r for r in range(c, n) if M[r] >> c & 1), None)
        if pivot is None:
            return None
        M[c], M[pivot] = M[pivot], M[c]
        for r in range(n):
            if r != c and M[r] >> c & 1:
                M[r] ^= M[c]
    return tuple(row >> n for row in M)


def transpose(A):
    n = len(A)
    return tuple(sum((A[i] >> j & 1) << i for i in range(n)) for j in range(n))


def block(A, B, C, D):
    n = len(A)
    return tuple(a | b << n for a, b in zip(A, B)) + tuple(c | d << n for c, d in zip(C, D))


def bridge(A):
    return block(A, A, add(A, inverse(A)), A)


def permutation_matrix(s):
    """the matrix P with (P x)_{s(i)} = x_i"""
    rows = [0] * len(s)
    for i, j in enumerate(s):
        rows[j] = 1 << i
    return tuple(rows)


def all_matrices(n):
    return list(product(range(1 << n), repeat=n))


def digits(v, n):
    g, p = v & ((1 << n) - 1), v >> n
    return tuple(2 * (g >> i & 1) + (p >> i & 1) for i in range(n))


GL = {n: [A for A in all_matrices(n) if rank(A) == n] for n in (1, 2, 3)}
DELTA = {n: [g | g << n for g in range(1 << n)] for n in range(1, 7)}
SLOT = {n: {p << n for p in range(1 << n)} for n in range(1, 7)}
CNOT_DIGIT = (0, 3, 2, 1)


def carries(L, n):
    return {apply(L, v) for v in DELTA[n]} == SLOT[n]


# ---------------------------------------------------------------------------
# Part 1  Theorem 1
# ---------------------------------------------------------------------------

for n in (1, 2, 3):
    L = bridge(one(n))
    good = all(digits(apply(L, v), n) == tuple(CNOT_DIGIT[q] for q in digits(v, n)) for v in range(4 ** n))
    good &= {digits(v, n) for v in DELTA[n]} == set(product((0, 3), repeat=n))
    good &= {digits(v, n) for v in SLOT[n]} == set(product((0, 1), repeat=n))
    check("setting, n = %d: L_1 is 0->0, 1->3, 2->2, 3->1 on every axis, Delta is {0,3}^n, Q is {0,1}^n" % n,
          good, True)

BRIDGES = {}
for n, expected in ((1, (6, 2, 1)), (2, (20160, 576, 6))):
    invertible = [L for L in all_matrices(2 * n) if rank(L) == 2 * n]
    carrying = [L for L in invertible if carries(L, n)]
    BRIDGES[n] = [L for L in carrying if mul(L, L) == one(2 * n)]
    check("Theorem 1, n = %d, all %d matrices: invertible, taking Delta to Q, involutions among them"
          % (n, 1 << 4 * n * n), (len(invertible), len(carrying), len(BRIDGES[n])), expected)
    check("Theorem 1(d), n = %d: these involutions are the maps L_A" % n,
          set(BRIDGES[n]) == {bridge(A) for A in GL[n]}, True)

# n = 3: L(g,g) = ((A+B)g, (C+D)g), so B = A; the first row of L^2 = 1 then separates C from D.
M3 = all_matrices(3)
found = []
for A in M3:
    Cs = [C for C in M3 if mul(A, add(A, C)) == one(3)]
    Ds = [D for D in M3 if mul(A, add(A, D)) == zero(3)] if Cs else []
    for C in Cs:
        for D in Ds:
            L = block(A, A, C, D)
            if mul(L, L) == one(6) and carries(L, 3):
                found.append(L)
BRIDGES[3] = found
check("Theorem 1(d), n = 3, search over the four 3 x 3 blocks: 168 bridges, equal to the maps L_A",
      (len(found), set(found) == {bridge(A) for A in GL[3]}), (168, True))
check("Theorem 1(d), n <= 3: L_A(g,g) = (0, A^-1 g)",
      all(apply(bridge(A), g | g << n) == apply(inverse(A), g) << n
          for n in GL for A in GL[n] for g in range(1 << n)), True)


def subspaces(dim, k):
    """all k-dimensional subspaces of F_2^dim, as reduced bases"""
    for pivots in combinations(range(dim), k):
        free = [[c for c in range(p) if c not in pivots] for p in pivots]
        for bits in product(*[range(1 << len(f)) for f in free]):
            yield [1 << p | sum((b >> i & 1) << c for i, c in enumerate(f)) for p, f, b in zip(pivots, free, bits)]


def span(basis):
    values = [0]
    for b in basis:
        values += [v ^ b for v in values]
    return frozenset(values)


for n, total in ((1, 3), (2, 35), (3, 1395)):
    delta_basis = [1 << i | 1 << (n + i) for i in range(n)]
    slot_basis = [1 << (n + i) for i in range(n)]
    spaces = list(subspaces(2 * n, n))
    common = {span(F) for F in spaces if rank(F + delta_basis) == 2 * n == rank(F + slot_basis)}
    fixed = {frozenset(v for v in range(4 ** n) if apply(L, v) == v) for L in BRIDGES[n]}
    check("Theorem 1(b), n = %d: of the %d subspaces of dimension %d the common complements of Delta and Q "
          "are the fixed spaces of the bridges" % (n, total, n),
          (len(spaces), len(common), common == fixed), (total, len(GL[n]), True))

images = []
for theta in GL[3]:
    # (g,p) = (g,g) + (0,g+p) goes to (g, g + theta(g+p))
    D = block(one(3), zero(3), add(one(3), theta), theta)
    images.append(mul(mul(D, bridge(one(3))), inverse(D)))
check("Theorem 1(c), n = 3: conjugation with id + theta takes L_1 to each of the 168 bridges exactly once",
      (len(images), set(images) == set(BRIDGES[3])), (168, True))

remaining, sizes = set(GL[3]), []
while remaining:
    A = min(remaining)
    orbit = {mul(mul(P, A), inverse(P)) for P in GL[3]}
    remaining -= orbit
    sizes.append(len(orbit))
check("Theorem 1, n = 3: sizes of the classes of bridges under a simultaneous linear change of g and p",
      sorted(sizes), [1, 21, 24, 24, 42, 56])

good = True
for m in range(2, 10):
    solutions = set()
    for a, b, c, d in product(range(m), repeat=4):
        square = ((a * a + b * c) % m, (a * b + b * d) % m, (c * a + d * c) % m, (c * b + d * d) % m)
        if square == (1, 0, 0, 1) and {((a + b) * g % m, (c + d) * g % m) for g in range(m)} == {(0, p) for p in range(m)}:
            solutions.add((a, b, c, d))
    family = {(a, -a % m, (a - pow(a, -1, m)) % m, -a % m) for a in range(m) if gcd(a, m) == 1}
    good &= solutions == family
check("Theorem 1(d) over Z/m, m = 2,...,9, n = 1, all 2 x 2 matrices: the bridges are the maps L_A for units A",
      good, True)


# ---------------------------------------------------------------------------
# Permutation groups
# ---------------------------------------------------------------------------

def compose(a, b):
    return tuple(a[x] for x in b)


def generated(generators, n):
    group, queue = {tuple(range(n))}, [tuple(range(n))]
    while queue:
        x = queue.pop()
        for g in generators:
            y = compose(g, x)
            if y not in group:
                group.add(y)
                queue.append(y)
    return frozenset(group)


def orbits(points, moves):
    """orbits of the group generated by the functions in moves"""
    seen, out = set(), []
    for start in points:
        if start in seen:
            continue
        orbit, queue = {start}, [start]
        while queue:
            x = queue.pop()
            for f in moves:
                y = f(x)
                if y not in orbit:
                    orbit.add(y)
                    queue.append(y)
        seen |= orbit
        out.append(orbit)
    return out


def orbitals(generators, n):
    moves = [lambda xy, g=g: (g[xy[0]], g[xy[1]]) for g in generators]
    return orbits([(x, y) for x in range(n) for y in range(n)], moves)


def indicator(orbit, n):
    rows = [0] * n
    for x, y in orbit:
        rows[x] |= 1 << y
    return tuple(rows)


def orbital_matrices(generators, n):
    return [indicator(o, n) for o in orbitals(generators, n)]


def unit_count(basis, n):
    """number of invertible F_2-combinations of the matrices in the basis"""
    current, count = zero(n), 0
    for m in range(1, 1 << len(basis)):
        current = add(current, basis[(m & -m).bit_length() - 1])
        count += rank(current) == n
    return count


def idempotent(basis):
    return all(mul(N, N) == N for N in basis)


def commuting(basis):
    return all(mul(N, M) == mul(M, N) for N, M in combinations(basis, 2))


def all_subgroups(n):
    """subgroups of S_n generated by two elements; these are all subgroups for n <= 5"""
    cyclic = {generated([g], n): g for g in permutations(range(n))}
    gens = list(cyclic.values())
    return {generated([a, b], n) for a in gens for b in gens if a <= b}


def class_representatives(groups, n):
    seen, out = set(), []
    for G in sorted(groups, key=lambda G: (len(G), sorted(G))):
        if G in seen:
            continue
        out.append(G)
        for s in permutations(range(n)):
            inv = [0] * n
            for i, j in enumerate(s):
                inv[j] = i
            seen.add(frozenset(compose(compose(s, g), inv) for g in G))
    return out


SUBGROUPS = {n: all_subgroups(n) for n in (1, 2, 3, 4, 5)}
check("subgroups of S_n for n = 1,...,5", [len(SUBGROUPS[n]) for n in range(1, 6)], [1, 2, 6, 30, 156])


def commutes(L, s):
    P = permutation_matrix(s)
    n = len(P)
    D = block(P, zero(n), zero(n), P)
    return mul(L, D) == mul(D, L)


good_units = good_spaces = True
for n in (1, 2, 3):
    for G in SUBGROUPS[n]:
        equivariant = [L for L in BRIDGES[n] if all(commutes(L, s) for s in G)]
        good_units &= len(equivariant) == unit_count(orbital_matrices(G, n), n)
        stable = 0
        for A in GL[n]:
            F = {v for v in range(4 ** n) if apply(bridge(A), v) == v}
            Ps = [permutation_matrix(s) for s in G]
            stable += all({apply(P, v & ((1 << n) - 1)) | apply(P, v >> n) << n for v in F} == F for P in Ps)
        good_spaces &= stable == len(equivariant)
check("Theorem 1, n <= 3, every group G of permutations: the bridges commuting with G are as many as the "
      "units of R(G)", good_units, True)
check("Theorem 1(b), n <= 3, every G: they are as many as the G-stable common complements", good_spaces, True)

# ---------------------------------------------------------------------------
# Part 2  Theorem 2
# ---------------------------------------------------------------------------


def determinant(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1) ** j * M[0][j] * determinant([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])


good, counts = True, {}
for m in (2, 3, 4, 5, 6, 7, 8, 9, 12):
    for n in range(2, 6):
        count = 0
        for a, b in product(range(m), repeat=2):
            M = [[(b + a * (i == j)) % m for j in range(n)] for i in range(n)]
            unit = gcd(determinant(M), m) == 1
            good &= unit == (gcd(a, m) == 1 and gcd(a + n * b, m) == 1)
            count += unit
        counts[m, n] = count
check("Theorem 2 over Z/m, m = 2,...,9,12, n = 2,...,5: aI + bJ is invertible exactly when a and a+nb are units",
      good, True)
check("Theorem 2 over F_q, q = 2,3,5,7: (q-1)^2 invertible matrices aI + bJ if q does not divide n, else q(q-1)",
      all(counts[q, n] == (q * (q - 1) if n % q == 0 else (q - 1) ** 2) for q in (2, 3, 5, 7) for n in range(2, 6)),
      True)


def mod_mul(A, B, q):
    n = len(A)
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(n)) % q for j in range(n)) for i in range(n))


# bridges over F_3 for n = 2, search over the blocks: B = -A, then A(A-C) = 1, A(A+D) = 0
q, n = 3, 2
matrices = [tuple(tuple(v[i * n:i * n + n]) for i in range(n)) for v in product(range(q), repeat=n * n)]
identity, null = ((1, 0), (0, 1)), ((0, 0), (0, 0))
swap = ((0, 1), (1, 0))


def combine(A, B, sign):
    return tuple(tuple((a + sign * b) % q for a, b in zip(r, s)) for r, s in zip(A, B))


count = symmetric = 0
for A in matrices:
    Cs = [C for C in matrices if mod_mul(A, combine(A, C, -1), q) == identity]
    Ds = [D for D in matrices if mod_mul(A, combine(A, D, 1), q) == null] if Cs else []
    for C, D in product(Cs, Ds):
        CA = mod_mul(C, A, q)
        if combine(CA, mod_mul(D, C, q), 1) == null and combine(mod_mul(D, D, q), CA, -1) == identity:
            count += 1
            symmetric += all(mod_mul(swap, X, q) == mod_mul(X, swap, q) for X in (A, C, D))
check("Theorems 1 and 2 over F_3, n = 2, search over the blocks: 48 bridges, 4 of them commute with the exchange "
      "of the axes", (count, symmetric), (48, 4))


def affine(p, multipliers):
    return [tuple((x + 1) % p for x in range(p))] + [tuple(a * x % p for x in range(p)) for a in multipliers]


def projective_line(p, a, b, c, d):
    """x -> (ax+b)/(cx+d) on {0,...,p-1, infinity = p}"""
    def f(x):
        top, bottom = (a % p, c % p) if x == p else ((a * x + b) % p, (c * x + d) % p)
        return p if bottom == 0 else top * pow(bottom, -1, p) % p
    return tuple(f(x) for x in range(p + 1))


cycle = {n: tuple(range(1, n)) + (0,) for n in range(2, 12)}
TWO_TRANSITIVE = [("S_%d" % n, n, [cycle[n], (1, 0) + tuple(range(2, n))]) for n in range(2, 10)]
TWO_TRANSITIVE += [("A_%d" % n, n, [tuple(range(k)) + (k + 1, k + 2, k) + tuple(range(k + 3, n)) for k in range(n - 2)])
                   for n in range(4, 10)]
TWO_TRANSITIVE += [("AGL(1,%d)" % p, p, affine(p, [g])) for p, g in ((5, 2), (7, 3), (11, 2))]
TWO_TRANSITIVE += [("PSL(2,%d)" % p, p + 1, [projective_line(p, 1, 1, 0, 1), projective_line(p, 0, -1, 1, 0)])
                   for p in (5, 7, 11)]
# the seven points of the Fano plane as nonzero vectors 1..7 of F_2^3, and the eight vectors 0..7
fano = [lambda v: v ^ (v & 1) << 1, lambda v: (v << 1 | v >> 2) & 7]
TWO_TRANSITIVE += [("PSL(3,2)", 7, [tuple(f(v) - 1 for v in range(1, 8)) for f in fano]),
                   ("AGL(3,2)", 8, [tuple(f(v) for v in range(8)) for f in fano] + [tuple(v ^ 1 for v in range(8))])]
good = True
for name, n, gens in TWO_TRANSITIVE:
    basis = orbital_matrices(gens, n)
    units = [M for M in (one(n), ones(n), add(one(n), ones(n))) if rank(M) == n]
    good &= len(basis) == 2 and unit_count(basis, n) == len(units) == (1 if n % 2 else 2)
check("Theorem 2 over F_2 for S_n and A_n (n <= 9), AGL(1,p) (p = 5,7,11), PSL(2,p) (p = 5,7,11), PSL(3,2), "
      "AGL(3,2): one bridge for n odd, two for n even", (len(TWO_TRANSITIVE), good), (22, True))

# ---------------------------------------------------------------------------
# Part 3  Theorem 3
# ---------------------------------------------------------------------------

FORCING = {}
criterion = necessary = second = True
counted = 0
tables = {3: [], 5: {}}
for n in (1, 2, 3, 4, 5):
    FORCING[n] = []
    for G in class_representatives(SUBGROUPS[n], n):
        orbs = orbitals(G, n)
        basis = [indicator(o, n) for o in orbs]
        boolean = idempotent(basis) and commuting(basis)
        criterion &= idempotent(basis) == boolean
        if len(basis) <= 17:
            units = unit_count(basis, n)
            counted += 1
            criterion &= boolean == (units == 1)
            if n == 3:
                tables[3].append((len(G), units))
            if n == 5:
                tables[5].setdefault(len(G), set()).add(units)
        else:
            criterion &= not boolean and len(G) == 1
        axes = orbits(range(n), [lambda x, g=g: g[x] for g in G])
        if boolean:
            FORCING[n].append(len(G))
            necessary &= n % 2 == 1 and len(axes) == 1
            for o in orbs:
                if (0, 0) not in o and {(y, x) for x, y in o} == o:
                    necessary &= sum(x == 0 for x, _ in o) % 2 == 0
        others = []
        if n % 2 == 0:
            others.append(add(one(n), ones(n)))
        others += [add(one(n), indicator(product(X, Y), n)) for X in axes for Y in axes if X != Y]
        for A in others:
            second &= A != one(n) and mul(A, A) == one(n)
            second &= all(mul(A, permutation_matrix(s)) == mul(permutation_matrix(s), A) for s in G)
check("Theorem 3(a), all subgroups of S_n for n <= 5 up to conjugacy: only CNOT is left exactly when the orbital "
      "matrices are commuting idempotents; units counted for all but the trivial group at n = 5",
      (counted, criterion), (36, True))
check("Theorem 3(b), same groups: a forcing group is transitive, n is odd, self-paired suborbits have even length",
      necessary, True)
check("Theorem 3(b), same groups: I + J for n even and I + J_XY for two orbits X, Y of axes give a second bridge",
      second, True)
check("Theorem 3(f), n = 3: pairs (order of the group, number of bridges)", sorted(tables[3]),
      [(1, 168), (2, 8), (3, 3), (6, 1)])
check("Theorem 3(f), n = 3: the same pairs, with the bridges counted among the 168 found by search",
      sorted({(len(G), sum(all(commutes(L, s) for s in G) for L in BRIDGES[3])) for G in SUBGROUPS[3]}),
      [(1, 168), (2, 8), (3, 3), (6, 1)])
rotation = permutation_matrix((1, 2, 0))
check("Theorem 3(f): the three bridges that commute with the cyclic shift C are L_1, L_C, L_{C^2}",
      {L for L in BRIDGES[3] if commutes(L, (1, 2, 0))} ==
      {bridge(one(3)), bridge(rotation), bridge(mul(rotation, rotation))}, True)
check("Theorem 3, orders of the forcing subgroups of S_n up to conjugacy, n = 1,...,5",
      [FORCING[n] for n in range(1, 6)], [[1], [], [6], [], [20, 60, 120]])
check("Theorem 3, n = 5: the numbers of bridges for groups of order 5, 10, 20",
      [sorted(tables[5][k]) for k in (5, 10, 20)], [[15], [3], [1]])


def unit_subgroups(n):
    """all subgroups of the multiplicative group modulo n"""
    units = [u for u in range(1, n) if gcd(u, n) == 1]
    found, queue = {frozenset([1])}, [frozenset([1])]
    while queue:
        H = queue.pop()
        for u in units:
            K, power = set(H), u
            while power not in H:
                K |= {power * h % n for h in H}
                power = power * u % n
            K = frozenset(K)
            if K not in found:
                found.add(K)
                queue.append(K)
    return found


def cycle_product(blocks, double):
    """product of 2^c - 1 over the cycles of doubling on a list of orbits"""
    where = {x: i for i, o in enumerate(blocks) for x in o}
    seen, value = set(), 1
    for i in range(len(blocks)):
        length = 0
        while i not in seen:
            seen.add(i)
            i = where[double(next(iter(blocks[i])))]
            length += 1
        if length:
            value *= 2 ** length - 1
    return value


def polynomial_is_unit(f, n):
    """f in F_2[x]/(x^n - 1) is a unit exactly when gcd(f, x^n - 1) = 1"""
    a, b = f, 1 << n | 1
    while a:
        while b.bit_length() >= a.bit_length():
            b ^= a << (b.bit_length() - a.bit_length())
        a, b = b, a
    return b == 1


tested, good, forced = 0, True, True
for n in range(3, 34, 2):
    for H in unit_subgroups(n):
        blocks = orbits(range(n), [lambda x, h=h: h * x % n for h in H])
        predicted = cycle_product(blocks, lambda x: 2 * x % n)
        forced &= (predicted == 1) == (2 in H)
        if len(blocks) > 13:
            continue
        tested += 1
        sums = [sum(1 << x for x in o) for o in blocks]
        value = units = 0
        for m in range(1, 1 << len(sums)):
            value ^= sums[(m & -m).bit_length() - 1]
            units += polynomial_is_unit(value, n) if value else 0
        good &= units == predicted
check("Theorem 3(c), Z/n with n odd, 3 <= n <= 33, and every group H of units with at most 13 orbits: "
      "units of F_2[Z/n]^H counted one by one = product of 2^c - 1", (tested, good), (74, True))
check("Theorem 3(c), n odd, 3 <= n <= 33, every H: the product is 1 exactly when 2 is in H", forced, True)
check("Theorem 3(c), n = 3,5,7,9 with the shifts alone: product of 2^c - 1",
      [cycle_product([{x} for x in range(n)], lambda x: 2 * x % n) for n in (3, 5, 7, 9)], [3, 15, 49, 189])

good_two = good_shift = True
for n in range(1, 64, 2):
    basis = orbital_matrices(affine(n, [2]), n)
    good_two &= idempotent(basis) and commuting(basis)
    if n > 1:
        good_shift &= not idempotent(orbital_matrices(affine(n, []), n))
check("Theorem 3(c), n odd, n < 64: the group of all maps x -> 2^j x + m forces CNOT", good_two, True)
check("Theorem 3(c), n odd, 1 < n < 64: the cyclic shifts alone do not", good_shift, True)

# N = (Z/3)^2 with every subgroup H of GL_2(3)
plane = [(a, b) for a in range(3) for b in range(3)]
gl23 = [tuple(plane.index(((a * x + b * y) % 3, (c * x + d * y) % 3)) for x, y in plane)
        for a, b, c, d in product(range(3), repeat=4) if (a * d - b * c) % 3]
cyclic = {generated([g], 9): g for g in gl23}
groups = {generated([a, b], 9) for a in cyclic.values() for b in cyclic.values()}
shifts = [tuple(plane.index(((x + s) % 3, (y + t) % 3)) for x, y in plane) for s, t in ((1, 0), (0, 1))]
minus = tuple(plane.index((-x % 3, -y % 3)) for x, y in plane)
good, values = True, set()
for H in groups:
    blocks = orbits(range(9), [lambda x, h=h: h[x] for h in H])
    predicted = cycle_product(blocks, lambda x: minus[x])
    units = unit_count(orbital_matrices(shifts + list(H), 9), 9)
    good &= units == predicted and (units == 1) == (minus in H)
    values.add(units)
check("Theorem 3(c), N = (Z/3)^2 and all 55 subgroups H of GL_2(3): the count, and it is 1 exactly when -1 is in H",
      (len(gl23), len(groups), good, max(values)), (48, 55, True, 81))

# N = (Z/5)^2 with H = {1,-1} and H = all scalars
plane5 = [(a, b) for a in range(5) for b in range(5)]
result = []
for scalars in ((1, 4), (1, 2, 3, 4)):
    H = [tuple(plane5.index((s * x % 5, s * y % 5)) for x, y in plane5) for s in scalars]
    shift5 = [tuple(plane5.index(((x + s) % 5, (y + t) % 5)) for x, y in plane5) for s, t in ((1, 0), (0, 1))]
    basis = orbital_matrices(shift5 + H, 25)
    blocks = orbits(range(25), [lambda x, h=h: h[x] for h in H])
    double = tuple(plane5.index((2 * x % 5, 2 * y % 5)) for x, y in plane5)
    result.append((unit_count(basis, 25), cycle_product(blocks, lambda x: double[x])))
check("Theorem 3(c), N = (Z/5)^2, H = {1,-1} and H = all nonzero scalars: units and product",
      result, [(729, 729), (1, 1)])

# N = (Z/3)^3 with the rotation group of the cube
space = list(product(range(3), repeat=3))
turns = []
for s in permutations(range(3)):
    parity = sum(s[i] > s[j] for i in range(3) for j in range(i + 1, 3))
    for signs in product((1, -1), repeat=3):
        if (-1) ** parity * signs[0] * signs[1] * signs[2] == 1:
            turns.append(tuple(space.index(tuple(signs[i] * v[s[i]] % 3 for i in range(3))) for v in space))
shift3 = [tuple(space.index(tuple((v[i] + (i == k)) % 3 for i in range(3))) for v in space) for k in range(3)]
minus3 = tuple(space.index(tuple(-c % 3 for c in v)) for v in space)
basis = orbital_matrices(shift3 + turns, 27)
check("Section 8, example: (Z/3)^3 with the 24 rotations of the cube has orbits of 1, 6, 8, 12 vectors, does not "
      "contain x -> 2x, and leaves one bridge",
      (len(generated(turns, 27)), minus3 in turns, sorted(row.bit_count() for row in [N[0] for N in basis]),
       idempotent(basis) and commuting(basis), unit_count(basis, 27)),
      (24, False, [1, 6, 8, 12], True, 1))

# groups that are transitive on unordered but not on ordered pairs: x -> a^2 x + b on a field


def field_elements(p, e, reduction):
    """F_{p^e} with x^e = sum reduction[i] x^i"""
    elements = list(product(range(p), repeat=e))

    def times(a, b):
        r = [0] * (2 * e - 1)
        for i in range(e):
            for j in range(e):
                r[i + j] += a[i] * b[j]
        for k in range(2 * e - 2, e - 1, -1):
            for j in range(e):
                r[k - e + j] += r[k] * reduction[j]
        return tuple(v % p for v in r[:e])
    return elements, times


good_orbits = good_identity = True
units_found = {}
for p, e, reduction in ((3, 1, (0,)), (7, 1, (0,)), (11, 1, (0,)), (19, 1, (0,)), (23, 1, (0,)), (3, 3, (2, 1, 0)),
                        (31, 1, (0,)), (43, 1, (0,)), (47, 1, (0,))):
    elements, times = field_elements(p, e, reduction)
    n = len(elements)
    place = {x: i for i, x in enumerate(elements)}
    squares = {times(x, x) for x in elements if any(x)}
    gens = [tuple(place[tuple((c + (i == k)) % p for i, c in enumerate(x))] for x in elements) for k in range(e)]
    gens += [tuple(place[times(s, x)] for x in elements) for s in squares]
    unordered = orbits([frozenset(xy) for xy in combinations(range(n), 2)],
                       [lambda xy, g=g: frozenset(g[x] for x in xy) for g in gens])
    basis = orbital_matrices(gens, n)
    good_orbits &= len(squares) == (n - 1) // 2 and len(unordered) == 1 and len(basis) == 3
    N = next(M for M in basis if M != one(n))
    t = (n - 3) // 4
    rows = [[row >> j & 1 for j in range(n)] for row in N]
    columns = list(zip(*rows))
    for x in range(n):
        for y in range(n):
            entry = sum(a * b for a, b in zip(rows[x], columns[y]))
            good_identity &= entry == (t + 1) * (x != y) - rows[x][y]
    units_found[n] = unit_count(basis, n)
check("Theorem 3(d), x -> a^2 x + b on fields with 3,7,11,19,23,27,31,43,47 elements: one orbit on unordered pairs, "
      "two on ordered pairs of different axes", good_orbits, True)
check("Section 9: N^2 = (t+1)(J-I) - N over the integers, t = (n-3)/4, for these tournaments", good_identity, True)
check("Theorem 3(d): number of bridges, 1 for n = 7 mod 8 and 3 for n = 3 mod 8", units_found,
      {n: (1 if n % 8 == 7 else 3) for n in (3, 7, 11, 19, 23, 27, 31, 43, 47)})

# Section 13: does idempotency of the orbital matrices imply that they commute?  The axes are the group N of
# upper triangular 3 x 3 matrices over F_3 with ones on the diagonal, and G consists of the left translations
# and a group H of automorphisms.  Then R(G) is the set of H-invariant elements of F_2[N].

upper = list(product(range(3), repeat=3))
times27 = [[upper.index(((x[0] + y[0]) % 3, (x[1] + y[1]) % 3, (x[2] + y[2] + x[0] * y[1]) % 3)) for y in upper]
           for x in upper]


def automorphisms(table, a, b):
    """automorphisms of a group with generators a, b and neutral element 0"""
    n, out = len(table), []
    for u, v in product(range(n), repeat=2):
        f, queue, good = {0: 0}, [0], True
        while queue and good:
            x = queue.pop()
            for g, h in ((a, u), (b, v)):
                y, z = table[x][g], table[f[x]][h]
                if y not in f:
                    f[y] = z
                    queue.append(y)
                elif f[y] != z:
                    good = False
                    break
        if good and len(set(f.values())) == n:
            out.append(tuple(f[i] for i in range(n)))
    return out


def partition(moves):
    return frozenset(map(frozenset, orbits(range(27), [lambda x, h=h: h[x] for h in moves])))


def convolution(o, w):
    value = 0
    for x in o:
        for y in w:
            value ^= 1 << times27[x][y]
    return value


autos = automorphisms(times27, upper.index((1, 0, 0)), upper.index((0, 1, 0)))
# R(G) depends only on the partition of N into orbits of H, so one automorphism for each partition is enough
representatives = {partition([h]): h for h in autos}
partitions = {partition(pair) for pair in combinations(representatives.values(), 2)} | set(representatives)
statistics = {}
for blocks in partitions:
    blocks = [tuple(o) for o in blocks]
    all_idempotent = all(convolution(o, o) == sum(1 << x for x in o) for o in blocks)
    all_commute = all(convolution(o, w) == convolution(w, o) for o, w in combinations(blocks, 2))
    statistics[all_idempotent, all_commute] = statistics.get((all_idempotent, all_commute), 0) + 1
check("Section 13, 27 axes, the nonabelian group of exponent 3 with all groups of automorphisms generated by two "
      "elements: of 566 orbit partitions 62 have idempotent orbital matrices, and these always commute",
      (len(autos), len(partitions), statistics.get((True, True), 0), statistics.get((True, False), 0)),
      (432, 566, 62, 0))

# ---------------------------------------------------------------------------
# Part 4  Theorem 4
# ---------------------------------------------------------------------------

for n in (1, 2, 3):
    mask, I = (1 << n) - 1, one(n)
    V = range(4 ** n)
    agree = True
    weights, forms = set(), set()
    for A in GL[n]:
        L = bridge(A)
        image = [apply(L, v) for v in V]
        conditions = (A == I,
                      all(image[g | g << n] == g << n for g in range(1 << n)),
                      all(image[v] >> n == v >> n for v in V),
                      all(image[g] == g for g in range(1 << n)),
                      all(image[v] & ~(1 << i | 1 << (n + i)) == 0 for i in range(n) for v in (1 << i, 1 << (n + i))),
                      all(mul(L, block(P, zero(n), zero(n), P)) == mul(block(P, zero(n), zero(n), P), L) for P in GL[n]))
        agree &= len(set(conditions)) == 1
        if all((image[v] & mask).bit_count() == ((v ^ v >> n) & mask).bit_count() for v in V):
            weights.add(A)

        def form(u, v):
            return ((u & mask & v >> n).bit_count() + (u >> n & v & mask).bit_count()) & 1
        basis = [1 << i for i in range(2 * n)]
        if all(form(image[u], image[v]) == form(u, v) for u in basis for v in basis):
            forms.add(A)
    check("Theorem 4, n = %d, all %d bridges: conditions 1 to 6 hold together or fail together" % (n, len(GL[n])),
          agree, True)
    check("Theorem 4, n = %d: the first component has weight |g+p| exactly for the %d permutation matrices A"
          % (n, factorial(n)), weights == {permutation_matrix(s) for s in permutations(range(n))}, True)
    check("Theorem 4, n = %d: the symplectic form is kept exactly for symmetric A, number of these" % n,
          (forms == {A for A in GL[n] if A == transpose(A)}, len(forms)), (True, {1: 1, 2: 4, 3: 28}[n]))

# ---------------------------------------------------------------------------
# Part 5  Theorem 5
# ---------------------------------------------------------------------------

letter_maps = list(product(range(4), repeat=4))
restricted = [t for t in letter_maps if {t[0], t[3]} == {0, 1}]
for n, maps, expected, words in ((1, letter_maps, 1, "all 256 maps of digits"),
                                 (2, letter_maps, 2, "all 256^2 pairs of maps of digits"),
                                 (3, restricted, 4, "all 32^3 triples of maps with {0,3} -> {0,1}")):
    V = list(product(range(4), repeat=n))
    corners, target = list(product((0, 3), repeat=n)), set(product((0, 1), repeat=n))
    solutions = []
    for pi in permutations(range(n)):
        for maps_used in product(maps, repeat=n):
            def tau(x):
                y = [0] * n
                for i in range(n):
                    y[pi[i]] = maps_used[i][x[i]]
                return tuple(y)
            if all(tau(tau(x)) == x for x in V) and {tau(x) for x in corners} == target:
                solutions.append((pi, maps_used))
    good = all(used == (CNOT_DIGIT,) * n and compose(pi, pi) == tuple(range(n)) for pi, used in solutions)
    check("Theorem 5, n = %d, %s and all permutations of the axes: solutions, all with CNOT on every axis"
          % (n, words), (len(solutions), good), (expected, True))

# ---------------------------------------------------------------------------
# Part 6  Theorem 6
# ---------------------------------------------------------------------------

for n in (1, 2):
    maps = []
    for L in all_matrices(2 * n):
        if mul(L, L) == one(2 * n):
            for c in range(4 ** n):
                if apply(L, c) == c and {apply(L, v) ^ c for v in DELTA[n]} == SLOT[n]:
                    maps.append(c)
    check("Theorem 6(a), n = %d, all affine involutions that take Delta to Q: number, all with constant term 0" % n,
          (len(maps), set(maps)), (len(GL[n]), {0}))

involutions = [s for s in permutations(range(4)) if compose(s, s) == (0, 1, 2, 3) and {s[0], s[3]} == {0, 1}]
check("Theorem 6(b), n = 1: CNOT is the only involution of the set {0,1,2,3} that takes {0,3} to {0,1}",
      involutions, [CNOT_DIGIT])
good = True
for n in range(2, 7):
    mask = (1 << n) - 1

    def tau(v):
        g, p = v & mask, v >> n
        return g ^ mask if p == 0 and g not in (0, mask) else g ^ p | p << n

    def move(s, v):
        return sum((v >> i & 1) << s[i] | (v >> (n + i) & 1) << (n + s[i]) for i in range(n))
    V = range(4 ** n)
    good &= all(tau(tau(v)) == v for v in V) and {tau(v) for v in DELTA[n]} == SLOT[n]
    good &= all(tau(move(s, v)) == move(s, tau(v)) for v in V for s in (cycle[n], (1, 0) + tuple(range(2, n))))
    good &= tau(1 | 1 << n) ^ tau(1 << n) != tau(1)
check("Theorem 6(b), n = 2,...,6: the map of Section 11 is a nonlinear involution, takes Delta to Q and commutes "
      "with all permutations of the axes", good, True)


def ring_of(generators, n):
    basis, elements = orbital_matrices(generators, n), [zero(n)]
    for N in basis:
        elements += [add(N, X) for X in elements]
    return elements


for name, n, gens, expected in (("trivial group", 1, [(0,)], 2), ("trivial group", 2, [(0, 1)], 576),
                                ("S_2", 2, [(1, 0)], 16), ("cyclic shift", 3, [(1, 2, 0)], 72),
                                ("S_3", 3, [(1, 2, 0), (1, 0, 2)], 4)):
    ring = ring_of(gens, n)
    units = sum(rank(A) == n for A in ring)
    count = 0
    for A, C, D in product(ring, repeat=3):
        L = block(A, A, C, D)
        count += rank(L) == 2 * n and carries(L, n)
    check("Theorem 6(c), n = %d, %s: invertible maps that commute with the group and take Delta to Q = u^2 r"
          % (n, name), (count, units ** 2 * len(ring)), (expected, expected))
I, J = one(3), ones(3)
four = {block(I, I, D, add(D, I)) for D in (zero(3), I, J, add(I, J))}
check("Theorem 6(c), n = 3, S_3: the four maps (g,p) -> (g+p, Dg+(D+1)p); CNOT is the only involution among them",
      (len(four), all(carries(L, 3) and rank(L) == 6 and commutes(L, (1, 2, 0)) and commutes(L, (1, 0, 2))
                      for L in four), [L for L in four if mul(L, L) == one(6)]), (4, True, [bridge(I)]))


def count_set_involutions(n):
    """involutions of the set V that take Delta to Q, counted by pairing off points one at a time"""
    delta, slot = set(DELTA[n]), SLOT[n]

    def extend(free):
        if not free:
            return 1
        v, rest = free[0], free[1:]
        total = 0
        for i, w in enumerate(free):
            if (v in delta) == (w in slot) and (w in delta) == (v in slot):
                total += extend(rest[:i - 1] + rest[i:] if i else rest)
        return total
    return extend(sorted(range(4 ** n)))


telephone = [1, 1]
while len(telephone) < 60:
    telephone.append(telephone[-1] + (len(telephone) - 1) * telephone[-2])
check("Theorem 6(d), n = 1, 2: involutions of the set V that take Delta to Q, counted, and the formula",
      [(count_set_involutions(n), factorial(2 ** n - 1) * telephone[4 ** n - 2 ** (n + 1) + 1]) for n in (1, 2)],
      [(1, 1), (15720, 15720)])

# ---------------------------------------------------------------------------
# Part 7  section 38.27.1
# ---------------------------------------------------------------------------


def word(v):
    return sum(q << 2 * i for i, q in enumerate(digits(v, 3)))


good = all(word(apply(bridge(one(3)), v)) == word(v) ^ (word(v) & 21) << 1 for v in range(64))
check("38.27.1: on the 64 words with base-four digits q_i the bridge is w -> w xor ((w and 21) << 1)", good, True)
good = all((apply(L, v) & 7 == 0) == ((word(v) ^ word(v) >> 1) & 21 == 0) for L in BRIDGES[3] for v in range(64))
check("38.27.1: for every one of the 168 bridges the first component vanishes exactly on the 8 words that pass "
      "the test ((w ^ (w >> 1)) & 21) == 0", good, True)
namings = {tuple(apply(L, g | g << 3) >> 3 for g in range(8)) for L in BRIDGES[3]}
check("38.27.1: the 168 bridges name the 8 diagonal cells in 168 different ways", len(namings), 168)
shells = [sum((g ^ p).bit_count() == j for g in range(8) for p in range(8)) for j in range(4)]
kept = sum(all((apply(L, v) & 7).bit_count() == ((v ^ v >> 3) & 7).bit_count() for v in range(64)) for L in BRIDGES[3])
check("38.27.1: distance shells of the 64 words, and the number of bridges that keep them", (shells, kept),
      ([8, 24, 24, 8], 6))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
