#!/usr/bin/env python3
"""Exact finite checks for the note visible-dimension-transitive-nets.md.

A net is a real symmetric matrix K indexed by N nodes.  The visible dimension
from node x is v_x(K) = dim span{K^j delta_x : j >= 0}.  Each line names the
statement of the note it tests:

  Thm 1, 2     v_x = number of distinct eigenvalues; exact range for a group
  Thm 3        v <= 2^(r-1)(m+1) for N = 2^r m, attained for every N
  Thm 4        the bound is attained exactly for automorphism groups of type A or B
  Thm 6, 7     nets K(x,y) = w(x+y) on F_2^r; binary weights are the cheapest
  Thm 8, Cor 9 vertex-transitive simple graphs with 2^r simple eigenvalues
  Prop 10      the net of 13 jewels, and a net without symmetry

The arithmetic is exact: integers, fractions, numbers a + b sqrt 5, or remainders
modulo a cyclotomic polynomial.  A rank modulo a prime is a lower bound for the
rational rank; it is used only where the matching upper bound is immediate.
"Test nets" take their weights from the fixed generator below, so every run
prints the same lines.

Standard library only, no input files.  Exit status 1 if any check fails.
"""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
import sys

CHECKS = FAILS = 0
PART = ""


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    claim = f"{PART}: {claim}"
    if got == expected:
        print(f"ok   {claim}")
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}")
    sys.stdout.flush()


class Weights:
    """Fixed linear congruential generator (multiplier 48271 modulo 2^31 - 1)."""

    def __init__(self, seed):
        self.s = seed

    def below(self, n):
        self.s = self.s * 48271 % 2147483647
        return self.s * n // 2147483647

    def distinct(self, k, hi):
        out, seen = [], set()
        while len(out) < k:
            v = 1 + self.below(hi)
            if v not in seen:
                seen.add(v)
                out.append(v)
        return out


RNG = Weights(20261223)

# ------------------------------------------------------------ linear algebra


def krylov_dim(K, x):
    """Exact dimension of the span, by fraction-free elimination.

    The span of the first d vectors is K-invariant as soon as vector d depends on
    the earlier ones, so the scan stops at the first dependent vector."""
    N = len(K)
    v = [0] * N
    v[x] = 1
    rows = [[(j, a) for j, a in enumerate(r) if a] for r in K]
    basis = []                                  # (pivot column, reduced vector, pivot)
    while True:
        u, prev = v, 1
        for p, b, bp in basis:                  # Bareiss steps; divisions are exact
            c = u[p]
            u = [(bp * s - c * t) // prev for s, t in zip(u, b)]
            prev = bp
        p = next((i for i, a in enumerate(u) if a), None)
        if p is None:
            return len(basis)
        basis.append((p, u, u[p]))
        if len(basis) == N:
            return N
        v = [sum(a * v[j] for j, a in r) for r in rows]


def krylov_dim_mod(K, x, p=2147483647):
    """The same rank modulo the prime p: a lower bound for the exact dimension."""
    v = [int(i == x) for i in range(len(K))]
    basis = []
    while True:
        u = v
        for q, b in basis:
            c = u[q]
            if c:
                u = [(s - c * t) % p for s, t in zip(u, b)]
        q = next((i for i, a in enumerate(u) if a), None)
        if q is None:
            return len(basis)
        inv = pow(u[q], -1, p)
        basis.append((q, [a * inv % p for a in u]))
        v = [sum(a * b for a, b in zip(r, v)) % p for r in K]


def rank_exact(M):
    M = [list(r) for r in M]
    rank, prev, cols = 0, 1, len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(rank, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[rank], M[p] = M[p], M[rank]
        for i in range(rank + 1, len(M)):
            M[i] = [(M[rank][c] * a - M[i][c] * b) // prev for a, b in zip(M[i], M[rank])]
        prev = M[rank][c]
        rank += 1
        if rank == len(M):
            break
    return rank


def distinct_eigenvalues(K):
    """Exact number of distinct eigenvalues: rank of the matrix (tr K^(i+j))."""
    N = len(K)
    powers = [[[int(i == j) for j in range(N)] for i in range(N)]]
    for _ in range(2 * N - 2):
        A = powers[-1]
        powers.append([[sum(a * b for a, b in zip(r, c)) for c in zip(*K)] for r in A])
    tr = [sum(A[i][i] for i in range(N)) for A in powers]
    return rank_exact([[tr[i + j] for j in range(N)] for i in range(N)])


def rank_mod(M, p):
    M = [[a % p for a in r] for r in M]
    rank = 0
    for c in range(len(M[0])):
        q = next((i for i in range(rank, len(M)) if M[i][c]), None)
        if q is None:
            continue
        M[rank], M[q] = M[q], M[rank]
        inv = pow(M[rank][c], -1, p)
        R = [a * inv % p for a in M[rank]]
        M[rank] = R
        for i in range(rank + 1, len(M)):
            f = M[i][c]
            if f:
                M[i] = [(a - f * b) % p for a, b in zip(M[i], R)]
        rank += 1
    return rank


# --------------------------------------------------------- permutation groups


def two_part(N):
    r = 0
    while N % 2 == 0:
        N //= 2
        r += 1
    return r, N


def bound(N):
    r, m = two_part(N)
    return 2 ** r * (m + 1) // 2


def mul(g, h):
    return tuple(g[i] for i in h)               # first h, then g


def inverse(g):
    h = [0] * len(g)
    for i, a in enumerate(g):
        h[a] = i
    return tuple(h)


def closure(gens):
    e = tuple(range(len(gens[0])))
    S, front = {e}, [e]
    while front:
        new = []
        for g in front:
            for h in gens:
                x = mul(g, h)
                if x not in S:
                    S.add(x)
                    new.append(x)
        front = new
    return sorted(S)


def regular(gens):
    """Left regular action of the group generated by gens."""
    G = closure(gens)
    at = {g: i for i, g in enumerate(G)}
    return [tuple(at[mul(h, g)] for g in G) for h in gens], len(G)


def direct(*factors):
    """Generators of a direct product acting on the disjoint union."""
    total, out, off = sum(len(f[0]) for f in factors), [], 0
    for f in factors:
        for p in f:
            q = list(range(total))
            for i, a in enumerate(p):
                q[off + i] = off + a
            out.append(tuple(q))
        off += len(f[0])
    return out


def on_product(f, g):
    """Product action of <f> x <g> on the product of the two point sets."""
    a, b = len(f[0]), len(g[0])
    out = [tuple(p[i] * b + j for i in range(a) for j in range(b)) for p in f]
    return out + [tuple(i * b + p[j] for i in range(a) for j in range(b)) for p in g]


def on_pairs(gens, n):
    pr = list(combinations(range(n), 2))
    at = {p: i for i, p in enumerate(pr)}
    return [tuple(at[tuple(sorted((g[a], g[b])))] for a, b in pr) for g in gens]


def cyc(n):
    return [tuple((i + 1) % n for i in range(n))]


def dih(n):
    return cyc(n) + [tuple(-i % n for i in range(n))]


def pair_classes(gens, N):
    """Label the unordered pairs of nodes (diagonal included) by their orbit."""
    lab = [[-1] * N for _ in range(N)]
    k = 0
    for x in range(N):
        for y in range(x, N):
            if lab[x][y] < 0:
                lab[x][y] = lab[y][x] = k
                st = [(x, y)]
                while st:
                    a, b = st.pop()
                    for g in gens:
                        c, d = g[a], g[b]
                        if lab[c][d] < 0:
                            lab[c][d] = lab[d][c] = k
                            st.append((c, d))
                k += 1
    return lab, k


def invariant_net(gens, N, hi=2000):
    lab, k = pair_classes(gens, N)
    w = RNG.distinct(k, max(hi, 4 * k))
    return [[w[a] for a in r] for r in lab]


def is_transitive(gens, N):
    seen, st = {0}, [0]
    while st:
        x = st.pop()
        for g in gens:
            if g[x] not in seen:
                seen.add(g[x])
                st.append(g[x])
    return len(seen) == N


def aut(K):
    """All permutations g with K[g x][g y] = K[x][y], by backtracking."""
    N = len(K)
    prof = [(K[i][i], sorted(K[i])) for i in range(N)]
    found, im, used = [], [], [False] * N

    def extend():
        i = len(im)
        if i == N:
            found.append(tuple(im))
            return
        for y in range(N):
            if not used[y] and prof[y] == prof[i] and all(K[y][im[j]] == K[i][j] for j in range(i)):
                used[y] = True
                im.append(y)
                extend()
                im.pop()
                used[y] = False

    extend()
    return found


def order(g):
    e, h, n = tuple(range(len(g))), g, 1
    while h != e:
        h, n = mul(h, g), n + 1
    return n


def group_type(G, N):
    """'A' or 'B' as in Theorem 4, 'E' for the common case m = 1, None otherwise.

    The recogniser uses only intrinsic properties: the elements of odd order form
    an abelian group M of order m; every square lies in M; every element
    centralises or inverts M; the centraliser C of M is abelian and semiregular.
    Then G is of type A if |C| = N and |G| = 2N, of type B if G is regular and
    |C| = N/2."""
    r, m = two_part(N)
    e = tuple(range(N))
    if len(G) > 2 * N:
        return None
    M = [g for g in G if order(g) % 2 == 1]
    if len(M) != m or len(closure(M)) != m:
        return None
    if any(mul(a, b) != mul(b, a) for a in M for b in M):
        return None
    odd = set(M)
    if any(mul(g, g) not in odd for g in G):
        return None
    C = []
    for g in G:
        h = inverse(g)
        im = [mul(mul(g, u), h) for u in M]
        if im == M:
            C.append(g)
        elif im != [inverse(u) for u in M]:
            return None
    if any(mul(a, b) != mul(b, a) for a in C for b in C):
        return None
    if any(g[i] == i for g in C if g != e for i in range(N)):
        return None
    if m == 1:
        return "E" if len(G) == N else None
    if len(C) == N:
        return "A" if len(G) == 2 * N else None
    free = not any(g[i] == i for g in G if g != e for i in range(N))
    return "B" if len(G) == N and 2 * len(C) == N and free else None


# --------------------------------------------------------- Walsh transforms


def odd(x):
    return x.bit_count() & 1


def walsh(w):
    """Values sum_t w[t] (-1)^(xi.t) for xi = 0 .. len(w) - 1."""
    a, h = list(w), 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            for j in range(i, i + h):
                a[j], a[j + h] = a[j] + a[j + h], a[j] - a[j + h]
        h *= 2
    return a


def on_basis(ws):
    w = [0] * 2 ** len(ws)
    for i, a in enumerate(ws):
        w[1 << i] = a
    return w


def injective(w):
    return len(set(walsh(w))) == len(w)


# =========================================================================
PART = "Thm 1, 2"  # visible dimension of nets with a prescribed symmetry group

S4 = [(1, 2, 3, 0), (1, 0, 2, 3)]
A4 = [(1, 2, 0, 3), (1, 0, 3, 2)]
A5 = [(1, 2, 0, 3, 4), (1, 2, 3, 4, 0)]
Q8 = [(2, 3, 1, 0, 6, 7, 5, 4), (4, 5, 7, 6, 1, 0, 2, 3)]


def ab(*n):
    return regular(direct(*[cyc(k) for k in n]))


# (name, (generators, degree), number of irreducible real summands).  The last
# number is entered by hand from the character table with the formula of Theorem 2(b):
# m_chi for real type, m_chi once per complex-conjugate pair, m_chi/2 for quaternionic type.
CASES = [
    ("Z2 regular", ab(2), 2), ("Z3 regular", ab(3), 2), ("Z4 regular", ab(4), 3),
    ("Z2^2 regular", ab(2, 2), 4), ("Z5 regular", ab(5), 3), ("Z6 regular", ab(6), 4),
    ("S3 regular", regular(dih(3)), 4), ("Z8 regular", ab(8), 5),
    ("Z4 x Z2 regular", ab(4, 2), 6), ("Z2^3 regular", ab(2, 2, 2), 8),
    ("D4 (order 8) regular", regular(dih(4)), 6), ("Q8 regular", regular(Q8), 5),
    ("Z9 regular", ab(9), 5), ("Z3^2 regular", ab(3, 3), 5),
    ("D5 (order 10) regular", regular(dih(5)), 6), ("Z12 regular", ab(12), 7),
    ("Z2^2 x Z3 regular", ab(2, 2, 3), 8), ("A4 regular", regular(A4), 5),
    ("D6 (order 12) regular", regular(dih(6)), 8), ("Z13 regular", ab(13), 7),
    ("Z2^4 regular", ab(2, 2, 2, 2), 16), ("S4 regular", regular(S4), 10),
    ("Q8 x Z3 regular", regular(direct(Q8, cyc(3))), 11),
    ("S3 x S3 regular", regular(direct(dih(3), dih(3))), 16),
    ("A5 regular", regular(A5), 16), ("Z2^2 x Z15 regular", ab(2, 2, 15), 32),
    ("Z4^3 regular", ab(4, 4, 4), 36), ("Z2^6 regular", ab(2, 2, 2, 2, 2, 2), 64),
    ("Q8 x Q8 regular", regular(direct(Q8, Q8)), 28),
    ("S4 on 4 points", (S4, 4), 2), ("D5 on 5 points", (dih(5), 5), 3),
    ("A5 on 5 points", (A5, 5), 2), ("D13 on 13 points", (dih(13), 13), 7),
    ("S5 on the 10 pairs", (on_pairs([(1, 0, 2, 3, 4), (1, 2, 3, 4, 0)], 5), 10), 3),
    ("S6 on the 15 pairs", (on_pairs([(1, 0, 2, 3, 4, 5), (1, 2, 3, 4, 5, 0)], 6), 15), 3),
    ("Q8 x S3 on 8 x 3 points", (on_product(regular(Q8)[0], dih(3)), 24), 10),
]
small = []
for name, (gens, N), length in CASES:
    K = invariant_net(gens, N, 2000 if N <= 24 else 10 ** 6)
    nodes = range(N) if N <= 16 else (0, N // 3, N - 1)
    # A rank modulo a prime equal to N is the exact rank, because no rank exceeds N.
    dim = krylov_dim_mod if length == N > 16 else krylov_dim
    dims = {dim(K, x) for x in nodes}
    check(f"{name}: N = {N}, a test net has visible dimension {length} from "
          f"{'every node' if N <= 16 else 'three nodes'}; the bound is {bound(N)}",
          (sorted(dims), length <= bound(N)), ([length], True))
    if N <= 13:
        small.append((K, dims))
check(f"the {len(small)} test nets with N <= 13: visible dimension = number of distinct eigenvalues of the same matrix (trace rank)",
      [{distinct_eigenvalues(K)} for K, _ in small], [dims for _, dims in small])

# =========================================================================
PART = "Thm 3, 4"  # all groups generated by two permutations, N <= 6


def cycle_type(p):
    seen, t = set(), []
    for i in range(len(p)):
        n, j = 0, i
        while j not in seen:
            seen.add(j)
            j = p[j]
            n += 1
        if n:
            t.append(n)
    return tuple(sorted(t))


EXPECT = {1: (1, 1), 2: (3, 1), 3: (12, 1), 4: (80, 5), 5: (548, 7), 6: (5408, 83)}
for N in range(1, 7):
    perms = list(permutations(range(N)))
    reps, nets, pairs = {}, {}, 0
    for p in perms:
        reps.setdefault(cycle_type(p), p)
    for a in reps.values():
        for b in perms:
            if is_transitive([a, b], N):
                pairs += 1
                lab, k = pair_classes([a, b], N)
                nets.setdefault(tuple(map(tuple, lab)), ([a, b], lab, k))
    check(f"N = {N}: transitive pairs of generators and distinct invariance patterns",
          (pairs, len(nets)), EXPECT[N])
    same = within = iff = True
    types = {}
    for gens, lab, k in nets.values():
        w = RNG.distinct(k, 3000)
        K = [[w[c] for c in r] for r in lab]
        dims = {krylov_dim(K, x) for x in range(N)}
        v = min(dims)
        same &= dims == {distinct_eigenvalues(K)}
        within &= v <= bound(N)
        t = group_type(aut(K), N)
        iff &= (v == bound(N)) == (t is not None)
        types[t] = types.get(t, 0) + 1
    found = ", ".join(f"{types[t]} of type {'A = B' if t == 'E' else t}" for t in "EAB" if t in types)
    check(f"N = {N}: every node sees one dimension per distinct eigenvalue, at most {bound(N)}", same and within)
    check(f"N = {N}: the bound is attained exactly when Aut(K) is of type A or B ({found}; "
          f"{types.get(None, 0)} patterns stay below)", iff)

# =========================================================================
PART = "Thm 3"  # an integer net attaining the bound for every N


def extremal_net(N):
    r, m = two_part(N)
    K = [[0] * N for _ in range(N)]
    for e in range(2 ** r):
        for j in range(m):
            x = e * m + j
            if m > 1:
                K[x][e * m + (j + 1) % m] += 1
                K[x][e * m + (j - 1) % m] += 1
            for i in range(r):
                K[x][(e ^ (1 << i)) * m + j] += 3 * 2 ** i
    return K


ranks = {}
for N in range(1, 49):
    ranks[N] = krylov_dim(extremal_net(N), N // 2)
check("cycle weight 1 and flip weights 3, 6, 12, ... see 2^(r-1)(m+1) dimensions for every N = 1..48",
      ranks, {N: bound(N) for N in range(1, 49)})
check("the values of N <= 48 with full visibility v = N are the powers of two",
      [N for N in ranks if ranks[N] == N], [1, 2, 4, 8, 16, 32])

# =========================================================================
PART = "Thm 4"  # both extremal types occur as full automorphism groups


def dihedral_net(mods, extra):
    """A net invariant under the regular action of Dih(M) x (Z/2)^extra."""
    M = list(product(*[range(n) for n in mods]))
    El = [(u, s, e) for u in M for s in (0, 1) for e in range(2 ** extra)]

    def mu(g, h):
        u = tuple((a + (-b if g[1] else b)) % n for a, b, n in zip(g[0], h[0], mods))
        return u, g[1] ^ h[1], g[2] ^ h[2]

    def iv(g):
        return g if g[1] else (tuple(-a % n for a, n in zip(g[0], mods)), 0, g[2])

    vals, f = iter(RNG.distinct(len(El), 3000)), {}
    for g in El:
        if g not in f:
            f[g] = f[iv(g)] = next(vals)
    return [[f[mu(iv(x), y)] for y in El] for x in El]


for mods, extra in [((3,), 0), ((5,), 0), ((3, 3), 0), ((3,), 1), ((7,), 0), ((5,), 1), ((3,), 2)]:
    K = dihedral_net(mods, extra)
    N, G = len(K), aut(K)
    name = "Dih(" + " x ".join(f"Z{n}" for n in mods) + ")" + (f" x Z2^{extra}" if extra else "")
    check(f"{name}: v = {bound(N)} of {N}, and Aut(K) is of type B, regular and non-abelian",
          (krylov_dim(K, 0), len(G), group_type(G, N), any(mul(a, b) != mul(b, a) for a in G for b in G)),
          (bound(N), N, "B", True))
for mods in [(3,), (5,), (3, 3), (2, 3), (2, 9), (2, 2, 3), (2, 5), (2, 2, 2, 3)]:
    gens, N = ab(*mods)
    K = invariant_net(gens, N)
    G = aut(K)
    check(f"translations of {' x '.join(f'Z{n}' for n in mods)}: v = {bound(N)} of {N}, and Aut(K) is of type A with {2 * N} elements",
          (krylov_dim(K, 0), len(G), group_type(G, N)), (bound(N), 2 * N, "A"))
for r in (1, 2, 3, 4):
    gens, N = ab(*[2] * r)
    K = invariant_net(gens, N)
    G = aut(K)
    check(f"Z2^{r}: full visibility {N} of {N}, and Aut(K) is Z2^{r} acting regularly",
          (krylov_dim(K, 0), len(G), group_type(G, N)), (N, N, "E"))

# =========================================================================
PART = "Thm 6"  # nets K(x,y) = w(x+y) on F_2^r

check("weights 1, 2, ..., 2^(r-1) on a basis: the transform takes the 2^r odd-spaced values -(2^r-1), ..., 2^r-1, r = 1..10",
      all(sorted(walsh(on_basis([2 ** i for i in range(r)]))) == list(range(-(2 ** r - 1), 2 ** r, 2)) for r in range(1, 11)))
check("six equal bit flips see 7 of 64 dimensions", len(set(walsh(on_basis([1] * 6)))), 7)
check("the six flips with weights 1, 2, 4, 8, 16, 32 see 64 of 64", len(set(walsh(on_basis([1, 2, 4, 8, 16, 32])))), 64)
agree = True
for _ in range(400):
    r = 1 + RNG.below(5)
    a = [1 + RNG.below(20) for _ in range(r)]
    free = not any(any(e) and sum(x * y for x, y in zip(e, a)) == 0 for e in product((-1, 0, 1), repeat=r))
    agree &= injective(on_basis(a)) == free
check("on a basis: injective transform iff no nonzero relation with coefficients -1, 0, 1 (400 test weight lists)", agree)


def orbits(maps, size):
    lab, k = [-1] * size, 0
    for t in range(size):
        if lab[t] < 0:
            lab[t], st = k, [t]
            while st:
                a = st.pop()
                for h in maps:
                    if lab[h[a]] < 0:
                        lab[h[a]] = k
                        st.append(h[a])
            k += 1
    return lab, k


# F_4 = {0, 1, omega, omega^2} coded 0, 1, 2, 3; multiplication by omega is 1 -> 2 -> 3 -> 1.
def omega(x):
    return sum((0, 2, 3, 1)[x >> 2 * s & 3] << 2 * s for s in range(3))


def slots(p):
    return lambda x: sum((x >> 2 * p[s] & 3) << 2 * s for s in range(3))


SYM = {"multiplication by omega": [omega], "permutations of the three slots": [slots((1, 0, 2)), slots((1, 2, 0))]}
SYM["both"] = SYM["multiplication by omega"] + SYM["permutations of the three slots"]
for (name, maps), count in zip(SYM.items(), (22, 20, 8)):
    tab = [[h(t) for t in range(64)] for h in maps]
    dual = [[sum(odd(g & h[1 << i]) << i for i in range(6)) for g in range(64)] for h in tab]
    lab, k = orbits(tab, 64)
    dlab, dk = orbits(dual, 64)
    reached = set()
    for v in range(1, dk + 1):                  # prescribe v values on the dual orbits, transform back
        w = walsh([min(c, v - 1) for c in dlab])
        if all(w[h[t]] == w[t] for h in tab for t in range(64)):
            reached.add(len(set(walsh(w))))
    check(f"F_4^3 with {name}: {count} orbits on the points and on the characters, and exactly the values 1..{count} occur",
          (k, dk, reached), (count, count, set(range(1, count + 1))))

# The three-phase waves of section 39.20: R_a = T_a R_42 T_a with T_a(w) = w xor a xor 42, where
# R_42 fixes the digit 2 and cycles 0 -> 1 -> 3 -> 0 on each of the three quaternary digits.
R42 = [sum((1, 3, 2, 0)[w >> 2 * s & 3] << 2 * s for s in range(3)) for w in range(64)]
waves = [tuple(R42[w ^ a ^ 42] ^ a ^ 42 for w in range(64)) for a in range(64)]
back = inverse(waves[0])
check("the 64 three-phase waves of section 39.20 are w -> omega(w + a) + a, and R_a R_0^(-1) runs through all 64 translations",
      (all(R[w] == omega(w ^ a) ^ a for a, R in enumerate(waves) for w in range(64)),
       {mul(R, back) for R in waves} == {tuple(w ^ c for w in range(64)) for c in range(64)}), (True, True))

# =========================================================================
PART = "Thm 7"  # the cheapest integral weights


def l1_ball(n, W):
    if n == 0:
        yield ()
        return
    for a in range(-W, W + 1):
        for t in l1_ball(n - 1, W - abs(a)):
            yield (a,) + t


for r, size in ((1, 3), (2, 63), (3, 48639)):
    n = 2 ** r - 1
    total = good = 0
    shape = True
    for w in l1_ball(n, n):
        total += 1
        if injective((0,) + w):
            good += 1
            supp = [t + 1 for t, a in enumerate(w) if a]
            span = {0}
            for t in supp:
                span |= {s ^ t for s in span}
            shape &= sorted(abs(a) for a in w if a) == [2 ** i for i in range(r)] and len(span) == 2 ** r
    count = prod(2 ** r - 2 ** i for i in range(r)) * 2 ** r
    check(f"r = {r}: among the {size} signed integer vectors of total weight <= {n}, the {count} injective ones are "
          f"exactly the weights +-1, +-2, ..., +-2^(r-1) on ordered bases", (total, good, shape), (size, count, True))
check("sum of squares for binary weights equals (4^r - 1)/3, r = 1..10",
      all(3 * sum(4 ** i for i in range(r)) == 4 ** r - 1 for r in range(1, 11)))

# =========================================================================
PART = "Thm 8"  # simple graphs on 2^r m vertices with 2^r simple eigenvalues


def connection_sets(d, m):
    """The sets S_t of the proof: |S_t| = d(t) for t != 0, and the parity set S_0."""
    S = [set() for _ in d]
    for t in range(1, len(d)):
        half, one = divmod(d[t], 2)
        S[t] = {0} if one else set()
        for a in range(1, half + 1):
            S[t] |= {a, m - a}
    for a in range(1, (m - 1) // 2 + 1):
        if (sum(a in S[t] for t in range(1, len(d))) + (a == 1)) % 2:
            S[0] |= {a, m - a}
    return S


def poly_rem(p, q):                             # q monic, coefficients from degree 0
    p = list(p)
    for i in range(len(p) - 1, len(q) - 2, -1):
        c = p[i]
        if c:
            for j, b in enumerate(q):
                p[i - len(q) + 1 + j] -= c * b
    return p[:len(q) - 1]


def poly_div(p, q):
    p, out = list(p), [0] * (len(p) - len(q) + 1)
    for i in range(len(p) - 1, len(q) - 2, -1):
        c = out[i - len(q) + 1] = p[i]
        for j, b in enumerate(q):
            p[i - len(q) + 1 + j] -= c * b
    return out


def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                p = poly_div(p, cyclotomic(d))
        memo[n] = p
    return memo[n]


def simple_eigenvalues(S, m):
    """Eigenvalues of the Cayley graph of F_2^r x Z/m with connection set {(t,a): a in S[t]}.

    Returns (list of the eigenvalues of the characters (xi,0), True if they are distinct and
    none of them is an eigenvalue of a character (xi,j) with j != 0).  An eigenvalue with
    j != 0 is an element of Z[zeta_m]; it is rational iff its remainder modulo the cyclotomic
    polynomial is constant.  Eigenvalues with j != 0 occur for j and -j, so they are multiple."""
    q = len(S)
    c = [walsh([int(a in S[t]) for t in range(q)]) for a in range(m)]       # c[a][xi]
    lam = [sum(c[a][xi] for a in range(m)) for xi in range(q)]
    ok, values, phi = len(set(lam)) == q, set(lam), cyclotomic(m)
    for xi in range(q):
        for j in range(1, (m - 1) // 2 + 1):
            p = [0] * m
            for a in range(m):
                p[j * a % m] += c[a][xi]
            rem = poly_rem(p, phi)
            if not any(rem[1:]) and rem[0] in values:
                ok = False
    return lam, ok


def valid(S, m):
    return 0 not in S[0] and all(-a % m in s for s in S for a in s)


def graph_ok(d, m):
    S = connection_sets(d, m)
    return (all(len(S[t]) == d[t] <= m for t in range(1, len(d))) and valid(S, m)
            and injective(d) and simple_eigenvalues(S, m)[1])


fam = [(r, m) for r in range(1, 7) for m in range(3, 64, 2) if 2 * m >= 2 ** r and 2 ** r * m <= 1400]
check(f"binary weights give a simple graph with 2^r simple eigenvalues for all {len(fam)} pairs r = 1..6, odd m >= 2^(r-1), 3 <= m < 64, 2^r m <= 1400",
      [(r, m) for r, m in fam if not graph_ok(on_basis([2 ** i for i in range(r)]), m)], [])
tested, bad, sharp = {}, 0, True
for r, m in [(2, 3), (2, 9), (2, 15), (3, 5), (3, 9), (3, 15), (3, 21), (4, 7), (4, 9), (4, 15), (4, 25), (4, 45)]:
    tested[r, m] = 0
    while tested[r, m] < 8:
        d = [0] + [RNG.below(m + 1) for _ in range(2 ** r - 1)]
        if m < 16 and r == 4:                   # sparse supports are injective more often
            d = [a if RNG.below(3) == 0 or t & (t - 1) == 0 else 0 for t, a in enumerate(d)]
        if injective(d):
            tested[r, m] += 1
            bad += not graph_ok(d, m)
            sharp &= 3 * max(d) ** 2 >= 2 ** (r + 2) - 8
check(f"{sum(tested.values())} injective test functions d with 12 pairs (r,m), prime and composite m: the graph of the proof has 2^r simple eigenvalues", bad, 0)
check("the same functions satisfy 3 max(d)^2 >= 2^(r+2) - 8", sharp)

# The graph with 112 vertices.
S = [set() for _ in range(16)]
S[1], S[2], S[4], S[8] = {0, 1, 6}, {0, 1, 2, 5, 6}, {1, 2, 3, 4, 5, 6}, set(range(7))
V = [(e, z) for e in range(16) for z in range(7)]
at = {v: i for i, v in enumerate(V)}
A = [[0] * 112 for _ in V]
for (e, z), i in at.items():
    for t in range(16):
        for a in S[t]:
            A[i][at[e ^ t, (z + a) % 7]] += 1
check("112 vertices: symmetric 0/1 adjacency matrix, no loops, degree 21",
      (A == [list(c) for c in zip(*A)], {x for r in A for x in r}, sum(A[i][i] for i in range(112)), {sum(r) for r in A}),
      (True, {0, 1}, 0, {21}))
seen, st = {0}, [0]
while st:
    for y, a in enumerate(A[st.pop()]):
        if a and y not in seen:
            seen.add(y)
            st.append(y)
check("112 vertices: connected", len(seen), 112)
lam, ok = simple_eigenvalues(S, 7)
signs = sorted(sum(s * a for s, a in zip(e, (3, 5, 6, 7))) for e in product((1, -1), repeat=4))
check("112 vertices: the 16 numbers +-3+-5+-6+-7 are distinct eigenvalues, and no character (xi,j), j != 0, repeats one",
      (sorted(lam), len(set(signs)), ok), (signs, 16, True))
P = 2147483647
check("112 vertices: rank of A - c modulo a prime is 111 for each of these 16 numbers c, so each has multiplicity 1",
      {rank_mod([[a - (c if i == j else 0) for j, a in enumerate(r)] for i, r in enumerate(A)], P) for c in signs}, {111})

PART = "Cor 9"  # which odd m allow 2^r simple eigenvalues
check("r = 3, m = 3: none of the 4^7 = 16384 functions with values 0..3 has an injective transform",
      sum(injective((0,) + d) for d in product(range(4), repeat=7)), 0)


def flat_search(top):
    """All d on F_2^4 \\ 0 with values 0..top that satisfy the necessary inequality
    sum (d - top/2)^2 >= 70, up to GL_4(F_2) acting on the set T of points with
    0 < d < top.  Returns (functions covered, functions tested, injective ones found)."""
    P = [0] + [sum((-1 if odd(x & t) else 1) << 8 * x for x in range(16)) for t in range(1, 16)]
    base = sum(128 << 8 * x for x in range(16))         # one byte per character
    lin = lambda c: [0] + [(c[0] if t & 1 else 0) ^ (c[1] if t & 2 else 0) ^ (c[2] if t & 4 else 0)
                           ^ (c[3] if t & 8 else 0) for t in range(1, 16)]
    gl = [lin((3, 2, 4, 8)), lin((2, 4, 8, 1))]          # a transvection and a cyclic shift
    covered = tested = found = 0
    for k in range(16):
        if (15 - k) * top * top + k * (top - 2) ** 2 < 280:
            break                                        # too many intermediate values
        mids = [v for v in product(range(1, top), repeat=k)
                if (15 - k) * top * top + sum((2 * a - top) ** 2 for a in v) >= 280]
        seen = set()
        for T in combinations(range(1, 16), k):
            if T in seen:
                continue
            orbit, st = {T}, [T]
            while st:
                s = st.pop()
                for g in gl:
                    u = tuple(sorted(g[a] for a in s))
                    if u not in orbit:
                        orbit.add(u)
                        st.append(u)
            seen |= orbit
            step = [top * P[t] for t in range(1, 16) if t not in T]
            size = 1 << len(step)
            covered += len(orbit) * len(mids) * size
            tested += len(mids) * size
            for v in mids:
                x, on = base + sum(a * P[t] for a, t in zip(v, T)), 0
                if len(set(x.to_bytes(16, "little"))) == 16:
                    found += 1
                for i in range(1, size):                 # Gray code over the values 0 and top
                    b = (i & -i).bit_length() - 1
                    on ^= 1 << b
                    x += step[b] if on >> b & 1 else -step[b]
                    if len(set(x.to_bytes(16, "little"))) == 16:
                        found += 1
    return covered, tested, found


covered, tested, found = flat_search(5)
check("r = 4, values 0..5: number of functions allowed by the inequality", covered, 1395392512)
check(f"r = 4, values 0..5: none of them has an injective transform ({tested} tested up to GL_4(F_2))", found, 0)
D4 = [0, 1, 6, 4, 2, 0, 3, 0, 2, 5, 6, 3, 3, 6, 6, 0]
check("r = 4: an injective function with largest value 6 exists", (max(D4), injective(D4)), (6, True))
D5 = [0, 8, 8, 8, 8, 8, 0, 8, 0, 8, 0, 0, 8, 8, 8, 6, 8, 0, 0, 0, 8, 0, 0, 0, 4, 8, 3, 3, 0, 0, 0, 8]
check("r = 5: an injective function with largest value 8 gives a graph on 32 * 9 = 288 vertices with 32 simple eigenvalues",
      (max(D5), len(D5), graph_ok(D5, 9)), (8, 32, True))
D6 = [0] + [int(x) for x in ("21 0 0 0 0 9 21 0 0 0 21 0 0 21 0 21 0 21 21 0 21 2 21 21 0 0 0 21 21 0 0 21 21 21 16 "
                             "21 21 8 0 0 0 21 21 0 0 0 21 21 21 21 21 21 0 0 0 0 0 0 21 21 21 21 21").split()]
check("r = 6: a graph on 64 * 21 = 1344 vertices has 64 simple eigenvalues",
      (max(D6), len(D6), graph_ok(D6, 21)), (21, 64, True))
family, fine = [3, 5, 6, 7], []
for r in range(4, 13):
    m = 7 if r == 4 else 7 * 2 ** (r - 4) + 1
    fine.append(injective(on_basis(family)) and max(family) <= m < 2 ** (r - 1) and m % 2 == 1)
    family = [1] + [2 * a for a in family]
check("r = 4..12: the weights {3,5,6,7} and their doublings with 1 added are injective and fit below an odd m < 2^(r-1)", all(fine))
least = []
for r in range(2, 7):
    m = 1
    while 3 * m * m < 2 ** (r + 2) - 8:
        m += 2
    least.append(m)
check("least odd m allowed by 3m^2 >= 2^(r+2) - 8 for r = 2..6", least, [3, 3, 5, 7, 11])

# =========================================================================
PART = "Prop 10"  # without transitivity

path = [[0, 1, 0], [1, 0, 1], [0, 1, 1]]
check("path on three nodes with one loop: dimension 3 from every node, trivial automorphism group",
      ([krylov_dim(path, x) for x in range(3)], len(aut(path))), ([3, 3, 3], 1))
check("its characteristic polynomial x^3 - x^2 - 2x + 1 has no rational root", [x ** 3 - x ** 2 - 2 * x + 1 for x in (1, -1)], [-1, 1])


class R5:
    """a + b sqrt 5 with rational a, b."""

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(s, o):
        return R5(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        return R5(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        return R5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)

    def __truediv__(s, o):
        n = o.a * o.a - 5 * o.b * o.b
        return s * R5(o.a / n, -o.b / n)

    def __bool__(s):
        return bool(s.a or s.b)


# Icosahedron: 12 vertices (0, +-1, +-phi) and cyclic shifts, adjacent iff the inner product is phi.
ZERO, ONE, PHI = R5(0), R5(1), R5(Fraction(1, 2), Fraction(1, 2))
pts = []
for a, b in product((1, -1), repeat=2):
    u, v = R5(a), R5(b) * PHI
    pts += [(ZERO, u, v), (v, ZERO, u), (u, v, ZERO)]
ico = [[int(not (sum((p * q for p, q in zip(u, v)), ZERO) - PHI)) for v in pts] for u in pts]
check("icosahedron: 12 vertices of degree 5", [sum(r) for r in ico], [5] * 12)


def jewel_dim(c, x):
    """Dimension seen from node x (0 = centre) for the random walk with central bond weight c."""
    B = [[ZERO] + [c] * 12] + [[c] + [R5(a) for a in r] for r in ico]
    W = [[b / sum(r, ZERO) for b in r] for r in B]
    v, rows = [ONE if i == x else ZERO for i in range(13)], []
    while True:
        u = v
        for r, p in rows:
            if u[p]:
                q = u[p]
                u = [a - q * b for a, b in zip(u, r)]
        p = next((i for i, a in enumerate(u) if a), None)
        if p is None:
            return len(rows)
        rows.append(([a / u[p] for a in u], p))
        v = [sum((a * b for a, b in zip(r, v) if a and b), ZERO) for r in W]


for label, c, outer in (("1 (the net of the book)", R5(1), 4), ("2", R5(2), 5), ("1/2", R5(Fraction(1, 2)), 5), ("sqrt 5", R5(0, 1), 4)):
    check(f"13 jewels, central bond weight {label}: an outer jewel sees {outer} dimensions, the centre 2",
          (jewel_dim(c, 1), jewel_dim(c, 0)), (outer, 2))
J = [[0] + [1] * 12] + [[1] + r for r in ico]
J[0][0] = 7                                     # mark the centre
G = aut(J)
fixers = [g for g in G if g[1] == 1]
check("13 jewels: 120 automorphisms fix the centre, and the 10 that also fix an outer jewel have 5 orbits",
      (len(G), len(fixers), orbits(fixers, 13)[1]), (120, 10, 5))

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
