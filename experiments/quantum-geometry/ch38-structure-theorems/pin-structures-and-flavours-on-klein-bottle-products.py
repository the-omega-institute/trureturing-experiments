#!/usr/bin/env python3
"""Finite checks for spinors on products of flat Klein bottles and circles.

Almost every matrix that occurs is monomial: it permutes the basis vectors and
multiplies them by roots of unity.  Such matrices are stored as a permutation and a
list of exponents modulo Q = 480, so products and comparisons are exact.

A linear system whose equations have the form  x_b = zeta^k x_a  is a graph with a
phase on every edge.  Its solution space has one dimension for every connected
component in which the phases around all closed paths multiply to 1.  The kernels of the
symmetric differences and the spaces of intertwiners are counted this way, exactly.

Nullities of the lattice Dirac operator itself are computed by elimination modulo one
prime p.  The rank can only drop under reduction, so the nullity modulo p is an upper
bound for the nullity over the complex numbers.  Together with the exact count above,
which is a lower bound, equality of the two numbers gives the nullity.

The statements and proofs are in pin-structures-and-flavours-on-klein-bottle-products.md.

Run: python3 experiments/quantum-geometry/ch38-structure-theorems/pin-structures-and-flavours-on-klein-bottle-products.py
"""
import random
import sys
from fractions import Fraction
from itertools import combinations, product

CHECKS = 0
FAILURES = 0
RNG = random.Random(38343)


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


# --------------------------------------------------------------------------
# Monomial matrices: M e_j = zeta^ph[j] e_perm[j], zeta of order Q
# --------------------------------------------------------------------------

Q = 480
HALF = Q // 2                                        # zeta^HALF = -1
QUARTER = Q // 4                                     # zeta^QUARTER = i


class Mono:
    __slots__ = ("perm", "ph")

    def __init__(self, perm, ph):
        self.perm = tuple(perm)
        self.ph = tuple(k % Q for k in ph)

    def __matmul__(self, other):
        return Mono([self.perm[j] for j in other.perm],
                    [k + self.ph[j] for j, k in zip(other.perm, other.ph)])

    def __eq__(self, other):
        return self.perm == other.perm and self.ph == other.ph

    def times(self, k):
        """The matrix multiplied by zeta^k."""
        return Mono(self.perm, [x + k for x in self.ph])

    def inverse(self):
        perm, ph = [0] * len(self.perm), [0] * len(self.perm)
        for j, (i, k) in enumerate(zip(self.perm, self.ph)):
            perm[i], ph[i] = j, -k
        return Mono(perm, ph)

    def is_scalar(self):
        return self.perm == tuple(range(len(self.perm))) and len(set(self.ph)) == 1

    def trace_zero(self):
        """For entries in {1, i, -1, -i}: is the trace 0?"""
        t = [0, 0, 0, 0]
        for j, (i, k) in enumerate(zip(self.perm, self.ph)):
            if i == j:
                t[k // QUARTER] += 1
        return t[0] == t[2] and t[1] == t[3]


def one(n):
    return Mono(range(n), [0] * n)


def kron(a, b):
    n = len(b.perm)
    return Mono([i * n + j for i in a.perm for j in b.perm], [x + y for x in a.ph for y in b.ph])


def kron_all(ms):
    out = one(1)
    for m in ms:
        out = kron(out, m)
    return out


def direct_sum(a, b):
    n = len(a.perm)
    return Mono(a.perm + tuple(n + i for i in b.perm), a.ph + b.ph)


def multiply(ms, n):
    out = one(n)
    for m in ms:
        out = out @ m
    return out


ID2 = one(2)
SX = Mono((1, 0), (0, 0))
SZ = Mono((0, 1), (0, HALF))
SY = Mono((1, 0), (QUARTER, -QUARTER))
SZX = SZ @ SX                                        # [[0, 1], [-1, 0]]


def jordan_wigner(count, middle):
    """count <= 2 q + 1 pairwise anticommuting matrices of size 2^q, q = count // 2."""
    q = count // 2
    out = []
    for k in range(q):
        out += [kron_all([SZ] * k + [x] + [ID2] * (q - k - 1)) for x in (SX, middle)]
    out.append(kron_all([SZ] * q))
    return out[:count]


def gammas(dim):
    """Irreducible gamma matrices with square 1 in dimension dim."""
    return jordan_wigner(dim, SY) if dim > 1 else [one(1)]


def throat_factors(gs, r):
    gamma5 = multiply(gs, len(gs[0].perm))
    return [gs[2 * i] @ gamma5 for i in range(r)]


def anticommute(a, b):
    return a @ b == (b @ a).times(HALF)


# --------------------------------------------------------------------------
# Systems of equations x_b = zeta^k x_a
# --------------------------------------------------------------------------

def solution_basis(size, equations):
    """equations: triples (a, b, k) with x_b = zeta^k x_a.
    Returns the balanced components as dictionaries {index: exponent}, a basis of solutions."""
    parent = list(range(size))
    shift = [0] * size                               # x_v = zeta^shift[v] x_parent[v]
    balanced = [True] * size

    def find(v):
        path = []
        while parent[v] != v:
            path.append(v)
            v = parent[v]
        total = 0
        for w in reversed(path):
            total = (total + shift[w]) % Q
            shift[w] = total
            parent[w] = v
        return v

    for a, b, k in equations:
        ra, rb = find(a), find(b)
        sa = shift[a] if a != ra else 0
        sb = shift[b] if b != rb else 0
        if ra == rb:
            if (sb - sa - k) % Q:
                balanced[ra] = False
        else:                                        # x_b = z^sb x_rb = z^(k+sa) x_ra
            parent[rb] = ra
            shift[rb] = (k + sa - sb) % Q
            balanced[ra] = balanced[ra] and balanced[rb]
    basis = {}
    for v in range(size):
        root = find(v)
        if balanced[root]:
            basis.setdefault(root, {})[v] = shift[v] if v != root else 0
    return list(basis.values())


def fixed_vectors(mats):
    """Basis of the common fixed space of monomial matrices: v[perm j] = zeta^ph[j] v[j]."""
    size = len(mats[0].perm)
    return solution_basis(size, [(j, s.perm[j], s.ph[j]) for s in mats for j in range(size)])


# --------------------------------------------------------------------------
# A prime p = 1 mod Q and elimination over F_p
# --------------------------------------------------------------------------

def find_prime():
    p = (10 ** 9 // Q) * Q + 1
    while True:
        p += Q
        if p % 3 and p % 5 and all(p % d for d in range(7, int(p ** 0.5) + 2, 2)):
            return p


P = find_prime()
ZETA = next(z for z in (pow(a, (P - 1) // Q, P) for a in range(2, 500))
            if all(pow(z, Q // q, P) != 1 for q in (2, 3, 5)))
POWER = [pow(ZETA, k, P) for k in range(Q)]


def rank_mod_p(rows):
    """Rank over F_p of sparse rows {column: value}."""
    pivots = {}
    rank = 0
    for row in rows:
        row = {c: v % P for c, v in row.items() if v % P}
        while row:
            c = min(row)
            if c not in pivots:
                inv = pow(row[c], -1, P)
                pivots[c] = {k: v * inv % P for k, v in row.items()}
                rank += 1
                break
            f = row[c]
            for k, v in pivots[c].items():
                w = (row.get(k, 0) - f * v) % P
                if w:
                    row[k] = w
                else:
                    row.pop(k, None)
    return rank


# --------------------------------------------------------------------------
# Deck actions on Z^D, D = 2r + s, coordinates (u_1, v_1, ..., u_r, v_r, t_1, ..., t_s)
# --------------------------------------------------------------------------

def split_point(u, v, n, m):
    """(u, v) = A^p B^q (u0, v0) with 0 <= u0 < n and 0 <= v0 < m, returned as (u0, v0, p, q)."""
    q, v0 = divmod(v, m)
    w = u if q % 2 == 0 else -u                      # (-1)^q u = u0 + (-1)^q p n
    k, u0 = divmod(w, n)
    return u0, v0, (k if q % 2 == 0 else -k), q


class Action:
    """S_{A_i} = 1 x G_i, S_{B_i} = X_i x F_i, S_{T_k} = 1 x H_k on fields Z^D -> C^N x C^f."""

    def __init__(self, n, m, L, F, G=None, H=None):
        self.n, self.m, self.L = list(n), list(m), list(L)
        self.r, self.s = len(n), len(L)
        self.D = 2 * self.r + self.s
        self.f = len(F[0].perm)
        gs = gammas(self.D)
        self.N = len(gs[0].perm)
        self.dim = self.N * self.f
        flavour, spin = one(self.f), one(self.N)
        self.gamma = [kron(g, flavour) for g in gs]
        xs = throat_factors(gs, self.r)
        self.SA = [kron(spin, g) for g in (G or [flavour] * self.r)]
        self.SB = [kron(x, a) for x, a in zip(xs, F)]
        self.ST = [kron(spin, h) for h in (H or [flavour] * self.s)]
        self.sites = list(product(*[range(k) for pair in zip(self.n, self.m) for k in pair],
                                  *[range(k) for k in self.L]))
        self.index = {x: j for j, x in enumerate(self.sites)}
        self.powers = {}

    def power(self, kind, i, k):
        if (kind, i, k) not in self.powers:
            base = {"A": self.SA, "B": self.SB, "T": self.ST}[kind][i]
            self.powers[kind, i, k] = multiply([base if k > 0 else base.inverse()] * abs(k), self.dim)
        return self.powers[kind, i, k]

    def reduce(self, y):
        """y = g y0 with y0 in the fundamental domain; returns (y0, S_g)."""
        s = None
        y0 = list(y)
        steps = []
        for i in range(self.r):
            a, b = y[2 * i], y[2 * i + 1]
            if not (0 <= a < self.n[i] and 0 <= b < self.m[i]):
                y0[2 * i], y0[2 * i + 1], p, q = split_point(a, b, self.n[i], self.m[i])
                steps += [("A", i, p), ("B", i, q)]
        for k in range(self.s):
            t = y[2 * self.r + k]
            if not 0 <= t < self.L[k]:
                w, y0[2 * self.r + k] = divmod(t, self.L[k])
                steps.append(("T", k, w))
        for kind, i, k in steps:
            if k:
                s = self.power(kind, i, k) if s is None else s @ self.power(kind, i, k)
        return tuple(y0), s or one(self.dim)

    def relations(self):
        """Do the relators of the deck group go to 1?"""
        ok = all(b @ a @ b.inverse() @ a == one(self.dim) for a, b in zip(self.SA, self.SB))
        gens = [("A", i, x) for i, x in enumerate(self.SA)] + [("B", i, x) for i, x in enumerate(self.SB)] \
            + [("T", i, x) for i, x in enumerate(self.ST)]
        for (ka, i, x), (kb, j, y) in combinations(gens, 2):
            if not (ka == "A" and kb == "B" and i == j):
                ok = ok and x @ y == y @ x
        return ok

    def neighbours(self):
        """(index of x, mu, (index, S) at x + e_mu, (index, S) at x - e_mu)."""
        for x in self.sites:
            for mu in range(self.D):
                out = []
                for d in (1, -1):
                    y = x[:mu] + (x[mu] + d,) + x[mu + 1:]
                    y0, s = self.reduce(y)
                    out.append((self.index[y0], s))
                yield self.index[x], mu, out[0], out[1]

    def constants(self):
        return fixed_vectors(self.SA + self.SB + self.ST)

    def difference_kernel(self):
        """Fields with psi(x + e_mu) = psi(x - e_mu) for all x and mu."""
        def equations():
            for _, _, (a, sa), (b, sb) in self.neighbours():
                ia, ib = sa.inverse(), sb.inverse()
                for c in range(self.dim):            # component c: z^ka psi(a)[ja] = z^kb psi(b)[jb]
                    ja, jb = ia.perm[c], ib.perm[c]
                    yield a * self.dim + ja, b * self.dim + jb, sa.ph[ja] - sb.ph[jb]
        return solution_basis(len(self.sites) * self.dim, equations())

    def operator_rows(self, c=1, w0=0, w1=0):
        """c sum gamma_mu (tau - tau^-1) + w0 + w1 sum (2 - tau - tau^-1) over F_p."""
        d = self.dim
        rows = [dict() for _ in range(len(self.sites) * d)]
        for j, row in enumerate(rows):
            row[j] = (w0 + 2 * self.D * w1) % P
        for x, mu, plus, minus in self.neighbours():
            for sign, (a, s) in ((1, plus), (-1, minus)):
                hop = self.gamma[mu] @ s
                for j in range(d):
                    row = rows[x * d + hop.perm[j]]
                    row[a * d + j] = (row.get(a * d + j, 0) + sign * c * POWER[hop.ph[j]]) % P
                    if w1:
                        row = rows[x * d + s.perm[j]]
                        row[a * d + j] = (row.get(a * d + j, 0) - w1 * POWER[s.ph[j]]) % P
        return rows

    def nullity_mod_p(self, c=1, w0=0, w1=0):
        rows = self.operator_rows(c, w0, w1)
        return len(rows) - rank_mod_p(rows)


def flavours(r, square_sign, copies=1):
    """r pairwise anticommuting matrices of size 2^(r//2) * copies with square square_sign."""
    fs = jordan_wigner(r, SY)
    return [kron(a, one(copies)).times(0 if square_sign == 1 else QUARTER) for a in fs]


def kappa(dim):
    return (-1) ** (dim // 2 + 1)


# --------------------------------------------------------------------------
# 1. Clifford algebra and the forced form of the deck matrices
# --------------------------------------------------------------------------

def check_clifford():
    for dim in (2, 4, 6, 8):
        gs, bad = gammas(dim), Bad()
        size = len(gs[0].perm)
        for a, b in product(range(dim), repeat=2):
            bad.test(gs[a] @ gs[b] == one(size) if a == b else anticommute(gs[a], gs[b]), (a, b))
        r = dim // 2
        xs = throat_factors(gs, r)
        for i in range(r):
            bad.test(xs[i] @ xs[i] == one(size).times(0 if kappa(dim) == 1 else HALF), ("square", i))
            for mu in range(dim):
                bad.test(anticommute(xs[i], gs[mu]) if mu == 2 * i else xs[i] @ gs[mu] == gs[mu] @ xs[i], (i, mu))
            for j in range(i):
                bad.test(anticommute(xs[i], xs[j]), ("X", i, j))
        for k in range(1, r + 1):
            for t in combinations(range(r), k):
                bad.test(multiply([xs[i] for i in t], size).trace_zero(), ("trace", t))
        check("(C1), (C3): gamma matrices and X_i in dimension %d: signs, X_i^2 = %d, tr X_T = 0" % (dim, kappa(dim)),
              bad, [])


def intertwiners(gs, eps, f):
    """dim of {S : (gamma_mu x 1) S = eps_mu S (gamma_mu x 1) for all mu}, exactly."""
    gs = [kron(g, one(f)) for g in gs]
    size = len(gs[0].perm)
    equations = []
    for g, e in zip(gs, eps):
        inv = g.inverse()
        for i, j in product(range(size), repeat=2):  # entry (i, j) of both sides
            a = inv.perm[i] * size + j               # gamma[i, a'] S[a', j]
            b = i * size + g.perm[j]                 # S[i, b'] gamma[b', j]
            equations.append((a, b, g.ph[inv.perm[i]] - g.ph[j] + (0 if e == 1 else HALF)))
    return len(solution_basis(size * size, equations))


def check_forced_form():
    bad, cases = Bad(), 0
    for dim, fs in ((2, (1, 2, 3)), (4, (1, 2, 3)), (6, (1, 2)), (8, (1,))):
        for f in fs:
            for flipped in [None] + list(range(0, dim, 2)):
                eps = [-1 if mu == flipped else 1 for mu in range(dim)]
                got = intertwiners(gammas(dim), eps, f)
                bad.test(got == f * f, (dim, f, flipped, got))
                cases += 1
    lorentz = [gammas(4)[0]] + [g.times(QUARTER) for g in gammas(4)[1:]]
    for f in (1, 2):
        bad.test(intertwiners(lorentz, [1, -1, 1, 1], f) == f * f, ("signature +---", f))
        cases += 1
    check("Lemma 4 and Proposition 5: intertwiners form a space of dimension f^2, %d cases with D = 2, 4, 6, 8" % cases,
          bad, [])
    bad = Bad()
    for dim, f in product((1, 3, 5, 7), (1, 2)):
        for flipped in range(dim):
            eps = [-1 if mu == flipped else 1 for mu in range(dim)]
            bad.test(intertwiners(gammas(dim), eps, f) == 0, (dim, f, flipped))
    check("Theorem 3(e): in odd dimension D = 1, 3, 5, 7 only S = 0 intertwines a reflection, f = 1, 2", bad, [])


# --------------------------------------------------------------------------
# 2. Anticommuting matrices
# --------------------------------------------------------------------------

def mat_mul(a, b, f, p):
    return tuple(sum(a[i * f + k] * b[k * f + j] for k in range(f)) % p for i in range(f) for j in range(f))


def anti_mod(a, b, f, p):
    return all((x + y) % p == 0 for x, y in zip(mat_mul(a, b, f, p), mat_mul(b, a, f, p)))


def largest_family(elements, f, p):
    """Size of a largest set of pairwise anticommuting elements, and the adjacency lists."""
    adjacent = [{j for j, b in enumerate(elements) if anti_mod(a, b, f, p)} for a in elements]
    best = 1 if elements else 0

    def grow(size, candidates, last):
        nonlocal best
        best = max(best, size)
        for v in candidates:
            if v > last:
                grow(size + 1, candidates & adjacent[v], v)

    for v in range(len(elements)):
        grow(1, adjacent[v], v)
    return best, adjacent


def general_linear_two(p):
    return [m for m in product(range(p), repeat=4) if (m[0] * m[3] - m[1] * m[2]) % p]


def gl3_f3_has_anticommuting_pair():
    """For every invertible A over F_3 solve A B + B A = 0 and look for an invertible B."""
    def det(m):
        return (m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6])
                + m[2] * (m[3] * m[7] - m[4] * m[6])) % 3

    order = 0
    for a in product(range(3), repeat=9):
        if not det(a):
            continue
        order += 1
        if next(x for x in a if x) == 2:             # A and -A have the same solutions
            continue
        pivots = {}
        for i, j in product(range(3), repeat=2):
            row = [0] * 9
            for k in range(3):
                row[3 * k + j] = (row[3 * k + j] + a[3 * i + k]) % 3
                row[3 * i + k] = (row[3 * i + k] + a[3 * k + j]) % 3
            for c in range(9):
                if row[c]:
                    if c in pivots:
                        t = row[c]
                        row = [(x - t * y) % 3 for x, y in zip(row, pivots[c])]
                    else:
                        t = row[c]                   # 1 and 2 are their own inverses
                        pivots[c] = [x * t % 3 for x in row]
                        break
        free = [c for c in range(9) if c not in pivots]
        for values in product(range(3), repeat=len(free)):
            b = [0] * 9
            for c, x in zip(free, values):
                b[c] = x
            for c in sorted(pivots, reverse=True):
                b[c] = -sum(pivots[c][k] * b[k] for k in range(c + 1, 9)) % 3
            if det(b):
                return order, True
    return order, False


def check_anticommuting():
    bad = Bad()
    for r in range(1, 10):
        for middle, signs in ((SY, (0, QUARTER, HALF, 3 * QUARTER)), (SZX, (0, HALF))):
            fs = jordan_wigner(r, middle)
            bad.test(len(fs) == r and all(len(a.perm) == 2 ** (r // 2) for a in fs), (r, "size"))
            bad.test(all(k in signs for a in fs for k in a.ph), (r, "entries"))
            bad.test(all(anticommute(a, b) for a, b in combinations(fs, 2)), (r, "anticommute"))
            if middle is SY:
                bad.test(all(a @ a == one(2 ** (r // 2)) and a == a.inverse() for a in fs), (r, "involution"))
    check("Lemma 1: r anticommuting matrices of size 2^[r/2], Hermitian involutions and integer versions, r <= 9", bad, [])
    for p in (3, 5):
        group = general_linear_two(p)
        best, adjacent = largest_family(group, 2, p)
        check("Lemma 1: largest anticommuting family in GL_2(F_%d), a group of order %d" % (p, len(group)), best, 3)
        bad = Bad()
        for a, near in enumerate(adjacent):
            for b in near:
                ab = mat_mul(group[a], group[b], 2, p)
                bad.test(mat_mul(group[a], group[a], 2, p)[1:3] == (0, 0), ("square", group[a]))
                for c in near & adjacent[b]:
                    bad.test(any(tuple(t * x % p for x in ab) == group[c] for t in range(1, p)), (a, b, c))
        check("Theorem 3(c): over F_%d the third of three anticommuting matrices is a multiple of the product" % p, bad, [])
    check("Lemma 1: GL_3(F_3), of order 11232, has no anticommuting pair", gl3_f3_has_anticommuting_pair(), (11232, False))
    sizes = {}
    for p in (3, 5, 7, 11, 13):
        involutions = [m for m in general_linear_two(p) if mat_mul(m, m, 2, p) == (1, 0, 0, 1)]
        sizes[p] = largest_family(involutions, 2, p)[0]
    check("Lemma 1: largest family of anticommuting involutions in GL_2(F_p), p = 3, 5, 7, 11, 13", sizes,
          {3: 2, 5: 3, 7: 2, 11: 2, 13: 3})


# --------------------------------------------------------------------------
# 3. The deck group, Pin lifts, Stiefel-Whitney classes
# --------------------------------------------------------------------------

def check_deck_group():
    bad = Bad()
    for n, m in ((4, 4), (3, 5), (1, 1), (2, 3)):
        def move(p, q, x):
            return (x[0] if q % 2 == 0 else -x[0]) + p * n, x[1] + q * m
        for x in product(range(-6, 7), repeat=2):
            bad.test(move(0, 1, move(1, 0, move(0, -1, x))) == move(-1, 0, x), (n, m, x))
        hits = {}
        for x0 in product(range(n), range(m)):
            for p, q in product(range(-14, 15), repeat=2):
                hits.setdefault(move(p, q, x0), []).append(x0 + (p, q))
        for y in product(range(-6, 7), repeat=2):
            bad.test(hits.get(y) == [split_point(y[0], y[1], n, m)], (n, m, y, hits.get(y)))
    check("Lemma 2: B A B^-1 = A^-1, and every lattice point has exactly one form A^p B^q (u0, v0)", bad, [])


def clifford_product(x, y, square):
    """Product of (sign, mask) and (sign, mask) in the group generated by e_mu, e_mu^2 = square."""
    sign, mask = x[0] * y[0], x[1]
    for mu in range(y[1].bit_length()):
        if y[1] >> mu & 1:
            if bin(mask >> (mu + 1)).count("1") % 2:
                sign = -sign
            if mask >> mu & 1:
                sign *= square
            mask ^= 1 << mu
    return sign, mask


def pin_lifts(r, s, square):
    """Number of homomorphisms from the deck group to Pin that lift the holonomy."""
    def mul(*xs):
        out = (1, 0)
        for x in xs:
            out = clifford_product(out, x, square)
        return out

    count = 0
    for signs in product((1, -1), repeat=2 * r + s):
        a = [(signs[i], 0) for i in range(r)]
        b = [(signs[r + i], 1 << (2 * i)) for i in range(r)]
        t = [(signs[2 * r + k], 0) for k in range(s)]
        b_inverse = [(x[0] * square, x[1]) for x in b]
        ok = all(mul(b[i], b_inverse[i]) == (1, 0) and mul(b[i], a[i], b_inverse[i], a[i]) == (1, 0) for i in range(r))
        gens = a + b + t
        for i, j in combinations(range(len(gens)), 2):
            if not (i < r and j == i + r):
                ok = ok and mul(gens[i], gens[j]) == mul(gens[j], gens[i])
        count += ok
    return count


def check_pin_lifts():
    for square, name in ((1, "Pin^+"), (-1, "Pin^-")):
        got = {(r, s): pin_lifts(r, s, square)
               for r, s in ((1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1), (2, 2), (3, 0), (3, 1), (4, 0))}
        check("Theorem 1: number of %s lifts for ten pairs (r, s)" % name, got,
              {k: 2 ** (k[1] + 2) if k[0] == 1 else 0 for k in got})


def check_twisted_lifts():
    """Families of pairwise anticommuting elements in finite groups of unit quaternions."""
    def quat(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
                a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)

    half = Fraction(1, 2)
    units = [tuple(s * (i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
    halves = [tuple(half * x for x in signs) for signs in product((1, -1), repeat=4)]
    for name, group in (("8", units), ("24", units + halves)):
        near = [{j for j, y in enumerate(group) if quat(x, y) == tuple(-z for z in quat(y, x))} for x in group]
        counts, level = [], [((), set(range(len(group))))]
        for _ in range(4):
            level = [(t + (v,), c & near[v]) for t, c in level for v in c]
            counts.append(len(level))
        check("Theorem 5(a): ordered families of 1, 2, 3, 4 anticommuting elements among the %s unit quaternions" % name,
              counts, [len(group), 24, 48, 0])


def check_surfaces():
    """w(P) is a product of the classes 1 + x + x^2.  The class x is 0 for an orientable surface (type O),
    x^2 = 0 for even Euler characteristic (E) and x^2 != 0 for odd Euler characteristic (U)."""
    top = {"O": 0, "E": 1, "U": 2}
    bad, cases = Bad(), 0
    for count in (1, 2, 3, 4):
        for types in product("OEU", repeat=count):
            def monomials(degree):
                return {e for e in product(range(3), repeat=count)
                        if sum(e) == degree and all(k <= top[t] for k, t in zip(e, types))}
            w2 = monomials(2)
            square = {}                              # w_1^2, expanded and reduced mod 2
            for e, g in product(monomials(1), repeat=2):
                term = tuple(x + y for x, y in zip(e, g))
                if all(k <= top[t] for k, t in zip(term, types)):
                    square[term] = square.get(term, 0) ^ 1
            square = {e for e, k in square.items() if k}
            twisted = sum(t != "O" for t in types)
            bad.test((not w2 ^ square) == (twisted <= 1), (types, "minus"))
            bad.test((not w2) == (twisted <= 1 and "U" not in types), (types, "plus"))
            if set(types) == {"E"}:
                mixed = {tuple(int(j in pair) for j in range(count)) for pair in combinations(range(count), 2)}
                bad.test(not square and w2 == mixed, (types, "Klein bottles"))
            cases += 1
    check("Theorem 2: the two criteria for all %d products of at most 4 surfaces" % cases, bad, [])


# --------------------------------------------------------------------------
# 4. Deck actions
# --------------------------------------------------------------------------

def apply_generator(act, kind, i, field, phase=lambda x, i: 0):
    """T_g on a sum of delta fields {(site, component): exponent}; phase(x, i) is a gauge factor for B_i."""
    out = {}
    for (y, a), k in field.items():
        y = list(y)
        if kind == "A":
            y[2 * i] += act.n[i]
            s = act.SA[i]
        elif kind == "B":
            y[2 * i], y[2 * i + 1] = -y[2 * i], y[2 * i + 1] + act.m[i]
            s = act.SB[i]
        else:
            y[2 * act.r + i] += act.L[i]
            s = act.ST[i]
        y = tuple(y)
        out[y, s.perm[a]] = (k + s.ph[a] + (phase(y, i) if kind == "B" else 0)) % Q
    return out


def hop(act, field, wilson, link=lambda x, mu: 0):
    """sum gamma_mu (tau_mu - tau_mu^-1), or sum (tau_mu + tau_mu^-1) if wilson, on delta fields.
    link(x, mu) is the exponent of U_mu(x) in (tau_mu psi)(x) = U_mu(x) psi(x + e_mu)."""
    out = {}
    for (y, a), k in field.items():
        for mu in range(act.D):
            g = one(act.dim) if wilson else act.gamma[mu]
            for d in (-1, 1):
                x = y[:mu] + (y[mu] + d,) + y[mu + 1:]
                u = link(x, mu) if d == -1 else -link(y, mu)
                sign = 0 if d == -1 or wilson else HALF
                key = (x, g.perm[a])
                if key in out:
                    raise ValueError("terms of a single delta field must not overlap")
                out[key] = (k + g.ph[a] + u + sign) % Q
    return out


def generators(act):
    return [("A", i) for i in range(act.r)] + [("B", i) for i in range(act.r)] + [("T", i) for i in range(act.s)]


def commutes_with_operator(act, trials, phase=lambda x, i: 0, link=lambda x, mu: 0):
    bad = Bad()
    for _ in range(trials):
        delta = {(tuple(RNG.randint(-9, 9) for _ in range(act.D)), RNG.randrange(act.dim)): 0}
        for kind, i in generators(act):
            for wilson in (False, True):
                bad.test(apply_generator(act, kind, i, hop(act, delta, wilson, link), phase)
                         == hop(act, apply_generator(act, kind, i, delta, phase), wilson, link), (kind, i, wilson))
    return bad


def check_actions():
    diag = Mono((0, 1), (QUARTER, -QUARTER))         # diag(i, -i)
    pauli = [SX, SY, SZ]
    quaternion = [a.times(-QUARTER) for a in pauli]
    ab = quaternion[0] @ quaternion[1]
    check("Theorem 3(c): the matrices -i sigma satisfy i^2 = j^2 = k^2 = -1 and ij = k",
          [a.is_scalar() and a.ph[0] == HALF for a in (q @ q for q in quaternion)] + [ab == quaternion[2]], [True] * 4)
    cases = [
        ("one bottle", Action([4], [4], [], [one(1)], [one(1).times(HALF)])),
        ("one bottle, G = diag(i, -i)", Action([4], [3], [], [SX], [diag])),
        ("two bottles, f = 2", Action([4, 3], [4, 5], [], pauli[:2])),
        ("two bottles, f = 4, G_1 not scalar",
         Action([2, 5], [3, 4], [], [kron(SX, SX), kron(ID2, SZ)], [kron(diag, ID2), one(4)])),
        ("K x T^2 with phases", Action([4], [3], [5, 2], [SZ], None, [SZ, one(2).times(7)])),
        ("K^3, Pauli doublet", Action([4] * 3, [4] * 3, [], pauli)),
        ("K^3, quaternion doublet", Action([4] * 3, [4] * 3, [], quaternion)),
        ("four bottles, f = 4", Action([1, 2, 3, 4], [4, 3, 2, 1], [], flavours(4, 1))),
    ]
    bad = Bad()
    for name, act in cases:
        bad.test(act.relations(), (name, "relations"))
        bad.test(commutes_with_operator(act, 6) == [], (name, "commutation"))
    check("Theorem 3(a): relators and commutation with the hopping and Wilson terms, %d actions" % len(cases), bad, [])
    broken = [
        ("(R1)", Action([4, 4], [4, 4], [], [one(1), one(1)])),
        ("(R1)", Action([4, 4], [4, 4], [], [SX, SX])),
        ("(R2)", Action([4], [4], [], [SZ], [diag])),
        ("(R3)", Action([4, 4], [4, 4], [], [SX, SZ], [SX, one(2)])),
    ]
    check("Theorem 3(a): violating (R1), (R2) or (R3) breaks a relator but no commutation with the operator",
          [(name, act.relations(), commutes_with_operator(act, 3)) for name, act in broken],
          [(name, False, []) for name, _ in broken])


def check_non_unitary_action():
    """G_1 = diag(2, 1/2) x 1, F_1 = sigma_x x sigma_x, F_2 = 1 x sigma_z.  Exact over Q(i) as pairs of fractions."""
    act = Action([2, 3], [3, 2], [], [kron(SX, SX), kron(ID2, SZ)])
    bad = Bad()
    scale = [Fraction(2), Fraction(2), Fraction(1, 2), Fraction(1, 2)]

    def act_a(field, power=1):
        return {(y[0] + 2 * power,) + y[1:]: {a: v * scale[a % 4] ** power for a, v in c.items()}
                for y, c in field.items()}

    def act_b(field, i, power=1):
        s = act.SB[i] if power == 1 else act.SB[i].inverse()
        out = {}
        for y, c in field.items():
            y = list(y)
            y[2 * i], y[2 * i + 1] = -y[2 * i], y[2 * i + 1] + power * act.m[i]
            out[tuple(y)] = {s.perm[a]: v * unit[s.ph[a]] for a, v in c.items()}
        return out

    def dirac(field):
        out = {}
        for y, c in field.items():
            for mu in range(act.D):
                for d in (-1, 1):
                    x = y[:mu] + (y[mu] + d,) + y[mu + 1:]
                    g = act.gamma[mu]
                    out[x] = {g.perm[a]: v * unit[g.ph[a]] * -d for a, v in c.items()}
        return out

    class Gauss:
        def __init__(self, x, y=0):
            self.x, self.y = Fraction(x), Fraction(y)

        def __mul__(self, o):
            if not isinstance(o, Gauss):
                return Gauss(self.x * o, self.y * o)
            return Gauss(self.x * o.x - self.y * o.y, self.x * o.y + self.y * o.x)

        def __eq__(self, o):
            return self.x == o.x and self.y == o.y

    unit = {0: Gauss(1), QUARTER: Gauss(0, 1), HALF: Gauss(-1), 3 * QUARTER: Gauss(0, -1)}
    for _ in range(5):
        y = tuple(RNG.randint(-5, 5) for _ in range(4))
        psi = {y: {a: Gauss(RNG.randint(-9, 9), RNG.randint(-9, 9)) for a in range(act.dim)}}
        bad.test(act_a(dirac(psi)) == dirac(act_a(psi)), "A_1")
        for i in (0, 1):
            bad.test(act_b(dirac(psi), i) == dirac(act_b(psi, i)), ("B", i))
        bad.test(act_b(act_a(act_b(psi, 0, -1)), 0) == act_a(psi, -1), "B_1 A_1 B_1^-1 = A_1^-1")
        bad.test(act_b(act_a(psi), 1) == act_a(act_b(psi, 1)), "B_2 A_1 = A_1 B_2")
        bad.test(act_b(act_b(psi, 0), 1) == act_b(act_b(psi, 1), 0), "B_1 B_2 = B_2 B_1")
    check("Theorem 3(a): an action with the non-unitary matrix G_1 = diag(2, 1/2) x 1", bad, [])


def check_two_throats():
    """Functions on the box |u_i| <= 2, 0 <= v_i < 8 of Z^4 with psi(B_i x) = S_i psi(x) whenever x and B_i x are
    in the box, m_i = 4.  The box is a disjoint union of 400 squares x, B_1 x, B_2 x, B_1 B_2 x.  No period is imposed."""
    xs = throat_factors(gammas(4), 2)
    sites = list(product(range(-2, 3), range(8), repeat=2))
    index = {x: j for j, x in enumerate(sites)}

    def solve(f1, f2, throats=(0, 1)):
        mats = [kron(xs[0], f1), kron(xs[1], f2)]
        dim = len(mats[0].perm)
        equations = []
        for x in sites:
            for i in throats:
                y = list(x)
                y[2 * i], y[2 * i + 1] = -y[2 * i], y[2 * i + 1] + 4
                if tuple(y) in index:
                    for a in range(dim):
                        equations.append((index[x] * dim + a, index[tuple(y)] * dim + mats[i].perm[a], mats[i].ph[a]))
        return solution_basis(len(sites) * dim, equations)

    got = []
    for a, b in ((0, 0), (QUARTER, QUARTER), (QUARTER, -QUARTER), (0, QUARTER), (60, 17)):
        f1, f2 = one(1).times(a), one(1).times(b)
        got.append(tuple(len(solve(f1, f2, throats)) for throats in ((0,), (1,), (0, 1))))
    check("Theorem 3(d): one flavour on 1600 points of Z^4: solutions of throat condition 1, 2, both, five choices of scalars",
          got, [(3200, 3200, 0)] * 5)
    # direct sums F_1 = (i sigma_z) + (i) and F_2 = (i sigma_x) + (i), so F_1 F_2 + F_2 F_1 = 0 + (-2)
    f1, f2 = (direct_sum(a, one(1)).times(QUARTER) for a in (SZ, SX))
    basis = solve(f1, f2)
    outside = {v % 3 for b in basis for v in b} - {0, 1}
    check("Theorem 3(d): f = 3 with a 2-dimensional kernel of F_1 F_2 + F_2 F_1: 400 * 8 solutions, none in the third flavour",
          (len(basis), outside), (3200, set()))


# --------------------------------------------------------------------------
# 5. Zero modes
# --------------------------------------------------------------------------

def predicted(act):
    """(continuum, lattice) from Theorem 4 (a) and (b)."""
    odd = sum(k % 2 for k in act.n + act.L)
    return 2 ** (act.s // 2) * act.f, 2 ** (act.D - odd) * 2 ** (act.s // 2) * act.f


def check_zero_modes():
    geometries = [
        ([4], [4], []), ([3], [2], []), ([1], [1], []), ([6], [5], []),
        ([4], [4], [4, 4]), ([4], [3], [4, 3]), ([3], [1], [3, 5]), ([2], [2], [1, 2]),
        ([4, 4], [4, 4], []), ([3, 4], [4, 3], []), ([3, 5], [2, 1], []), ([2, 1], [1, 3], []),
        ([2, 3], [1, 2], [2, 3]), ([2, 2], [2, 1], [4, 1]),
        ([2, 2, 2], [2, 2, 2], []), ([3, 2, 4], [1, 2, 1], []), ([1, 1, 1], [1, 1, 1], []), ([2, 1, 3], [1, 2, 1], [2, 1]),
        ([2, 1, 3, 2], [1, 2, 1, 1], []), ([1, 1, 1, 1], [1, 1, 1, 1], []),
    ]
    bad, cases = Bad(), 0
    for n, m, L in geometries:
        r, dim = len(n), 2 * len(n) + len(L)
        for copies in (1, 2) if r < 4 else (1,):
            act = Action(n, m, L, flavours(r, kappa(dim), copies))
            got = len(act.constants()), len(act.difference_kernel())
            bad.test(act.relations() and got == predicted(act), (n, m, L, copies, got, predicted(act)))
            cases += 1
    check("Theorem 4(a), (b): constants and difference kernel for %d actions trivial on translations, r <= 4, s <= 2" % cases,
          bad, [])

    small = [([3], [2], []), ([2], [1], [2, 1]), ([2, 2], [1, 1], []), ([2, 3], [2, 1], []),
             ([3, 1], [1, 2], []), ([4, 3], [1, 2], []), ([2, 2, 1], [1, 2, 1], []), ([3, 1, 2], [1, 1, 1], []),
             ([1, 1, 1, 1], [1, 1, 1, 1], [])]
    bad = Bad()
    for n, m, L in small:
        act = Action(n, m, L, flavours(len(n), kappa(2 * len(n) + len(L))))
        got = act.nullity_mod_p(), len(act.difference_kernel())
        bad.test(got == (predicted(act)[1],) * 2, (n, m, L, got))
    check("Theorem 4(b): nullity of the operator itself by elimination equals the difference kernel, %d grids" % len(small),
          bad, [])

    bad = Bad()
    for n, m in ((4, 4), (4, 3), (6, 4), (2, 3)):
        for eps, c in product((0, HALF), (0, QUARTER, HALF, 3 * QUARTER)):
            act = Action([n], [m], [], [one(1).times(c)], [one(1).times(eps)])
            expected = (1, 4, 4) if eps == 0 and c in (0, HALF) else (0, 0, 0)
            got = len(act.constants()), len(act.difference_kernel()), act.nullity_mod_p()
            bad.test(got == expected, (n, m, eps, c, got))
    check("Corollary 7: one bottle with n even, zero modes 1 and 4 exactly for S_A = 1 and S_B = 1 or -1 times gamma_v, 32 cases",
          bad, [])


def check_characters():
    """All signs of S on the generators of the translation subgroup."""
    geometries = [([4], [3], []), ([3], [4], []), ([3], [2], [2, 3]), ([4], [1], [3, 3]),
                  ([2, 3], [1, 2], []), ([3, 3], [2, 1], []), ([3, 2, 1], [1, 1, 2], [])]
    bad, cases, survivors = Bad(), 0, 0
    for n, m, L in geometries:
        r, s = len(n), len(L)
        base = flavours(r, kappa(2 * r + s))
        steps = []                                   # translations of A_i, B_i^2, T_k
        for i in range(r):
            steps += [(2 * i, n[i]), (2 * i + 1, 2 * m[i])]
        steps += [(2 * r + k, L[k]) for k in range(s)]
        for signs in product((1, -1), repeat=2 * r + s):
            unit = one(len(base[0].perm))
            G = [unit.times(0 if signs[2 * i] == 1 else HALF) for i in range(r)]
            F = [a.times(0 if signs[2 * i + 1] == 1 else QUARTER) for i, a in enumerate(base)]
            H = [unit.times(0 if signs[2 * r + k] == 1 else HALF) for k in range(s)]
            act = Action(n, m, L, F, G, H)
            obstructed = False
            for coefficients in product(range(4), repeat=len(steps)):
                sign = 1
                for c, e in zip(coefficients, signs):
                    sign *= e ** c
                if sign == -1 and all(c * length % 2 == 0 for c, (_, length) in zip(coefficients, steps)):
                    obstructed = True
                    break
            expected = predicted(act)
            expected = (expected[0] if min(signs) == 1 else 0, 0 if obstructed else expected[1])
            got = len(act.constants()), len(act.difference_kernel())
            bad.test(act.relations() and got == expected, (n, m, L, signs, got, expected))
            cases += 1
            survivors += got[1] > 0
    check("Theorem 4(c): all %d sign characters on 7 grids, zero or the full count" % cases, bad, [])
    odd = [sum(k % 2 for k in n + L) for n, _, L in geometries]
    check("Theorem 4(c): number of characters with lattice zero modes, summed over the grids, is the sum of 2^o",
          survivors, sum(2 ** o for o in odd))


def check_book_manifold():
    quaternion = [a.times(-QUARTER) for a in (SX, SY, SZ)]
    for name, F, expected in (("Pauli", [SX, SY, SZ], (2, 128)), ("quaternion", quaternion, (0, 0))):
        act = Action([4] * 3, [4] * 3, [], F)
        const, modes = act.constants(), act.difference_kernel()
        check("Corollary 6: K^3 with 4096 sites, %s doublet: constant zero modes and lattice zero modes" % name,
              (len(act.sites), len(const), len(modes)), (4096,) + expected)
        if name == "Pauli":
            pauli_action, vectors = act, const
    act, d = pauli_action, pauli_action.dim
    table = [[(a, s, b, t) for _, _, (a, s), (b, t) in group] for group in grouped(act)]
    unit = [1, 1j, -1, -1j]

    def value(psi, a, s):
        """S psi(a) as a list of components."""
        out = [0] * d
        for j in range(d):
            out[s.perm[j]] = unit[s.ph[j] // QUARTER] * psi[a * d + j]
        return out

    def dirac_and_norm(psi):
        """sum gamma_mu nabla_mu psi, and the sum of the squared norms of nabla_mu psi."""
        out, norm = [], 0
        for group in table:
            total = [0] * d
            for mu, (a, s, b, t) in enumerate(group):
                g = act.gamma[mu]
                for c, (x, y) in enumerate(zip(value(psi, a, s), value(psi, b, t))):
                    if x != y:
                        total[g.perm[c]] += unit[g.ph[c] // QUARTER] * (x - y)
                        norm += abs2(x - y)
            out += total
        return out, norm

    def abs2(z):
        z = complex(z)
        return int(z.real) ** 2 + int(z.imag) ** 2

    psi = [complex(RNG.randint(-3, 3), RNG.randint(-3, 3)) for _ in range(len(act.sites) * d)]
    image, norm = dirac_and_norm(psi)
    check("Section 8, K^3 with 4096 sites: |K psi|^2 = sum |nabla_mu psi|^2 for a random field with Gaussian integer values",
          sum(abs2(z) for z in image) == norm and norm > 0, True)
    bad = Bad()
    for c in ((0, 0, 0, 0, 0, 0), (1, 1, 1, 1, 1, 1), (1, 0, 0, 1, 0, 1)):
        for w in vectors:
            psi = [0] * (len(act.sites) * d)
            for j, x in enumerate(act.sites):
                sign = (-1) ** sum(p * q for p, q in zip(c, x))
                for a, k in w.items():
                    psi[j * d + a] = sign * unit[k // QUARTER]
            image, _ = dirac_and_norm(psi)
            bad.test(not any(image), c)
    check("Corollary 6: on K^3 with 4096 sites the operator annihilates (-1)^(c.x) w for three c and both fixed vectors w", bad, [])


def grouped(act):
    group = []
    for item in act.neighbours():
        group.append(item)
        if len(group) == act.D:
            yield group
            group = []


def check_mass_term():
    """One bottle, f = 1, S_A = 1, S_B = i gamma_v, so S on B^2 is -1 and B^2 translates by (0, 8)."""
    inverse_i = POWER[-QUARTER]
    for n in (4, 6):
        act = Action([n], [4], [], [one(1).times(QUARTER)])
        roots = [(POWER[k * Q // 16] + POWER[-k * Q // 16]) % P for k in (1, 3, 5, 7)]  # 2 cos(k pi / 8)
        check("Theorem 4(d) is sharp on K_{%d,4}: c = -i, w_0 = 2 cos(k pi/8), k = 1, 3, 5, 7: nullity 4, 4, 4, 4 mod p" % n,
              ([(w ** 4 - 4 * w * w + 2) % P for w in roots], [act.nullity_mod_p(c=inverse_i, w0=w) for w in roots]),
              ([0] * 4, [4] * 4))
        got = [act.nullity_mod_p(c=c, w0=w0, w1=w1) for c, w0, w1 in
               [(1, 0, 0), (1, 1, 0), (3, 2, 1), (1, -4, 1), (2, 0, 1), (1, 3, -1)] + [(1, w, 0) for w in roots]]
        check("Theorem 4(d) on K_{%d,4}: no zero modes for ten real choices of (c, w_0, w_1)" % n, got, [0] * 10)


def trace_is_zero(c, basis, block):
    """Is the trace of 1 x c zero on the span of the given balanced components?  c acts on blocks of indices."""
    inv = c.inverse()
    exponents = [0] * HALF
    for b in basis:
        v = min(b)
        j = v - v % block + inv.perm[v % block]      # (c b)[v] = zeta^ph[j] b[j]
        if j in b:
            e = (c.ph[j % block] + b[j] - b[v]) % Q
            exponents[e % HALF] += 1 if e < HALF else -1
    return not any(exponents)


def check_chirality():
    """Matrices omega x E that anticommute with every gamma_mu x 1 and commute with every S_g."""
    got = []
    for r, copies in ((1, 1), (1, 2), (2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (5, 1), (5, 2)):
        fs = [kron(a, one(copies)) for a in jordan_wigner(r, SY)]
        size = len(fs[0].perm)
        equations = []
        for g in fs:                                 # E g = -g E, entry (a, b)
            inv = g.inverse()
            for a, b in product(range(size), repeat=2):
                equations.append((a * size + g.perm[b], inv.perm[a] * size + b, g.ph[b] - g.ph[inv.perm[a]] + HALF))
        got.append((r, size, len(solution_basis(size * size, equations))))
    check("Proposition 8: dimension of the space of E for multiples of the Jordan-Wigner families, (r, f, dimension)", got,
          [(1, 1, 0), (1, 2, 0), (2, 2, 1), (2, 4, 4), (3, 2, 0), (3, 4, 0), (4, 4, 1), (5, 4, 0), (5, 8, 0)])
    bad, cases = Bad(), 0
    for n, m, L in (([4], [4], []), ([3], [2], [2, 1]), ([4, 4], [2, 3], []), ([4, 4], [4, 4], []), ([2, 3], [1, 2], [2, 1]),
                    ([2, 2, 2], [2, 2, 2], []), ([3, 2, 4], [1, 2, 1], [])):
        r, dim = len(n), 2 * len(n) + len(L)
        family = jordan_wigner(r + 1, SY)
        act = Action(n, m, L, [a.times(0 if kappa(dim) == 1 else QUARTER) for a in family[:r]])
        gs = gammas(dim)
        c = kron(multiply(gs, len(gs[0].perm)), family[r])
        c = c.times(0 if c @ c == one(act.dim) else QUARTER)
        bad.test(c @ c == one(act.dim) and all(anticommute(c, g) for g in act.gamma)
                 and all(c @ s == s @ c for s in act.SA + act.SB + act.ST), (n, m, L, "relations"))
        const, modes = act.constants(), act.difference_kernel()
        bad.test((len(const), len(modes)) == predicted(act), (n, m, L, "count"))
        bad.test(trace_is_zero(c, const, act.dim) and trace_is_zero(c, modes, act.dim), (n, m, L, "trace"))
        cases += 1
    check("Proposition 8: with r + 1 anticommuting flavour matrices both chiralities have equally many zero modes, %d grids"
          % cases, bad, [])


# --------------------------------------------------------------------------
# 6. One flavour in a background field
# --------------------------------------------------------------------------

def check_background_field():
    bad, plain = Bad(), Bad()
    cases = (([4, 4], []), ([3, 5], []), ([4, 4, 4], []), ([2, 3, 5], []), ([4, 2, 5, 4], []), ([3, 4], [2, 3]))
    for m, L in cases:
        r = len(m)
        act = Action([4] * r, m, L, [one(1)] * r)

        def link(x, mu):
            """Exponent of U = exp(-i A_mu(x)); A_{v_l} = sum_{k<l} pi v_k / (m_k m_l)."""
            if mu >= 2 * r or mu % 2 == 0:
                return 0
            l = mu // 2
            total = 0
            for k in range(l):
                q, rest = divmod(Q, 2 * m[k] * m[l])
                if rest:
                    raise ValueError("phase not available")
                total -= q * x[2 * k + 1]
            return total

        def phase(x, i):
            """Exponent of exp(i chi_i(x)); chi_i = pi sum_{l>i} v_l / m_l."""
            return sum(HALF // m[l] * x[2 * l + 1] for l in range(i + 1, r))

        bad.test(all(HALF % k == 0 for k in m), (m, "phases"))
        bad.test(commutes_with_operator(act, 8, phase, link) == [], (m, L, "commutation"))
        for _ in range(8):
            delta = {(tuple(RNG.randint(-9, 9) for _ in range(act.D)), RNG.randrange(act.dim)): 0}

            def word(letters, gauge):
                field = delta
                for kind, i in reversed(letters):
                    field = apply_generator(act, kind, i, field, gauge)
                return field

            for g, h in combinations(generators(act), 2):
                if g[0] == "A" and h == ("B", g[1]):
                    bad.test(word([g, h, g], phase) == word([h], phase), (m, L, "A B A = B", g[1]))
                else:
                    bad.test(word([g, h], phase) == word([h, g], phase), (m, L, g, h))
                    if g[0] == h[0] == "B":
                        minus = {key: (k + HALF) % Q for key, k in word([h, g], lambda x, i: 0).items()}
                        plain.test(word([g, h], lambda x, i: 0) == minus, (m, L, g, h))
        for i, j in combinations(range(r), 2):       # product of the plaquette phases over one throat torus
            total = 0
            for a, b in product(range(m[i]), range(m[j])):
                def at(dv_i, dv_j):
                    x = [0] * act.D
                    x[2 * i + 1], x[2 * j + 1] = a + dv_i, b + dv_j
                    return tuple(x)
                vi, vj = 2 * i + 1, 2 * j + 1
                total += link(at(0, 0), vi) + link(at(1, 0), vj) - link(at(0, 1), vi) - link(at(0, 0), vj)
            bad.test(total % Q == HALF, (m, i, j, "flux"))
    check("Theorem 5(c): one flavour with links of flux pi: commutation, all relators and the flux, %d geometries" % len(cases),
          bad, [])
    check("Theorem 5(c): without the field the throat maps anticommute", plain, [])

    bad = Bad()
    for m in ([Fraction(7, 3), Fraction(-5, 2)], [Fraction(1, 2), Fraction(3), Fraction(-4, 7), Fraction(9, 5)]):
        r = len(m)

        def field_a(l, v):                           # A_{v_l} / pi
            return sum((v[k] / (m[k] * m[l]) for k in range(l)), Fraction(0))

        for _ in range(10):
            v = [Fraction(RNG.randint(-20, 20), RNG.randint(1, 9)) for _ in range(r)]
            for i, l in product(range(r), repeat=2):
                back = list(v)
                back[i] -= m[i]
                bad.test(field_a(l, v) - field_a(l, back) == (1 / m[l] if l > i else 0), (m, i, l))
    check("Theorem 5(c): A(x) - A(B_i^-1 x) = d chi_i for non-integer m_i", bad, [])


def main():
    check("p = %d is 1 mod 480 and zeta has order 480 in F_p" % P,
          (P % Q, pow(ZETA, Q, P), all(pow(ZETA, Q // q, P) != 1 for q in (2, 3, 5))), (1, 1, True))
    check_clifford()
    check_forced_form()
    check_anticommuting()
    check_deck_group()
    check_pin_lifts()
    check_twisted_lifts()
    check_surfaces()
    check_actions()
    check_non_unitary_action()
    check_two_throats()
    check_zero_modes()
    check_characters()
    check_book_manifold()
    check_mass_term()
    check_chirality()
    check_background_field()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
