#!/usr/bin/env python3
"""Finite checks for the silent sector of the coupled Feistel lattice
(sections 38.53, 38.54 and 39.20 of Geometric Intuition for Quantum Computing).

Each cell of the torus G = (Z/N)^3 holds 3-bit public words p, n and a 6-bit
private word u.  One tick of the book world with controls Delta sends

    p_i' = n_i,   n_i' = p_i + F_3(n_i, u_i) + E_i,   u_i' = R_42(u_i xor Delta_i),
    E_i  = P_x n_{i+e_x} + P_y n_{i+e_y} + P_z n_{i+e_z},

where a permutation pi acts on a word by (P b)_k = b_{pi(k)}.  The printed coupling
is (sigma_XY, sigma_YZ, rho_L); N = 2 is the cube of section 38.54.  With every
private word 42 and every control 0 the public state moves by T(p, n) = (n, p + A n)
with A = S + P_x x + P_y y + P_z z, S = (b1, b2, b0).

The program tests the statements of coupled-feistel-lattice-silent-periods.md.
A configuration of one 3-bit word per cell is stored as three Python integers
(one bit plane per coordinate, bit c for cell c = i_x + N i_y + N^2 i_z).  All
linear algebra is over F_2 on integers used as bit vectors.  Random samples use
fixed seeds, so every run is identical.  Only the standard library is used and no
file is read.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/coupled-feistel-lattice-silent-periods.py
"""
import itertools
import random
import sys
from collections import Counter
from math import gcd

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


def lcm(a, b):
    return a * b // gcd(a, b)


def two_part(m):
    return m & -m


def odd_part(m):
    return m // two_part(m)


# ---------------------------------------------------------------------------
# F_2 linear algebra on integers
# ---------------------------------------------------------------------------

def rank(vectors):
    pivots = {}
    r = 0
    for v in vectors:
        while v:
            h = v.bit_length() - 1
            if h in pivots:
                v ^= pivots[h]
            else:
                pivots[h] = v
                r += 1
                break
    return r


def nullspace(rows, ncols):
    """Basis of {v : <row, v> = 0 for every row}."""
    piv = {}
    for v in rows:
        for c, pr in piv.items():
            if v >> c & 1:
                v ^= pr
        if v:
            c = v.bit_length() - 1
            for c2 in list(piv):
                if piv[c2] >> c & 1:
                    piv[c2] ^= v
            piv[c] = v
    basis = []
    for f in range(ncols):
        if f in piv:
            continue
        v = 1 << f
        for c, pr in piv.items():
            if pr >> f & 1:
                v |= 1 << c
        basis.append(v)
    return basis


def transpose(cols, nrows):
    """Rows of the matrix whose j-th column is cols[j]."""
    rows = [0] * nrows
    for j, col in enumerate(cols):
        while col:
            low = col & -col
            rows[low.bit_length() - 1] |= 1 << j
            col ^= low
    return rows


def mat_mul(X, Y):
    """Row lists: row i of XY is the sum of the rows j of Y with X[i] bit j set."""
    out = []
    for r in X:
        v = 0
        while r:
            low = r & -r
            v ^= Y[low.bit_length() - 1]
            r ^= low
        out.append(v)
    return out


def mat_id(n):
    return [1 << i for i in range(n)]


def mat_pow(X, e):
    R = mat_id(len(X))
    B = X
    while e:
        if e & 1:
            R = mat_mul(R, B)
        B = mat_mul(B, B)
        e >>= 1
    return R


def mat_order_small(X, cap=1 << 20):
    I = mat_id(len(X))
    P = X
    k = 1
    while P != I:
        P = mat_mul(X, P)
        k += 1
        if k > cap:
            return None
    return k


def prime_factors(m):
    out, p = [], 2
    while p * p <= m:
        if m % p == 0:
            out.append(p)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        out.append(m)
    return out


def exact_order(X, multiple):
    """Order of X, given that X^multiple = 1 has been verified."""
    I = mat_id(len(X))
    o = multiple
    for p in prime_factors(multiple):
        while o % p == 0 and mat_pow(X, o // p) == I:
            o //= p
    return o


# ---------------------------------------------------------------------------
# Words, permutations and the book cell (38.53)
# ---------------------------------------------------------------------------

S = (1, 2, 0)        # (b1, b2, b0)
SXY = (1, 0, 2)      # (b1, b0, b2)
SYZ = (0, 2, 1)      # (b0, b2, b1)
RHO = (2, 0, 1)      # (b2, b0, b1)
IDP = (0, 1, 2)
PERMS = list(itertools.permutations(range(3)))
EVEN = (IDP, S, RHO)
PRINTED = (SXY, SYZ, RHO)
VARIANT = (SXY, SYZ, S)
J = 7                # the word (1,1,1)
V0 = (0, 3, 5, 6)    # even-weight words


def pw(pi, b):
    return sum((b >> pi[k] & 1) << k for k in range(3))


def pinv(pi):
    inv = [0, 0, 0]
    for k in range(3):
        inv[pi[k]] = k
    return tuple(inv)


def F3(n, u):
    out = 0
    for k in range(3):
        m = u >> 2 * k & 3
        a = n >> (k + 1) % 3 & 1
        b = n >> (k + 2) % 3 & 1
        out |= (0, 1, a, 1 ^ (a & b))[m] << k
    return out


R2 = (1, 3, 2, 0)    # digit map 0 -> 1 -> 3 -> 0, 2 -> 2


def R42(u):
    return sum(R2[u >> 2 * k & 3] << 2 * k for k in range(3))


class Torus:
    """The torus (Z/N)^dim; cell c = i_0 + N i_1 + N^2 i_2."""

    def __init__(self, N, dim=3):
        self.N, self.dim = N, dim
        self.M = M = N ** dim
        self.full = (1 << M) - 1
        self.stride = [N ** d for d in range(dim)]
        self.last, self.notlast = [], []
        for d in range(dim):
            L = 0
            for c in range(M):
                if c // self.stride[d] % N == N - 1:
                    L |= 1 << c
            self.last.append(L)
            self.notlast.append(self.full ^ L)
        self.nb = [[self.cell(self.coords(c), d, 1) for d in range(dim)] for c in range(M)]

    def coords(self, c):
        return tuple(c // self.stride[d] % self.N for d in range(self.dim))

    def index(self, co):
        return sum((co[d] % self.N) * self.stride[d] for d in range(self.dim))

    def cell(self, co, d, step):
        co = list(co)
        co[d] += step
        return self.index(co)

    def shift(self, d, B):
        """(x_d B)_c = B_{c + e_d}."""
        s = self.stride[d]
        return ((B >> s) & self.notlast[d]) | ((B << s * (self.N - 1)) & self.last[d])


def apply_A(tor, coup, n, self_perm=S):
    """A n with A = S + sum_d P_d x_d, n a triple of bit planes."""
    out = [n[self_perm[k]] for k in range(3)]
    for d in range(3):
        m = [tor.shift(d, n[i]) for i in range(3)]
        pi = coup[d]
        for k in range(3):
            out[k] ^= m[pi[k]]
    return tuple(out)


def step_T(tor, coup, state):
    p, n = state[:3], state[3:]
    An = apply_A(tor, coup, n)
    return n + (p[0] ^ An[0], p[1] ^ An[1], p[2] ^ An[2])


def flat(tor, planes):
    v = 0
    for k, b in enumerate(planes):
        v |= b << k * tor.M
    return v


def unflat(tor, v, count):
    return tuple(v >> k * tor.M & tor.full for k in range(count))


def basis_planes(tor, count):
    for k in range(count):
        for c in range(tor.M):
            planes = [0] * count
            planes[k] = 1 << c
            yield tuple(planes)


def A_columns(tor, coup):
    return [flat(tor, apply_A(tor, coup, b)) for b in basis_planes(tor, 3)]


def T_columns(tor, coup):
    return [flat(tor, step_T(tor, coup, b)) for b in basis_planes(tor, 6)]


def generators(count):
    """The words delta_0 e_k in each of `count` planes; their translates span everything."""
    out = []
    for k in range(count):
        planes = [0] * count
        planes[k] = 1
        out.append(tuple(planes))
    return out


def period(step, v, cap=10 ** 6):
    w = step(v)
    k = 1
    while w != v:
        w = step(w)
        k += 1
        if k > cap:
            return None
    return k


def order_T(tor, coup):
    """T commutes with translations, so its order is the lcm of the periods of the
    six generators delta_0 e_k in p or in n."""
    o = 1
    for g in generators(6):
        o = lcm(o, period(lambda s: step_T(tor, coup, s), g))
    return o


def nilpotency_index(tor, coup, cap):
    """Least e with A^e = 0, tested on the three generators; None if > cap."""
    vecs = generators(3)
    e = 0
    while any(any(v) for v in vecs):
        vecs = [apply_A(tor, coup, v) for v in vecs]
        e += 1
        if e > cap:
            return None
    return e


def dim_ker_A(tor, coup):
    cols = A_columns(tor, coup)
    return 3 * tor.M - rank(cols)


def sum_words(tor, planes):
    """sum_c b_c as a 3-bit word."""
    return sum((bin(planes[k]).count("1") & 1) << k for k in range(3))


# ---------------------------------------------------------------------------
# The book world (38.54.1)-(38.54.2) on the torus
# ---------------------------------------------------------------------------

def world_step(tor, coup, W, ctrl):
    out = []
    for c in range(tor.M):
        nbx, nby, nbz = tor.nb[c]
        E = pw(coup[0], W[nbx][1]) ^ pw(coup[1], W[nby][1]) ^ pw(coup[2], W[nbz][1])
        p, n, u = W[c]
        out.append((n, p ^ F3(n, u) ^ E, R42(u ^ ctrl[c])))
    return out


def world_public(tor, W):
    planes = [0] * 6
    for c, (p, n, _) in enumerate(W):
        for k in range(3):
            planes[k] |= (p >> k & 1) << c
            planes[3 + k] |= (n >> k & 1) << c
    return tuple(planes)


# ---------------------------------------------------------------------------
# 2 x 2 matrices on V_0 (basis v1 = 3, v2 = 6)
# ---------------------------------------------------------------------------

COORD = {0: (0, 0), 3: (1, 0), 6: (0, 1), 5: (1, 1)}


def restrict(f):
    """Matrix of the map f (on 3-bit words) restricted to V_0."""
    c1, c2 = COORD[f(3)], COORD[f(6)]
    return ((c1[0], c2[0]), (c1[1], c2[1]))


def m2_add(a, b):
    return tuple(tuple(a[i][j] ^ b[i][j] for j in range(2)) for i in range(2))


def m2_mul(a, b):
    return tuple(tuple((a[i][0] & b[0][j]) ^ (a[i][1] & b[1][j]) for j in range(2)) for i in range(2))


def m2_tr(a):
    return a[0][0] ^ a[1][1]


def m2_det(a):
    return (a[0][0] & a[1][1]) ^ (a[0][1] & a[1][0])


def m2_adj(a):
    return ((a[1][1], a[0][1]), (a[1][0], a[0][0]))


Z2 = ((0, 0), (0, 0))
I2 = ((1, 0), (0, 1))


def pmat(pi):
    return restrict(lambda b: pw(pi, b))


def M0_word(coup):
    return lambda b: pw(S, b) ^ pw(coup[0], b) ^ pw(coup[1], b) ^ pw(coup[2], b)


def coupling_type(coup):
    C = restrict(M0_word(coup))
    t, d = m2_tr(C), m2_det(C)
    if C == Z2:
        return "Zero-even" if all(P in EVEN for P in coup) else "Zero-mixed"
    if C == I2:
        return "Id"
    if (t, d) == (0, 0):
        return "Nil"
    if (t, d) == (0, 1):
        return "Inv"
    if (t, d) == (1, 0):
        ell = [m2_tr(m2_mul(m2_adj(C), pmat(P))) for P in coup]
        return "Split-0" if not any(ell) else "Split"
    return "Ord3"


# predicted (ord T / N, dim ker A / N^2) for N >= 2, and the counts
TABLE = {"Zero-even": (2, 3, 7), "Zero-mixed": (4, 3, 9), "Nil": (4, 2, 36), "Id": (6, 1, 16),
         "Inv": (6, 1, 36), "Split": (6, 2, 72), "Split-0": (6, 3, 12), "Ord3": (10, 1, 28)}


# polynomials over F_2 in X, Y, Z: sets of exponent triples
def poly_mul(a, b):
    out = set()
    for m1 in a:
        for m2 in b:
            m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
            out ^= {m}
    return frozenset(out)


def poly_add(a, b):
    return frozenset(set(a) ^ set(b))


ONE, XV, YV, ZV = (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)


def A_prime_poly(coup):
    """Entries of A' = M_0' + P_x' X + P_y' Y + P_z' Z as polynomials."""
    C = restrict(M0_word(coup))
    ent = [[set() for _ in range(2)] for _ in range(2)]
    for i in range(2):
        for j in range(2):
            if C[i][j]:
                ent[i][j] ^= {ONE}
    for P, var in zip(coup, (XV, YV, ZV)):
        Pm = pmat(P)
        for i in range(2):
            for j in range(2):
                if Pm[i][j]:
                    ent[i][j] ^= {var}
    return [[frozenset(e) for e in row] for row in ent]


def det_poly(e):
    return poly_add(poly_mul(e[0][0], e[1][1]), poly_mul(e[0][1], e[1][0]))


# ---------------------------------------------------------------------------
# 1. The book rule and the reduction to T
# ---------------------------------------------------------------------------

def part_book():
    check("F_3(n, 42) = S n for all 8 words n", all(F3(n, 42) == pw(S, n) for n in range(8)), True)
    check("42 is the only private word fixed by R_42, and R_42^3 = 1",
          ([u for u in range(64) if R42(u) == u], all(R42(R42(R42(u))) == u for u in range(64))),
          ([42], True))
    check("u' = R_42(u xor Delta) equals 42 iff u xor Delta = 42 (all 4096 pairs)",
          all((R42(u ^ D) == 42) == (u ^ D == 42) for u in range(64) for D in range(64)), True)
    check("u = 0, Delta = 42 gives u' = 42, so u' = 42 does not force u = 42", R42(0 ^ 42), 42)
    check("rho_L = S^{-1} as maps of 3-bit words", all(pw(S, pw(RHO, b)) == b for b in range(8)), True)

    # the printed five-tick pulse (38.54.4): Delta^(0) = 22 at tick 1, cube, vacuum (0, 0, 42)
    cube = Torus(2)
    W = [(0, 0, 42)] * 8
    trace = []
    for t in range(5):
        W = world_step(cube, PRINTED, W, [22 if (t == 0 and c == 0) else 0 for c in range(8)])
        trace.append([w[1] for w in W])
    masks = [sum(1 << c for c in range(8) if tr[c]) for tr in trace]
    check("(38.54.4): displacement masks of ticks 1, 2, 3 are 0x00, 0x01, 0x17 and n_0 = 1 at tick 2",
          (masks[:3], trace[1][0]), ([0x00, 0x01, 0x17], 1))
    check("(38.54.4): (n_1, n_2, n_4) = (2, 1, 2) at tick 3, (n_3, n_5, n_6) = (6, 5, 6) and n_7 = 0 at tick 4",
          ((trace[2][1], trace[2][2], trace[2][4]), (trace[3][3], trace[3][5], trace[3][6]), trace[3][7]),
          ((2, 1, 2), (6, 5, 6), 0))
    check("(38.54.4): n_7 = 3 at tick 5", trace[4][7], 3)
    runs = {}
    for name, first in (("A", [2, 0, 0, 0, 0, 0, 0, 0]), ("AB", [2, 2, 0, 0, 0, 0, 0, 0])):
        W = [(0, 0, 42)] * 8
        seq = []
        for t in range(3):
            W = world_step(cube, PRINTED, W, first if t == 0 else [0] * 8)
            seq.append(W[0][1])
        runs[name] = seq
    check("(38.54.5): n_0 = 1 in both runs at tick 2, and the two runs differ by sigma_XY(1) = 2 at tick 3",
          (runs["A"][1], runs["AB"][1], runs["A"][2] ^ runs["AB"][2]), (1, 1, pw(SXY, 1)))

    # (39.20.2): the isolated cell from (p, n) = (0, 1)
    orbit = [(0, 1)]
    while True:
        p, n = orbit[-1]
        nxt = (n, p ^ F3(n, 42))
        if nxt == orbit[0]:
            break
        orbit.append(nxt)
    check("(39.20.2): the isolated cell with word 42 runs (0,1) -> (1,4) -> (4,3) -> ... -> (1,0) -> (0,1), period 15",
          (len(orbit), orbit[:4], orbit[-1]), (15, [(0, 1), (1, 4), (4, 3), (3, 1)], (1, 0)))
    cnt = Counter()
    for p in range(8):
        for n in range(8):
            cnt[period(lambda s: (s[1], s[0] ^ pw(S, s[1])), (p, n))] += 1
    check("isolated cell: the 64 states have periods 1, 3, 5, 15 with multiplicities 1, 3, 15, 45",
          dict(cnt), {1: 1, 3: 3, 5: 15, 15: 45})

    # silent book world = T
    rng = random.Random(1)
    for N, coups, trials in ((1, PERMS3, 4), (2, PERMS3, 4), (4, [PRINTED, VARIANT, (S, SXY, SXY)], 20)):
        tor = Torus(N)
        good = True
        for coup in coups:
            for _ in range(trials):
                W = [(rng.randrange(8), rng.randrange(8), 42) for _ in range(tor.M)]
                W2 = world_step(tor, coup, W, [0] * tor.M)
                good &= all(w[2] == 42 for w in W2)
                good &= world_public(tor, W2) == step_T(tor, coup, world_public(tor, W))
        check("N=%d: on %d couplings, the silent book world keeps every word 42 and equals T(p,n) = (n, p + A n)"
              % (N, len(coups)), good, True)


PERMS3 = list(itertools.product(PERMS, repeat=3))


# ---------------------------------------------------------------------------
# 2. Second-order maps and the printed coupling (Theorem A)
# ---------------------------------------------------------------------------

def jordan_ranks(cols, mult_fn, maxpow):
    """Ranks of X^r for r = 0..maxpow, X given by an image function on column vectors."""
    ranks = [rank(cols)]
    cur = cols
    for _ in range(maxpow):
        cur = [mult_fn(v) for v in cur]
        ranks.append(rank(cur))
    return ranks


def predicted_ker(N, r):
    return N * N * (min(r, N) + min(r, 2 * N))


def part_printed():
    # the cube
    cube = Torus(2)
    cols = [flat(cube, b) for b in basis_planes(cube, 3)]
    fA = lambda v: flat(cube, apply_A(cube, PRINTED, unflat(cube, v, 3)))
    check("cube: the ranks of A^k for k = 0..4 are 24, 16, 8, 4, 0", jordan_ranks(cols, fA, 4), [24, 16, 8, 4, 0])
    Tcols = T_columns(cube, PRINTED)
    Trows = transpose(Tcols, 48)
    I48 = mat_id(48)
    check("cube: T^8 = 1 and T^4 != 1", (mat_pow(Trows, 8) == I48, mat_pow(Trows, 4) == I48), (True, False))
    dims = [48 - rank([a ^ b for a, b in zip(mat_pow(Trows, k), I48)]) for k in (1, 2, 4, 8)]
    check("cube: dim ker(T^k - 1) = 8, 16, 32, 48 for k = 1, 2, 4, 8", dims, [8, 16, 32, 48])
    pers = set()
    for b in range(48):
        st = unflat(cube, 1 << b, 6)
        pers.add(period(lambda s: step_T(cube, PRINTED, s), st))
    check("cube: each of the 48 single lit public bits has period exactly 8", pers, {8})
    fix = nullspace([a ^ b for a, b in zip(Trows, I48)], 48)
    good = all((v & (1 << 24) - 1) == v >> 24 and
               flat(cube, apply_A(cube, PRINTED, unflat(cube, v >> 24, 3))) == 0 for v in fix)
    check("cube: there are 2^8 rest states and each has p = n and A n = 0", (len(fix), good), (8, True))
    for N in (2, 4):
        tor = Torus(N)
        rest = []
        for w in range(8):
            planes = tuple(tor.full if w >> k & 1 else 0 for k in range(3))
            if step_T(tor, PRINTED, planes + planes) == planes + planes:
                rest.append(w)
        check("N=%d: the uniform worlds p = n = w at rest are w = 0, 2, 5, 7" % N, rest, [0, 2, 5, 7])
    odd = lambda planes: sum(bin(b).count("1") for b in planes) & 1
    check("cube: the parity of the number of lit public bits is conserved for all 216 couplings",
          all(odd(step_T(cube, coup, b)) == 1 for coup in PERMS3 for b in basis_planes(cube, 6)), True)
    check("isolated cell: that parity is not conserved, (0,1) -> (1,4)",
          (bin(0 | 1 << 3).count("1") & 1, bin(1 | 4 << 3).count("1") & 1), (1, 0))
    check("cube with rho_L = S: ord T = 12 and 2^4 rest states",
          (order_T(cube, VARIANT), dim_ker_A(cube, VARIANT)), (12, 4))
    # isolated cell
    Siso = [1 << S[k] for k in range(3)]
    Tiso = [1 << 3 + r for r in range(3)] + [(1 << r) ^ (Siso[r] << 3) for r in range(3)]
    left = nullspace(transpose([a ^ b for a, b in zip(Tiso, mat_id(6))], 6), 6)
    check("isolated cell (A = S): ord T = 15 and no nonzero T-invariant linear functional",
          (mat_order_small(Tiso), len(left)), (15, 0))

    # Jordan type of A and T on the torus
    for N in (1, 2, 4):
        tor = Torus(N)
        cols = [flat(tor, b) for b in basis_planes(tor, 3)]
        fA = lambda v, tor=tor: flat(tor, apply_A(tor, PRINTED, unflat(tor, v, 3)))
        rk = jordan_ranks(cols, fA, 2 * N)
        check("N=%d: dim ker A^r = N^2 (min(r,N) + min(r,2N)) for r = 1..2N, so A = N^2 J_N + N^2 J_2N" % N,
              [3 * tor.M - x for x in rk[1:]], [predicted_ker(N, r) for r in range(1, 2 * N + 1)])
    tor = Torus(8)
    cols = A_columns(tor, PRINTED)
    check("N=8: dim ker A = 2N^2 = 128", 3 * tor.M - rank(cols), 128)
    for N in (1, 2, 4, 8, 16, 32):
        tor = Torus(N)
        check("N=%d: A^(2N) = 0 and A^(2N-1) != 0" % N, nilpotency_index(tor, PRINTED, 4 * N + 4), 2 * N)
    for N in (1, 2, 4, 8, 16):
        check("N=%d: ord T = 4N = %d" % (N, 4 * N), order_T(Torus(N), PRINTED), 4 * N)
    for N in (1, 2, 4):
        tor = Torus(N)
        D = 6 * tor.M
        Tc = T_columns(tor, PRINTED)
        fT = lambda v, tor=tor: flat(tor, step_T(tor, PRINTED, unflat(tor, v, 6)))
        # (T + 1)^r: columns of T + 1 applied repeatedly
        cur = [t ^ (1 << i) for i, t in enumerate(Tc)]
        ks = [D - rank(cur)]
        for _ in range(4 * N - 1):
            cur = [fT(v) ^ v for v in cur]
            ks.append(D - rank(cur))
        check("N=%d: dim ker (T+1)^r = N^2 (min(r,2N) + min(r,4N)) for r = 1..4N, so T = N^2 J_2N(1) + N^2 J_4N(1)" % N,
              ks, [N * N * (min(r, 2 * N) + min(r, 4 * N)) for r in range(1, 4 * N + 1)])
        Tm = [1 << i for i in range(D)]
        got, want = [], []
        for m in range(1, 8 * N + 1):
            Tm = [fT(v) for v in Tm]
            got.append(D - rank([a ^ (1 << i) for i, a in enumerate(Tm)]))
            m2 = two_part(m)
            want.append(N * N * (min(m2, 2 * N) + min(m2, 4 * N)))
        check("N=%d: dim ker(T^m - 1) = N^2 (min(m_2,2N) + min(m_2,4N)) for m = 1..8N" % N, got, want)

    # rest worlds and conserved functionals
    for N in (1, 2, 4):
        tor = Torus(N)
        n3 = 3 * tor.M
        Tc = T_columns(tor, PRINTED)
        TmI = [t ^ (1 << i) for i, t in enumerate(Tc)]
        fixb = nullspace(transpose(TmI, 2 * n3), 2 * n3)
        Acols = A_columns(tor, PRINTED)
        rest_ok = all((v & (1 << n3) - 1) == v >> n3 and
                      flat(tor, apply_A(tor, PRINTED, unflat(tor, v >> n3, 3))) == 0 for v in fixb)
        left = nullspace(TmI, 2 * n3)          # phi with phi((T - 1) e_i) = 0 for all i
        leftA = nullspace(Acols, n3)           # f with f(A e_i) = 0 for all i
        form_ok = all((f & (1 << n3) - 1) == f >> n3 and
                      all(bin((f >> n3) & a).count("1") % 2 == 0 for a in Acols) for f in left)
        check("N=%d: 2^(2N^2) rest worlds, all (n,n) with A n = 0; the invariant functionals are exactly f(p)+f(n) with fA = 0"
              % N, (len(fixb), rest_ok, len(left), len(leftA), form_ok), (2 * N * N, True, 2 * N * N, 2 * N * N, True))

    # the layer map
    for N in (1, 2, 4, 8):
        lay = Torus(N, dim=2)
        Sz = pinv(RHO)                        # P_z^{-1}

        def Lmap(planes, lay=lay, Sz=Sz):
            inner = [planes[S[k]] ^ lay.shift(0, planes[SXY[k]]) ^ lay.shift(1, planes[SYZ[k]]) for k in range(3)]
            return tuple(inner[Sz[k]] for k in range(3))
        cols = [flat(lay, b) for b in basis_planes(lay, 3)]
        cur = cols
        for _ in range(N):
            cur = [flat(lay, Lmap(unflat(lay, v, 3))) for v in cur]
        rows = transpose(cur, 3 * lay.M)
        check("N=%d: the layer map L^N is idempotent of rank 2N^2 = %d" % (N, 2 * N * N),
              (mat_mul(rows, rows) == rows, rank(cur)), (True, 2 * N * N))

    # periods of single states
    rng = random.Random(2)
    for N, coup, name in ((2, PRINTED, "printed"), (4, PRINTED, "printed"),
                          (2, (S, SXY, SXY), "(S, sigma_XY, sigma_XY)"), (4, (S, SXY, SXY), "(S, sigma_XY, sigma_XY)"),
                          (4, (S, S, S), "(S, S, S)"), (4, (IDP, IDP, S), "(1, 1, S)")):
        tor = Torus(N)
        good = True
        for trial in range(30):
            if trial % 3 == 0:
                st = tuple(rng.getrandbits(tor.M) for _ in range(6))
            elif trial % 3 == 1:
                st = [0] * 6
                st[rng.randrange(6)] = 1 << rng.randrange(tor.M)
                st = tuple(st)
            else:
                st = tuple(rng.getrandbits(tor.M) & rng.getrandbits(tor.M) & rng.getrandbits(tor.M) for _ in range(6))
            per = period(lambda s: step_T(tor, coup, s), st)
            p, n = st[:3], st[3:]
            if step_T(tor, coup, st) == st:
                pred = 1
            else:
                i, pp, nn = 1, apply_A(tor, coup, p), apply_A(tor, coup, n)   # A^(2^(i-1)) p, n
                while (any(pp) or any(nn)) and 2 ** i <= 8 * N:
                    for _ in range(2 ** (i - 1)):
                        pp, nn = apply_A(tor, coup, pp), apply_A(tor, coup, nn)
                    i += 1
                pred = 2 ** i
            good &= per == pred
        check("N=%d, coupling %s of type %s: 30 states have the period 1 or least 2^i with A^(2^(i-1)) p = A^(2^(i-1)) n = 0"
              % (N, name, coupling_type(coup)), good, True)
    for N in (2, 4):
        tor = Torus(N)
        good = long_ok = True
        for trial in range(40):
            st = tuple(rng.getrandbits(tor.M) & rng.getrandbits(tor.M) for _ in range(6))
            per = period(lambda s: step_T(tor, PRINTED, s), st)
            p, n = st[:3], st[3:]
            for _ in range(N):
                p, n = apply_A(tor, PRINTED, p), apply_A(tor, PRINTED, n)
            good &= (per == 4 * N) == (any(p) or any(n))
            if sum_words(tor, st[:3]) not in (0, J) or sum_words(tor, st[3:]) not in (0, J):
                long_ok &= per == 4 * N
        check("N=%d: on 40 states, period 4N iff A^N p != 0 or A^N n != 0; a coordinate sum outside {0,j} gives 4N" % N,
              (good, long_ok), (True, True))


# ---------------------------------------------------------------------------
# 3. The general law on finite 2-groups (Theorem B)
# ---------------------------------------------------------------------------

def group_table(name):
    if name in ("Z2", "Z8", "Z16", "Z3"):
        m = int(name[1:])
        el = list(range(m))
        op = lambda a, b: (a + b) % m
    elif name == "Z4xZ2":
        el = [(a, b) for a in range(4) for b in range(2)]
        op = lambda a, b: ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2)
    elif name == "Z2^3":
        el = list(range(8))
        op = lambda a, b: a ^ b
    elif name == "D4":                       # r^a s^b with s r s = r^-1
        el = [(a, b) for a in range(4) for b in range(2)]
        op = lambda x, y: ((x[0] + (y[0] if x[1] == 0 else -y[0])) % 4, (x[1] + y[1]) % 2)
    elif name == "Q8":                       # i^a j^b with j i = i^-1 j and j^2 = i^2
        el = [(a, b) for a in range(4) for b in range(2)]

        def op(x, y):
            a2 = (x[0] + (y[0] if x[1] == 0 else -y[0])) % 4
            if x[1] == 1 and y[1] == 1:
                return ((a2 + 2) % 4, 0)
            return (a2, (x[1] + y[1]) % 2)
    idx = {g: i for i, g in enumerate(el)}
    return [[idx[op(g, h)] for h in el] for g in el]


def group_T(table, m, B):
    """T for (A n)_i = sum_g B_g n_{i g}; B maps a group index to m rows (bit l of row k)."""
    n = len(table)
    D = n * m
    Arows = []
    for i in range(n):
        for k in range(m):
            r = 0
            for g, Bg in B.items():
                jcell = table[i][g]
                for l in range(m):
                    if Bg[k] >> l & 1:
                        r ^= 1 << jcell * m + l
            Arows.append(r)
    return [1 << D + r for r in range(D)] + [(1 << r) ^ (Arows[r] << D) for r in range(D)]


def averaged_T(m, B):
    M0 = [0] * m
    for Bg in B.values():
        M0 = [M0[k] ^ Bg[k] for k in range(m)]
    return [1 << m + r for r in range(m)] + [(1 << r) ^ (M0[r] << m) for r in range(m)], M0


def part_general():
    names = ("Z2", "Z8", "Z16", "Z4xZ2", "Z2^3", "D4", "Q8", "Z3")
    for name in names:
        t = group_table(name)
        n = len(t)
        assoc = all(t[t[a][b]][c] == t[a][t[b][c]] for a in range(n) for b in range(n) for c in range(n))
        unit = all(t[0][a] == a == t[a][0] for a in range(n))
        inv = all(any(t[a][b] == 0 for b in range(n)) for a in range(n))
        comm = all(t[a][b] == t[b][a] for a in range(n) for b in range(n))
        check("%s is a group of order %d (abelian: %s)" % (name, n, comm), (assoc, unit, inv, comm),
              (True, True, True, name not in ("D4", "Q8")))
    rng = random.Random(3)
    odd_seen = set()
    for name in names[:-1]:
        t = group_table(name)
        n = len(t)
        good, cases = True, 0
        for m in (1, 2, 3, 4):
            for _ in range(8):
                B = {g: [rng.randrange(1 << m) for _ in range(m)] for g in rng.sample(range(n), min(n, 3))}
                T = group_T(t, m, B)
                T0, _ = averaged_T(m, B)
                d = mat_order_small(T0)
                mult = d * n                    # the |G|-th power of the augmentation ideal is 0, so T^mult should be 1
                ok_mult = mat_pow(T, mult) == mat_id(len(T))
                if not ok_mult:
                    good = False
                    continue
                o = exact_order(T, mult)
                good &= o % d == 0 and two_part(o // d) == o // d
                cases += 1
        check("%s: for %d random couplings (block sizes m = 1..4), T^(|G| ord T_0) = 1 and ord T / ord T_0 is a power of 2"
              % (name, cases), good, True)
        # m = 3 with M_0 j = 0: the odd part of ord T is 1, 3 or 5
        good = True
        for _ in range(12):
            gs = rng.sample(range(n), min(n, 3))
            B = {g: [rng.randrange(8) for _ in range(3)] for g in gs}
            # force M_0 j = 0 by correcting the first matrix
            _, M0 = averaged_T(3, B)
            g0 = gs[0]
            for k in range(3):
                if bin(M0[k]).count("1") & 1:
                    B[g0][k] ^= 1
            T = group_T(t, 3, B)
            T0, M0 = averaged_T(3, B)
            assert all(bin(r).count("1") % 2 == 0 for r in M0)
            d = mat_order_small(T0)
            o = exact_order(T, d * n)
            odd_seen.add(odd_part(o))
            good &= odd_part(o) in (1, 3, 5)
        check("%s: 12 random couplings with m = 3 and M_0 j = 0 have odd part of ord T in {1, 3, 5}" % name, good, True)
    check("the odd parts 1, 3 and 5 all occur in these samples", odd_seen, {1, 3, 5})
    # the 2-group hypothesis cannot be dropped
    t = group_table("Z3")
    E20 = [0, 0, 1]                              # rows of the matrix unit E_{2,0}
    Srows = [1 << S[k] for k in range(3)]
    B = {0: Srows, 1: E20}
    T = group_T(t, 3, B)
    T0, M0 = averaged_T(3, B)
    check("Z/3, B_0 = S, B_1 = E_20, B_2 = 0: M_0 b = (b1, b2, 0) and ord T_0 = 8", (M0, mat_order_small(T0)),
          ([2, 4, 0], 8))
    check("Z/3 example: ord T = 504 = 2^3 * 63, so the odd parts 63 and 1 differ", mat_order_small(T), 504)
    Arows = [r >> 9 for r in T[9:]]
    A3 = mat_mul(Arows, mat_mul(Arows, Arows))
    want = [(1 << r) ^ (1 << (t[r // 3][1] * 3 + r % 3)) for r in range(9)]   # (A^3 n)_i = n_i + n_{i+1}
    check("Z/3 example: A^3 = (1 + x) I, so A is not nilpotent", A3, want)


# ---------------------------------------------------------------------------
# 4. All 216 axis-permutation couplings (Theorem C)
# ---------------------------------------------------------------------------

def perm_matrix(pi):
    """Rows (bit l of row k) of the matrix (P b)_k = b_{pi(k)}."""
    return [1 << pi[k] for k in range(3)]


def perm_rows(coup):
    rows = perm_matrix(S)
    for P in coup:
        rows = [a ^ b for a, b in zip(rows, perm_matrix(P))]
    return rows


def apply_mats(tor, mats, n):
    """A n for A = B_0 + sum_d B_{d+1} x_d with m x m matrices B given by rows."""
    m = len(n)
    out = [0] * m
    for d, B in enumerate(mats):
        planes = n if d == 0 else [tor.shift(d - 1, b) for b in n]
        for k in range(m):
            for l in range(m):
                if B[k] >> l & 1:
                    out[k] ^= planes[l]
    return tuple(out)


def charpoly_mod2(rows):
    """Coefficients c_0..c_m of det(t - M) mod 2 (Faddeev-LeVerrier over the integers)."""
    m = len(rows)
    M = [[rows[i] >> j & 1 for j in range(m)] for i in range(m)]
    c = [0] * (m + 1)
    c[m] = 1
    X = [[0] * m for _ in range(m)]
    for k in range(1, m + 1):
        X = [[sum(M[i][q] * X[q][j] for q in range(m)) + (c[m - k + 1] if i == j else 0) for j in range(m)]
             for i in range(m)]
        c[m - k] = -sum(M[i][q] * X[q][i] for i in range(m) for q in range(m)) // k
    return [x % 2 for x in c]


def frobenius_ok(tor, mats, M0rows):
    """chi_{M_0}(A^N) = 0, tested on the generators delta_0 e_k."""
    m = len(M0rows)
    c = charpoly_mod2(M0rows)
    for g in generators(m):
        total, v = [0] * m, g
        for i in range(m + 1):
            if c[i]:
                total = [a ^ b for a, b in zip(total, v)]
            if i < m:
                for _ in range(tor.N):
                    v = apply_mats(tor, mats, v)
        if any(total):
            return False
    return True



def layer_kernel_dim(N, coup):
    """dim ker A computed as dim ker(L^N - 1) on one z-layer."""
    lay = Torus(N, dim=2)
    Pzi = pinv(coup[2])

    def Lmap(planes):
        inner = [planes[S[k]] ^ lay.shift(0, planes[coup[0][k]]) ^ lay.shift(1, planes[coup[1][k]]) for k in range(3)]
        return tuple(inner[Pzi[k]] for k in range(3))
    cols = [flat(lay, b) for b in basis_planes(lay, 3)]
    cur = cols
    for _ in range(N):
        cur = [flat(lay, Lmap(unflat(lay, v, 3))) for v in cur]
    return 3 * lay.M - rank([a ^ b for a, b in zip(cur, cols)])


def part_classification():
    types = {coup: coupling_type(coup) for coup in PERMS3}
    cnt = Counter(types.values())
    check("type counts: Zero-even 7, Zero-mixed 9, Nil 36, Id 16, Inv 36, Split 72, Split-0 12, Ord3 28",
          dict(cnt), {k: v[2] for k, v in TABLE.items()})
    # counts by the number k of odd axes (the hand count)
    bys = Counter()
    for coup, ty in types.items():
        k = sum(P not in EVEN for P in coup)
        base = "Zero" if ty.startswith("Zero") else ("Split" if ty.startswith("Split") else ty)
        bys[(base, k)] += 1
    want = {("Zero", 0): 7, ("Zero", 2): 9, ("Id", 0): 7, ("Id", 2): 9, ("Inv", 1): 18, ("Inv", 2): 18,
            ("Nil", 1): 18, ("Nil", 2): 18, ("Ord3", 0): 13, ("Ord3", 2): 9, ("Ord3", 3): 6,
            ("Split", 1): 45, ("Split", 2): 18, ("Split", 3): 21}
    check("type counts split by the number k of odd axes as in the hand count", dict(bys), want)
    ell0 = Counter(sum(P not in EVEN for P in coup) for coup, ty in types.items() if ty == "Split-0")
    check("the 12 Split couplings with ell = 0 have k = 1 (9 of them) or k = 3 (3 of them)", dict(ell0), {1: 9, 3: 3})
    s0_ok = all(({P for P in c if P in EVEN} <= {S}) and len({P for P in c if P not in EVEN}) == 1
                for c, ty in types.items() if ty == "Split-0")
    check("Split-0: S on two axes and a transposition on the third, or one transposition on all three axes", s0_ok, True)
    exc_ok = all(sum(P in EVEN for P in c) == 1 and [P for P in c if P in EVEN] == [S] and
                 len({P for P in c if P not in EVEN}) == 1 for c, ty in types.items() if ty == "Zero-mixed")
    check("Zero-mixed: one axis carries S, the other two carry the same transposition", exc_ok, True)
    nil_ok = all(m2_tr(m2_mul(restrict(M0_word(c)), pmat(S))) == 1 for c, ty in types.items() if ty == "Nil")
    check("Nil: tr(M_0' S') = 1 for all 36", nil_ok, True)
    W2 = frozenset({(2, 0, 0), (0, 2, 0), (0, 0, 2)})
    sym_ok = all(det_poly(A_prime_poly(c)) == W2 for c, ty in types.items() if ty == "Split-0")
    lin_ok = all(any(sum(m) == 1 for m in det_poly(A_prime_poly(c))) for c, ty in types.items() if ty == "Split")
    check("det A' = X^2 + Y^2 + Z^2 = W^2 for the 12 Split-0 couplings; det A' has a linear term for the 72 others",
          (sym_ok, lin_ok), (True, True))
    e = A_prime_poly(PRINTED)
    trp = poly_add(e[0][0], e[1][1])
    check("printed: tr A' = Z and det A' = X + Y + Z + X^2 + Y^2 + Z^2 + XY",
          (trp, det_poly(e)), (frozenset({ZV}), frozenset({XV, YV, ZV, (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0)})))
    check("the printed coupling is Nil and the rho_L = S variant is Inv",
          (types[PRINTED], types[VARIANT]), ("Nil", "Inv"))

    # orders and kernels
    for N in (1, 2, 4, 8, 16):
        tor = Torus(N)
        bad, hist = [], Counter()
        for coup in PERMS3:
            o = order_T(tor, coup)
            hist[o] += 1
            if N == 1:
                T0 = T_columns(tor, coup)
                pred = mat_order_small(transpose(T0, 6))
            else:
                pred = TABLE[types[coup]][0] * N
            if o != pred:
                bad.append(coup)
        check("N=%d: ord T matches the table for all 216 couplings%s" % (N, " (at N = 1, T = T_0)" if N == 1 else ""),
              bad, [])
        if N == 2:
            check("cube: the orders are 4, 8, 12, 20 with multiplicities 7, 45, 136, 28",
                  dict(hist), {4: 7, 8: 45, 12: 136, 20: 28})
        check("N=%d: no coupling has an order divisible by 15" % N, [o for o in hist if o % 15 == 0], [])
        # odd part of ord T equals odd part of ord T_0
        if N in (2, 4):
            bad_odd = []
            for coup in PERMS3:
                M0 = M0_word(coup)
                M0rows = [sum((M0(1 << l) >> k & 1) << l for l in range(3)) for k in range(3)]
                T0 = [1 << 3 + r for r in range(3)] + [(1 << r) ^ (M0rows[r] << 3) for r in range(3)]
                if odd_part(order_T(tor, coup)) != odd_part(mat_order_small(T0)):
                    bad_odd.append(coup)
            check("N=%d: the odd part of ord T equals that of the averaged cell for all 216" % N, bad_odd, [])
    for N in (2, 4):
        tor = Torus(N)
        bad = [c for c in PERMS3 if dim_ker_A(tor, c) != TABLE[types[c]][1] * N * N]
        check("N=%d: dim ker A matches the table for all 216 couplings" % N, bad, [])
        bad = [c for c in PERMS3 if layer_kernel_dim(N, c) != dim_ker_A(tor, c)]
        check("N=%d: dim ker A = dim ker(L^N - 1) on one z-layer for all 216 couplings" % N, bad, [])
    bad = [c for c in PERMS3 if layer_kernel_dim(8, c) != TABLE[types[c]][1] * 64]
    check("N=8: dim ker A (computed on one z-layer) matches the table for all 216 couplings", bad, [])
    for N in (2, 4, 8):
        tor = Torus(N)
        bad = []
        for coup in PERMS3:
            M0rows = perm_rows(coup)
            if not frobenius_ok(tor, [perm_matrix(S)] + [perm_matrix(P) for P in coup], M0rows):
                bad.append(coup)
        check("N=%d: chi_{M_0}(A^N) = 0 for all 216 couplings" % N, bad, [])
    nus = {}
    for N in (1, 2, 4, 8, 16):
        tor = Torus(N)
        for coup, ty in types.items():
            if ty in ("Zero-even", "Zero-mixed", "Nil"):
                nus.setdefault((ty, N), set()).add(nilpotency_index(tor, coup, 2 * N))
    check("least nu with A^nu = 0: N for Zero-even (N <= 16), 2N for Nil (N <= 16), 3N/2 for Zero-mixed (2 <= N <= 16)",
          {key: v for key, v in nus.items() if key != ("Zero-mixed", 1)},
          {(ty, N): {f(N)} for N in (1, 2, 4, 8, 16)
           for ty, f in (("Zero-even", lambda N: N), ("Nil", lambda N: 2 * N), ("Zero-mixed", lambda N: 3 * N // 2))
           if (ty, N) != ("Zero-mixed", 1)})
    for N in (2, 4):
        tor = Torus(N)
        cols0 = [flat(tor, b) for b in basis_planes(tor, 3)]
        bad = []
        for coup in PERMS3:
            if types[coup] != "Nil":
                continue
            fA = lambda v, coup=coup: flat(tor, apply_A(tor, coup, unflat(tor, v, 3)))
            rk = jordan_ranks(cols0, fA, 2 * N)
            if [3 * tor.M - x for x in rk[1:]] != [predicted_ker(N, r) for r in range(1, 2 * N + 1)]:
                bad.append(coup)
        check("N=%d: all 36 Nil couplings have Jordan type N^2 J_N + N^2 J_2N" % N, bad, [])
        bad = []
        for coup in PERMS3:
            if types[coup] != "Zero-even":
                continue
            fA = lambda v, coup=coup: flat(tor, apply_A(tor, coup, unflat(tor, v, 3)))
            rk = jordan_ranks(cols0, fA, N)
            if [3 * tor.M - x for x in rk[1:]] != [3 * N * N * r for r in range(1, N + 1)]:
                bad.append(coup)
        check("N=%d: all 7 Zero-even couplings have Jordan type 3N^2 J_N" % N, bad, [])
    # each rest world is determined by any coordinate layer
    for N, coups in ((2, PERMS3), (4, [PRINTED, VARIANT, (S, SXY, SXY), (IDP, S, RHO)])):
        tor = Torus(N)
        n3 = 3 * tor.M
        bad = []
        for coup in coups:
            ker = nullspace(transpose(A_columns(tor, coup), n3), n3)
            for d in range(3):
                mask = 0
                for c in range(tor.M):
                    if tor.coords(c)[d] == 0:
                        for k in range(3):
                            mask |= 1 << k * tor.M + c
                if rank([v & mask for v in ker]) != len(ker):
                    bad.append((coup, d))
        check("N=%d: on %d couplings, each rest world is determined by its layer i_d = 0, for d = x, y, z"
              % (N, len(coups)), bad, [])
    rng = random.Random(4)
    for N in (2, 4):
        tor = Torus(N)
        bad = []
        for coup in PERMS3:
            if types[coup] != "Nil":
                continue
            for _ in range(6):
                st = tuple(rng.getrandbits(tor.M) for _ in range(6))
                if sum_words(tor, st[:3]) in (0, J) and sum_words(tor, st[3:]) in (0, J):
                    continue
                if period(lambda s: step_T(tor, coup, s), st) != 4 * N:
                    bad.append(coup)
        check("N=%d: for all 36 Nil couplings, random states with a coordinate sum outside {0,j} have period 4N" % N,
              bad, [])


# ---------------------------------------------------------------------------
# 5. The light cone (Theorem D)
# ---------------------------------------------------------------------------

def directed_distance(tor, s, c):
    a, b = tor.coords(s), tor.coords(c)
    return sum((a[d] - b[d]) % tor.N for d in range(tor.dim))


def linear_cone(tor, coup, words=(1, 2, 4), horizon=None):
    """Cells c with (A^e)_{c,0} w != 0 for some e and some w in `words`; first such e.
    The default horizon 3 N^3 - 1 is exact, since A^e for larger e is a combination
    of lower powers (Cayley-Hamilton)."""
    if horizon is None:
        horizon = 3 * tor.M - 1
    first = {}
    vecs = [tuple((w >> k & 1) for k in range(3)) for w in words]
    e = 0
    while any(any(v) for v in vecs):
        sup = 0
        for v in vecs:
            sup |= v[0] | v[1] | v[2]
        c = 0
        while sup:
            if sup & 1 and c not in first:
                first[c] = e
            sup >>= 1
            c += 1
        vecs = [apply_A(tor, coup, v) for v in vecs]
        e += 1
        if e > horizon:
            break
    return first


def cone_mask(tor, coup, horizon):
    """Bit mask of the cells c with (A^e)_{c,0} != 0 for some e < horizon."""
    mask = 0
    for v in generators(3):
        for _ in range(horizon):
            mask |= v[0] | v[1] | v[2]
            v = apply_A(tor, coup, v)
    return mask


def reached_mask(tor, coup):
    """Cells lit at some time of the full orbits of the states (0, delta_0 e_k) under T."""
    mask = 0
    for g in generators(3):
        start = (0, 0, 0) + g
        st = start
        while True:
            for b in st:
                mask |= b
            st = step_T(tor, coup, st)
            if st == start:
                break
    return mask


def pattern(coup):
    """(number of odd axes, are two of the odd / of the two even permutations equal)"""
    odd = [P for P in coup if P not in EVEN]
    even = [P for P in coup if P in EVEN]
    k = len(odd)
    if k == 0:
        return "0"
    if k == 1:
        return "1=" if even[0] == even[1] else "1!"
    if k == 2:
        return "2=" if odd[0] == odd[1] else "2!"
    return {1: "3=", 2: "3~", 3: "3!"}[len(set(odd))]


# pattern: (count, |K| for N = 2, 4, 8, 16, greatest directed distance in K)
CONES = {"0": (27, (4, 16, 64, 256), lambda N: N - 1), "3=": (3, (4, 16, 64, 256), lambda N: N - 1),
         "2=": (27, (6, 28, 128, 584), lambda N: 3 * N // 2 - 1),
         "1=": (27, (6, 30, 144, 684), lambda N: 3 * N // 2 - 1),
         "3~": (18, (6, 30, 144, 672), lambda N: 2 * N - 2),
         "3!": (6, (7, 41, 231, 1271), lambda N: 2 * N - 2),
         "1!": (54, (7, 41, 231, 1283), lambda N: 2 * N - 1),
         "2!": (54, (8, 44, 228, 1168), lambda N: 2 * N - 1)}


def bit_disjoint(co):
    a, b, c = co
    return a & b == 0 and b & c == 0 and a & c == 0


def part_cone():
    sizes, v0sizes, outside = {}, {}, {}
    for N in (2, 4, 8, 16, 32):
        tor = Torus(N)
        first = linear_cone(tor, PRINTED, horizon=4 * N)     # A^(2N) = 0, checked above for N <= 32
        dist = {c: directed_distance(tor, 0, c) for c in first}
        sizes[N] = len(first)
        if N <= 8:
            ball = sum(1 for c in range(tor.M) if directed_distance(tor, 0, c) < 2 * N)
            check("N=%d: the printed cone K lies in directed distance < 2N, reaches 2N-1, has %d cells, the ball has %d"
                  % (N, len(first), ball), (max(dist.values()) == 2 * N - 1, all(first[c] >= dist[c] for c in first)),
                  (True, True))
        jc = linear_cone(tor, PRINTED, words=(J,), horizon=4 * N)
        offs = {tuple((-x) % N for x in tor.coords(c)) for c in jc}
        want = {co for co in itertools.product(range(N), repeat=3) if bit_disjoint(co)}
        check("N=%d: the j-part of the cone is the N^2 = %d offsets with pairwise bit-disjoint coordinates, reached at tick |delta|"
              % (N, N * N), (offs == want, len(offs), all(jc[c] == directed_distance(tor, 0, c) for c in jc)),
              (True, N * N, True))
        vc = linear_cone(tor, PRINTED, words=(3, 6), horizon=4 * N)
        v0sizes[N] = len(vc)
        outside[N] = len(set(jc) - set(vc))
        vecs = generators(3)
        for _ in range(2 * N - 1):
            vecs = [apply_A(tor, PRINTED, v) for v in vecs]
        c = tor.index((1, 1, N - 1))                 # s - c = (N-1, N-1, 1) with s = 0
        cols = [sum((v[k] >> c & 1) << k for k in range(3)) for v in vecs]
        # column l of S(I+J) is S applied to e_l + j
        want_cols = [pw(S, (1 << l) ^ J) for l in range(3)]
        check("N=%d: the block of A^(2N-1) at offset (N-1, N-1, 1) is S(I+J)" % N, cols, want_cols)
    check("|K| = 8, 44, 228, 1168, 5936 for N = 2, 4, 8, 16, 32", sizes, {2: 8, 4: 44, 8: 228, 16: 1168, 32: 5936})
    check("V_0-part of the cone has 8, 44, 228, 1160, 5864 cells; 0, 0, 0, 8, 72 cells of the j-part lie outside it",
          (v0sizes, outside), ({2: 8, 4: 44, 8: 228, 16: 1160, 32: 5864}, {2: 0, 4: 0, 8: 0, 16: 8, 32: 72}))
    one = Torus(1)
    vecs = [apply_A(one, PRINTED, v) for v in generators(3)]
    cols = [sum((v[k] & 1) << k for k in range(3)) for v in vecs]
    check("N=1: the sharpness clause fails, the block is A = M_0 and not S(I+J)",
          (cols == [M0_word(PRINTED)(1 << l) for l in range(3)], cols == [pw(S, (1 << l) ^ J) for l in range(3)]),
          (True, False))
    # all 216 couplings
    cnt = Counter(pattern(c) for c in PERMS3)
    check("coupling patterns: 27 with three even axes, 27 + 54 with one odd axis, 27 + 54 with two, 3 + 18 + 6 with three",
          dict(cnt), {key: v[0] for key, v in CONES.items()})
    for q, N in enumerate((2, 4, 8, 16)):
        tor = Torus(N)
        dist = [directed_distance(tor, 0, c) for c in range(tor.M)]
        disjoint = sum(1 << c for c in range(tor.M) if bit_disjoint(tuple((-x) % N for x in tor.coords(c))))
        got = {}
        inside = same = thirty = True
        for coup in PERMS3:
            K = cone_mask(tor, coup, 2 * N)
            inside &= K & disjoint == disjoint
            if N <= 8:
                same &= K == reached_mask(tor, coup)
            if pattern(coup) in ("0", "3="):
                thirty &= K == disjoint
            cells = [c for c in range(tor.M) if K >> c & 1]
            got.setdefault(pattern(coup), set()).add((len(cells), max(dist[c] for c in cells)))
        if N <= 8:
            check("N=%d: for all 216 couplings the cells lit over a full period of T from (0, delta_0 w) are those with a "
                  "nonzero block of A^e, e < 2N" % N, same, True)
        check("N=%d: K contains the bit-disjoint offsets for all 216 couplings and equals them for patterns 0 and 3=" % N,
              (inside, thirty), (True, True))
        check("N=%d: size and greatest directed distance (< 2N) of K for the eight patterns" % N,
              got, {key: {(v[1][q], v[2](N))} for key, v in CONES.items()})

    # general m x m couplings: chi_{M_0}(A^N) = 0 and cone in directed distance < mN
    rng = random.Random(6)
    for m, D, N in ((1, 2, 8), (1, 3, 4), (2, 3, 4), (2, 3, 8), (3, 2, 4), (3, 4, 4)):
        tor = Torus(N, dim=D)
        frob = near = True
        for _ in range(6):
            mats = [[rng.randrange(1 << m) for _ in range(m)] for _ in range(D + 1)]
            M0rows = [0] * m
            for B in mats:
                M0rows = [a ^ b for a, b in zip(M0rows, B)]
            frob &= frobenius_ok(tor, mats, M0rows)
            seen_short = seen_all = 0
            for v in generators(m):
                for e in range(m * tor.M):       # all powers, by Cayley-Hamilton over F_2
                    for b in v:
                        seen_all |= b
                        if e < m * N:
                            seen_short |= b
                    v = apply_mats(tor, mats, v)
            near &= seen_all == seen_short
            near &= all(directed_distance(tor, 0, c) < m * N for c in range(tor.M) if seen_all >> c & 1)
        check("m=%d, D=%d, N=%d: 6 random couplings by m x m matrices satisfy chi_{M_0}(A^N) = 0 and have their cone in "
              "directed distance < mN" % (m, D, N), (frob, near), (True, True))

    # the nonlinear book rule with arbitrary sources
    N = 4
    tor = Torus(N)
    rng = random.Random(5)
    Kp = set(linear_cone(tor, PRINTED))
    far = {c for c in range(tor.M) if directed_distance(tor, 0, c) >= 2 * N}
    ever = set()
    sub_ok = True
    for trial in range(12):
        base = [(rng.randrange(8), rng.randrange(8), 42) for _ in range(tor.M)]
        Wa, Wb = base[:], base[:]
        Wa[0] = (rng.randrange(8), rng.randrange(8), rng.randrange(64))
        Wb[0] = (rng.randrange(8), rng.randrange(8), rng.randrange(64))
        seen = set()
        for t in range(48):
            for c in range(tor.M):
                if Wa[c][:2] != Wb[c][:2]:
                    seen.add(c)
            ca = [rng.randrange(64)] + [0] * (tor.M - 1)
            cb = [rng.randrange(64)] + [0] * (tor.M - 1)
            Wa, Wb = world_step(tor, PRINTED, Wa, ca), world_step(tor, PRINTED, Wb, cb)
            sub_ok &= all(Wa[c][2] == 42 == Wb[c][2] for c in range(1, tor.M))
        sub_ok &= seen <= Kp
        ever |= seen
    check("N=4 book rule, printed coupling, one source with random words and controls (12 runs of 48 ticks): "
          "other words stay 42 and every affected cell lies in K", sub_ok, True)
    check("N=4 book rule: the affected cells together form all of K (44 cells), and the 4 cells at distance >= 8 are never affected",
          (ever == Kp, len(ever), ever & far, len(far)), (True, 44, set(), 4))
    good = True
    for trial in range(30):
        coup = rng.choice(PERMS3)
        sources = rng.sample(range(tor.M), rng.randint(1, 3))
        K0 = linear_cone(tor, coup)            # cone of cell 0; translate for other sources
        base = [(rng.randrange(8), rng.randrange(8), 42) for _ in range(tor.M)]
        Wa, Wb = base[:], base[:]
        for s in sources:
            Wa[s] = (rng.randrange(8), rng.randrange(8), rng.randrange(64))
            Wb[s] = (rng.randrange(8), rng.randrange(8), rng.randrange(64))
        firstdiff = {}
        for t in range(40):
            for c in range(tor.M):
                if c not in firstdiff and Wa[c][:2] != Wb[c][:2]:
                    firstdiff[c] = t
            ca = [rng.randrange(64) if c in sources else 0 for c in range(tor.M)]
            cb = [rng.randrange(64) if c in sources else 0 for c in range(tor.M)]
            Wa, Wb = world_step(tor, coup, Wa, ca), world_step(tor, coup, Wb, cb)
            good &= all(Wa[c][2] == 42 == Wb[c][2] for c in range(tor.M) if c not in sources)
        for c, t in firstdiff.items():
            if c in sources:
                continue
            # c is in the translated cone of some source, and t >= the least directed distance
            co = tor.coords(c)
            in_cone = False
            for s in sources:
                so = tor.coords(s)
                shifted = tor.index(tuple(co[d] - so[d] for d in range(3)))
                in_cone |= shifted in K0
            near = min(directed_distance(tor, s, c) for s in sources)
            good &= in_cone and near <= t and near < 2 * N
    check("N=4 book rule, 30 runs with random couplings and 1 to 3 sources: other words stay 42, affected cells lie in the "
          "union of the source cones at distance < 2N, and no cell differs before its directed distance", good, True)


def main():
    part_book()
    part_printed()
    part_general()
    part_classification()
    part_cone()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
