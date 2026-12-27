"""Checks for endpoint-index-memory.md (python-flint 0.9.0).

Quantum memory needed to answer one arithmetic question about records of
complementary slots after the axes are revealed: the domain question
h > 5040, the endpoint index for 85 frames, the threshold words w, the
classical reader with abstention, and independent copies.
"""
import cmath
import itertools
import math
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 200
checks = 0


def ok(cond, what):
    global checks
    if not cond:
        raise SystemExit("FAIL: " + what)
    checks += 1


# ---------------------------------------------------------------- exact field Q(sqrt3, i)
class K:
    """a + b*sqrt3 + i*(c + d*sqrt3) with rational a, b, c, d."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fr(a), Fr(b), Fr(c), Fr(d)

    def __add__(s, o):
        return K(s.a + o.a, s.b + o.b, s.c + o.c, s.d + o.d)

    def __sub__(s, o):
        return K(s.a - o.a, s.b - o.b, s.c - o.c, s.d - o.d)

    def __mul__(s, o):
        def m(x, y, u, v):          # (x + y s)(u + v s)
            return x * u + 3 * y * v, x * v + y * u
        r1, r2 = m(s.a, s.b, o.a, o.b)
        r3, r4 = m(s.c, s.d, o.c, o.d)
        i1, i2 = m(s.a, s.b, o.c, o.d)
        i3, i4 = m(s.c, s.d, o.a, o.b)
        return K(r1 - r3, r2 - r4, i1 + i3, i2 + i4)

    def conj(s):
        return K(s.a, s.b, -s.c, -s.d)

    def iszero(s):
        return s.a == 0 and s.b == 0 and s.c == 0 and s.d == 0

    def inv(s):
        n = s * s.conj()                       # real: n.a + n.b sqrt3
        den = n.a * n.a - 3 * n.b * n.b
        ninv = K(n.a / den, -n.b / den)
        return s.conj() * ninv


ZERO, ONE = K(), K(1)
S3 = Fr(1, 3)                                  # 1/sqrt3 = sqrt3/3


def marker(x):
    """Projector of the cube marker of row x = x1 x2 x3 (x1 most significant)."""
    nx, ny, nz = [(-1) ** ((x >> k) & 1) for k in (2, 1, 0)]
    h = Fr(1, 2)
    return [[K(h, h * nz * S3), K(0, h * nx * S3, 0, -h * ny * S3)],
            [K(0, h * nx * S3, 0, h * ny * S3), K(h, -h * nz * S3)]]


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def kron(A, B):
    n, m = len(A), len(B)
    return [[A[i // m][j // m] * B[i % m][j % m] for j in range(n * m)] for i in range(n * m)]


def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), ZERO) for j in range(p)] for i in range(n)]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]


def rank(rows):
    rows = [r[:] for r in rows]
    rk, ncol = 0, len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if not rows[i][c].iszero()), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = rows[rk][c].inv()
        rows[rk] = [v * inv for v in rows[rk]]
        for i in range(len(rows)):
            if i != rk and not rows[i][c].iszero():
                f = rows[i][c]
                rows[i] = [v - f * w for v, w in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def commutant_dim(gens, n, corner=None):
    """dim {X : [X, G] = 0 for all G (and X = P X P if corner P is given)}."""
    eqs = []
    def coeff_rows(fn):
        # fn(E) for each matrix unit E gives a matrix; collect linear equations entrywise
        cols = []
        for a_ in range(n):
            for b_ in range(n):
                E = [[ONE if (i, j) == (a_, b_) else ZERO for j in range(n)] for i in range(n)]
                cols.append(fn(E))
        for i in range(n):
            for j in range(n):
                eqs.append([cols[k][i][j] for k in range(n * n)])
    for G in gens:
        coeff_rows(lambda E, G=G: [[x - y for x, y in zip(r1, r2)]
                                   for r1, r2 in zip(mat_mul(E, G), mat_mul(G, E))])
    if corner is not None:
        P = corner
        coeff_rows(lambda E: [[x - y for x, y in zip(r1, r2)]
                              for r1, r2 in zip(E, mat_mul(mat_mul(P, E), P))])
    return n * n - rank(eqs)


P = [marker(x) for x in range(8)]
I2 = eye(2)
ok(all(not madd(P[x], P[7 - x])[i][j].iszero() == (i == j) for x in range(8) for i in range(2) for j in range(2)),
   "complementary markers sum to the identity")

# ---------------------------------------------------------------- 1. the domain question
AX = {"A": (0, 7), "B": (1, 6), "C": (2, 5), "D": (3, 4)}
digit = lambda i: 7 * (i + 1)                   # row i of a complementary slot writes 8i + (7 - i)
ok(all(8 * i + (7 - i) == digit(i) for i in range(8)), "digit 7(i+1)")
low = {}
for X, Y in itertools.product("ABCD", repeat=2):
    low[X + Y] = sorted(4096 + 64 * digit(i) + digit(k) for i in AX[X] for k in AX[Y]
                        if 4096 + 64 * digit(i) + digit(k) <= 5040)
ok(low["AA"] == [4551, 4600] and low["BC"] == [5013, 5034] and low["BA"] == [4999] and low["BB"] == [5006],
   "out-of-domain addresses of the four axis orders")
F_dom = [kron(P[0], I2), kron(P[1], I2), kron(P[1], P[0]), kron(P[1], P[1])]
ok(commutant_dim(F_dom, 4) == 1, "the four out-of-domain projections have scalar commutant")
ok(commutant_dim(F_dom[:2], 4) == 4, "the first two alone leave I x M_2")

# ---------------------------------------------------------------- 2. 85 frames
ok(21 * 93 * 511 == 997983 and Fr(997983, 2 ** 20) < Fr(952, 1000), "low branch A < 0.952")
ok(Fr(21 * 99 * 510, 2 ** 20) == Fr(530145, 2 ** 19) > Fr(1011, 1000), "high branch A > 1.011")
ok(Fr(60 * 511 ** 2, 8 ** 85) < Fr(1, 1000) and 64 < 510 <= 64 ** 2,
   "s = 510 gives j = 1 and an error below 0.001")
ok(1 + Fr(29, 64) == Fr(93, 64) and 1 + Fr(35, 64) == Fr(99, 64), "rows 0..3 give u < 93/64, rows 4..7 give u >= 99/64")

# ---------------------------------------------------------------- 3. threshold words
a = Fr(128, 63)
A_ = arb(128) / 63
L64 = arb(64).log()


def t_w(w):
    N = 64 ** len(w)
    u = 1 + sum(Fr(digit(x), 64 ** (k + 1)) for k, x in enumerate(w))
    return -(-a * N // (u - Fr(3, N))), u


ok([t_w((2,) * r)[0] for r in (1, 2, 3)] == [102, 6246, 399462], "frame counts 102, 6246, 399462")


def Tr(r, u):
    ua = arb(u.numerator) / u.denominator
    return A_ * arb(64) ** r / ua - ua.log() / L64


def threshold_ok(w):
    r, N = len(w), 64 ** len(w)
    t, uw = t_w(w)
    if not (N < 6 * t <= 64 * N and N < t < 2 * N):
        return False
    for x in itertools.product(range(8), repeat=r):
        pre = 1 + sum(Fr(digit(v), 64 ** (k + 1)) for k, v in enumerate(x))
        if x >= tuple(w):            # J = r + 1: t - T_r(u) >= 32/21 at the smallest u
            if not (t - Tr(r, pre) > arb(3) / 2):
                return False
        else:                         # J = r: T_r(u) - t > 15/42 at the largest u
            if not (Tr(r, pre + Fr(1, N)) - t > arb(1) / 3):
                return False
    return True


ok(all(threshold_ok((d,)) for d in range(8)) and all(threshold_ok(w) for w in itertools.product(range(8), repeat=2))
   and threshold_ok((2, 2, 2)), "every threshold word of length <= 2 (and (2,2,2)) is realized with margins")
ok(Fr(32, 21) - Fr(7, 6) == Fr(15, 42) and Fr(15, 42) > Fr(1, 3) > Fr(1, 200), "window margins 32/21 and 15/42")


def kw(w):
    w = list(w)
    while w and w[-1] == 0:
        w.pop()
    if not w:
        return 0, set(), set()
    S = {i for i in range(len(w) - 1) if 1 <= w[i] <= 6}
    if 2 <= w[-1] <= 6:
        S.add(len(w) - 1)
    E = set(range(len(w))) - S
    return len(S), S, E


ok(all(kw(w)[0] == sum(1 <= x <= 6 for x in w) - (1 if any(w) and [x for x in w if x][-1] == 1 else 0)
       for r in (1, 2, 3) for w in itertools.product(range(8), repeat=r)), "k(w) equals the book's count")


def upper_ok(w):
    """Stored positions S plus a {0,7} pre-measurement elsewhere decide x < w."""
    r = len(w)
    _, S, E = kw(w)
    for axes in itertools.product("ABCD", repeat=r):
        seen = {}
        for x in itertools.product(*[AX[c] for c in axes]):
            obs = tuple(x[i] if (i in S or (i in E and axes[i] == "A")) else None for i in range(r))
            ans = x < tuple(w)
            if seen.setdefault(obs, ans) != ans:
                return False
    return True


ok(all(upper_ok(w) for r in (1, 2, 3) for w in itertools.product(range(8), repeat=r)),
   "the explicit reader with k(w) stored qubits is correct for all words of length <= 3")


def F_proj(w, axes):
    r = len(w)
    M = None
    for x in itertools.product(*[AX[c] for c in axes]):
        if x < tuple(w):
            T = P[x[0]]
            for v in x[1:]:
                T = kron(T, P[v])
            M = T if M is None else madd(M, T)
    n = 2 ** r
    return M if M is not None else [[ZERO] * n for _ in range(n)]


def lower_ok(w):
    """On the subspace W of the note the compressed projections have scalar commutant."""
    r = len(w)
    k, S, E = kw(w)
    wt = list(w)
    while wt and wt[-1] == 0:
        wt.pop()
    ell = len(wt)
    loc = []
    for i in range(r):
        if i in S:
            loc.append(I2)
        elif i >= ell:
            loc.append(P[0])
        else:                          # frozen at the row that passes (or is the base case)
            loc.append(P[0] if w[i] in (0, 1) else P[7])
    Pi = loc[0]
    for L in loc[1:]:
        Pi = kron(Pi, L)
    gens = [mat_mul(mat_mul(Pi, F_proj(w, axes)), Pi) for axes in itertools.product("ABCD", repeat=r)]
    return commutant_dim(gens, 2 ** r, corner=Pi) == 1


ok(all(lower_ok(w) for w in itertools.product(range(8), repeat=2)), "lower bound 2^k(w) for all 64 words of length 2")
ok(all(lower_ok((d,)) for d in range(1, 8)), "lower bound for the nonzero words of length 1")

# ---------------------------------------------------------------- 4. classical reader with abstention
def num(Pk):
    return [[complex(float(v.a + v.b * math.sqrt(3)), float(v.c + v.d * math.sqrt(3))) for v in row] for row in Pk]


def tr2(X, Y):
    return sum(X[i][j] * Y[j][i] for i in range(2) for j in range(2))


Pn = [num(P[x]) for x in range(8)]
ok(abs(tr2(Pn[0], Pn[2]) - 2 / 3) < 1e-12 and abs(tr2(Pn[1], Pn[2]) - 1 / 3) < 1e-12
   and abs(tr2(Pn[2], Pn[5])) < 1e-12 and abs(tr2(Pn[0], Pn[7])) < 1e-12 and abs(tr2(Pn[1], Pn[6])) < 1e-12,
   "overlaps 2/3, 1/3 and the orthogonal pairs")


def charac_ok(r):
    for axes in itertools.product("ABCD", repeat=r):
        k = next((i for i, c in enumerate(axes) if c != "C"), None)
        for x in itertools.product(*[AX[c] for c in axes]):
            pred = (k is not None and axes[k] in "AB" and x[:k] == (2,) * k and x[k] == AX[axes[k]][0])
            if pred != (x < (2,) * r):
                return False
    return True


ok(all(charac_ok(r) for r in (1, 2, 3, 4)), "J = r exactly when the first non-C axis is A or B with rows 2..2,a")
s = [0.0]
for n in range(10 ** 4):
    s.append(1 + s[-1] / 2 + math.sqrt(s[-1] ** 2 / 4 + 2 / 3))


def norm_S(r):
    """Spectral norm of S_r = sum_{k,a} P_2^(k-1) x P_a x I by power iteration."""
    def kr(A, B):
        n, m = len(A), len(B)
        return [[A[i // m][j // m] * B[i % m][j % m] for j in range(n * m)] for i in range(n * m)]
    I = [[1, 0], [0, 1]]
    tot = None
    for k in range(1, r + 1):
        for aa in (0, 1):
            T = [[1]]
            for i in range(1, r + 1):
                T = kr(T, Pn[2] if i < k else (Pn[aa] if i == k else I))
            tot = T if tot is None else [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(tot, T)]
    n = len(tot)
    v = [1.0 + 0.1 * i for i in range(n)]
    lam = 0
    for _ in range(3000):
        wv = [sum(tot[i][j] * v[j] for j in range(n)) for i in range(n)]
        lam = math.sqrt(sum(abs(c) ** 2 for c in wv)) / math.sqrt(sum(abs(c) ** 2 for c in v))
        nrm = math.sqrt(sum(abs(c) ** 2 for c in wv))
        v = [c / nrm for c in wv]
    return lam


ok(all(abs(norm_S(r) - s[r]) < 1e-9 for r in (1, 2, 3, 4)), "||S_r|| = s_r for r <= 4")
ok(all(r / (s[r] + 3) <= 1 for r in range(1, 10 ** 4)) and 10 ** 4 / (s[10 ** 4] + 3) > 0.99,
   "the lower bound 1/(s_r+3) times r stays below 1 and exceeds 0.99 at r = 10^4")
ok(all(s[n] >= n and s[n + 1] - s[n] - 1 <= 2 / (3 * s[n]) + 1e-9 for n in range(1, 10 ** 4)),
   "s_n >= n and the increment bound")

# ---------------------------------------------------------------- 5. independent copies
def sensitive(d, tail_can_be_less):
    out = set()
    for c, (lo_, hi_) in AX.items():
        def res(v):
            if v < d:
                return 0
            if v > d:
                return 2
            return 0 if tail_can_be_less else 2
        if res(lo_) != res(hi_):
            out.add(c)
    return out


ok(sensitive(2, True) == {"A", "B", "C"} and sensitive(2, False) == {"A", "B"}, "sensitive axes: 3 inside, 2 at the end")


def m_formula(w, i):
    d = w[i]
    b = sum(1 for aa in range(4) if aa < d <= 7 - aa)
    return b + (1 if d <= 3 and any(w[i + 1:]) else 0)


ok([m_formula((2, 2, 2), i) for i in range(3)] == [3, 3, 2], "copies (3,3,2) for (2,2,2)")


def gram_det(rows):
    vs = []
    for x in rows:
        Pm = Pn[x]
        if abs(Pm[0][0]) > 1e-9:
            v = [math.sqrt(Pm[0][0].real), Pm[1][0] / math.sqrt(Pm[0][0].real)]
        else:
            v = [0, 1]
        vs.append([v[0] * v[0], v[0] * v[1], v[1] * v[1]])
    G = [[sum(complex(p).conjugate() * q for p, q in zip(vi, vj)) for vj in vs] for vi in vs]
    return abs(G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
               + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]))


ok(gram_det((0, 1, 2)) > 0.01, "squares of the markers of rows 0, 1, 2 are linearly independent")
ok(len({tuple(map(lambda z: round(z.real, 9) + 1j * round(z.imag, 9), sum(Pn[x], []))) for x in (0, 7, 1, 6, 2, 5)}) == 6,
   "the six markers of rows 0, 7, 1, 6, 2, 5 are distinct points")


def copies_reader_ok():
    """(3,1): first position pre-measured along A, B, C; second position stored."""
    for axes in itertools.product("ABCD", repeat=2):
        seen = {}
        for x in itertools.product(*[AX[c] for c in axes]):
            obs = (x[0] if axes[0] in "ABC" else None, x[1])
            if seen.setdefault(obs, x < (2, 2)) != (x < (2, 2)):
                return False
    return True


ok(copies_reader_ok(), "copies (3,1) with one stored qubit decide the 6246-frame question")
print("PASS %d checks" % checks)
