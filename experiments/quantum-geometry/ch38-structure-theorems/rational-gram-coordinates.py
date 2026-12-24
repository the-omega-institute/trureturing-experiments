#!/usr/bin/env python3
"""Finite checks for the note rational-gram-coordinates.md.

The least n with G = X X^T, X rational with n columns, is r + e(G) for a rational
positive semidefinite G of rank r, with e(G) in {0, 1, 2, 3} given by Theorem A.
The formula is compared with two computations that do not use its case analysis:
an explicit rational X with r + e columns (upper bound), and for every n < r + e a
prime p at which no p-adic form of dimension n - r completes q_G to I_n, found by
running through all square classes (lower bound).

Parts: 1 Hilbert symbols; 2 Theorem A; 3 dilation dimension (Section 38.12.6);
4 unit simplex (Section 32.5.3); 5 odd-prime matrix, cospectral pair, triple;
6 window shares (Section 38.12.4); 7 payload table (Appendix J.7); 8 Theorem D.
Standard library only, exact rational arithmetic, no input, fixed seeds. Run
    python3 experiments/quantum-geometry/ch38-structure-theorems/rational-gram-coordinates.py
"""
import random
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod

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

# ---------------------------------------------------------------- arithmetic
def factor(n):
    n, fs, p = abs(n), {}, 2
    while p * p <= n:
        while n % p == 0:
            fs[p] = fs.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs

@lru_cache(maxsize=None)
def sqfree(x):
    """Signed squarefree integer in the square class of the nonzero rational x."""
    x = F(x)
    r = 1
    for p, k in factor(x.numerator * x.denominator).items():
        if k % 2:
            r *= p
    return r if x > 0 else -r

def vp(n, p):
    n, k = abs(n), 0
    while n % p == 0:
        n //= p
        k += 1
    return k

def legendre(u, p):
    u %= p
    return 0 if u == 0 else (1 if pow(u, (p - 1) // 2, p) == 1 else -1)

@lru_cache(maxsize=None)
def hilbert(a, b, p):
    """Hilbert symbol (a, b)_p of nonzero rationals; p a prime or 'inf'."""
    a, b = sqfree(a), sqfree(b)
    if p == 'inf':
        return -1 if (a < 0 and b < 0) else 1
    al, be = vp(a, p), vp(b, p)
    u, v = a // p ** al, b // p ** be
    if p != 2:
        sign = -1 if (al * be * ((p - 1) // 2)) % 2 else 1
        return sign * legendre(u, p) ** be * legendre(v, p) ** al
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    return -1 if (eps(u) * eps(v) + al * om(v) + be * om(u)) % 2 else 1

def is_square_Q(x):
    x = F(x)
    if x < 0:
        return False
    return isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator

@lru_cache(maxsize=None)
def is_square_Qp(x, p):
    s = sqfree(x)
    if p == 'inf':
        return s > 0
    if vp(s, p) % 2:
        return False
    return s % 8 == 1 if p == 2 else legendre(s, p) == 1

def three_squares(x):
    """x > 0 is a sum of three rational squares iff x.num * x.den is not 4^a (8b + 7)."""
    m = F(x).numerator * F(x).denominator
    while m % 4 == 0:
        m //= 4
    return m % 8 != 7

def two_sq_int(m):
    return all(k % 2 == 0 for p, k in factor(m).items() if p % 4 == 3)

def class_reps(p):
    if p == 2:
        return [1, 3, 5, 7, 2, 6, 10, 14]
    n0 = next(n for n in range(2, p) if legendre(n, p) == -1)
    return [1, n0, p, n0 * p]

# ---------------------------------------------------------- 1. Hilbert symbols
def hilbert_search(a, b, p):
    """1 iff z^2 = a x^2 + b y^2 has a primitive solution modulo p^k, k = 3 for odd
    p and 5 for p = 2.  For squarefree a, b this decides solubility in Q_p (Hensel)."""
    pk = p ** (3 if p != 2 else 5)
    squares = set((z * z) % pk for z in range(pk))
    if any((a + b * y * y) % pk in squares for y in range(pk)):
        return 1
    if any((a * x * x + b) % pk in squares for x in range(0, pk, p)):
        return 1
    return -1

def part_hilbert():
    pairs, bad = 0, 0
    sf = [n for n in range(-15, 16) if n and sqfree(n) == n]
    for p in (2, 3, 5, 7, 11):
        vals = sf if p < 7 else class_reps(p) + [-x for x in class_reps(p)]
        for a, b in product(vals, repeat=2):
            pairs += 1
            bad += hilbert_search(a, b, p) != hilbert(a, b, p)
    check("Hilbert symbol formula equals a Hensel search, %d pairs, p <= 11" % pairs, bad, 0)
    bad = 0
    for p in (2, 3, 5, 7, 11, 13):
        for x in range(-40, 41):
            if x:
                bad += all(hilbert(x, y, p) == 1 for y in class_reps(p)) != is_square_Qp(x, p)
    check("x is a p-adic square iff (x, y)_p = 1 for all y, |x| <= 40, p <= 13", bad, 0)
    bad = 0
    sf2 = [n for n in range(-60, 61) if n and sqfree(n) == n]
    for a in sf2:
        for b in sf2:
            places = set(factor(a)) | set(factor(b)) | {2, 'inf'}
            bad += prod(hilbert(a, b, p) for p in places) != 1
    check("product formula for squarefree a, b with |a|, |b| <= 60", bad, 0)

# -------------------------------------------------- invariants and Theorem A
def ldl_psd(G):
    """Positive pivots a_k and vectors l_k with G = sum a_k l_k l_k^T."""
    N = len(G)
    M = [[F(x) for x in row] for row in G]
    assert all(M[i][j] == M[j][i] for i in range(N) for j in range(N))
    piv, vecs = [], []
    while True:
        i0 = next((i for i in range(N) if M[i][i] != 0), None)
        if i0 is None:
            assert all(x == 0 for row in M for x in row), "not positive semidefinite"
            return piv, vecs
        a = M[i0][i0]
        assert a > 0, "not positive semidefinite"
        l = [M[k][i0] / a for k in range(N)]
        M = [[M[i][j] - a * l[i] * l[j] for j in range(N)] for i in range(N)]
        piv.append(a)
        vecs.append(l)

def primes_for(diag):
    S = {2}
    for a in diag:
        S |= set(factor(F(a).numerator)) | set(factor(F(a).denominator))
    return sorted(S)

def disc(diag):
    return prod(diag, start=F(1))

def hasse(diag, p):
    n = len(diag)
    return prod(hilbert(diag[i], diag[j], p) for i in range(n) for j in range(i + 1, n))

def eta_of(diag):
    d = disc(diag)
    return {p: hasse(diag, p) * hilbert(d, -1, p) for p in primes_for(diag)}, d

def e_formula(diag):
    """Theorem A in the form with c_p and (d, -1)_p."""
    d = disc(diag)
    S = primes_for(diag)
    c = {p: hasse(diag, p) for p in S}
    if is_square_Q(d) and all(c[p] == 1 for p in S):
        return 0
    if all(c[p] == hilbert(d, -1, p) for p in S):
        return 1
    if all(c[p] * hilbert(d, -1, p) == 1 for p in S if is_square_Qp(-d, p)):
        return 2
    return 3

def e_from_eta(d, eta):
    """Theorem A in the form with T = {p : eta_p = -1}."""
    T = [p for p, s in eta.items() if s == -1]
    if not T:
        return 0 if is_square_Q(d) else 1
    return 3 if any(is_square_Qp(-d, p) for p in T) else 2

def locally_embeds(diag, n, p):
    """Is there a p-adic form q' of dimension n - r with q + q' = I_n over Q_p?"""
    m = n - len(diag)
    if m < 0:
        return False
    h0, d0 = hasse(diag, p), disc(diag)
    for tl in product(class_reps(p), repeat=m):
        tl = list(tl)
        h = h0 * hasse(tl, p) * hilbert(d0, disc(tl), p) if m else h0
        if h == 1 and is_square_Qp(d0 * disc(tl), p):
            return True
    return False

# ------------------------------------------------- explicit rational factors
def dot(u, v):
    return sum(x * y for x, y in zip(u, v))

def primitive(v):
    w = [int(x * lcm(*[y.denominator for y in v])) for x in v]
    return [F(x // gcd(*w)) for x in w]

def lll(basis, delta=F(3, 4)):
    """Exact LLL reduction of independent integer vectors for the dot product."""
    b = [list(v) for v in basis]
    k = len(b)
    if k <= 1:
        return b
    def gso(b):
        bs, mu = [], [[F(0)] * len(b) for _ in b]
        for i in range(len(b)):
            v = [F(x) for x in b[i]]
            for j in range(i):
                mu[i][j] = dot(b[i], bs[j]) / dot(bs[j], bs[j])
                v = [x - mu[i][j] * y for x, y in zip(v, bs[j])]
            bs.append(v)
        return bs, mu
    bs, mu = gso(b)
    i = 1
    while i < k:
        for j in range(i - 1, -1, -1):
            q = round(mu[i][j])
            if q:
                b[i] = [x - q * y for x, y in zip(b[i], b[j])]
                bs, mu = gso(b)
        if dot(bs[i], bs[i]) >= (delta - mu[i][i - 1] ** 2) * dot(bs[i - 1], bs[i - 1]):
            i += 1
        else:
            b[i], b[i - 1] = b[i - 1], b[i]
            bs, mu = gso(b)
            i = max(i - 1, 1)
    return b

def kernel_of_form(g):
    """Integer basis of {x in Z^k : sum g_i x_i = 0} for a nonzero integer vector g."""
    k = len(g)
    U = [[1 if i == j else 0 for j in range(k)] for i in range(k)]
    g = list(g)
    while sum(1 for x in g if x) > 1 or g[0] == 0:
        i0 = min((i for i in range(k) if g[i]), key=lambda i: abs(g[i]))
        if i0:
            g[0], g[i0] = g[i0], g[0]
            for row in U:
                row[0], row[i0] = row[i0], row[0]
        for j in range(1, k):
            if g[j]:
                q = g[j] // g[0]
                g[j] -= q * g[0]
                for row in U:
                    row[j] -= q * row[0]
    return [[U[i][j] for i in range(k)] for j in range(1, k)]

def floor_q(x):
    return x.numerator // x.denominator

def vector_of_norm(M, m, node_limit):
    """Integer x != 0 with x^T M x = m (M integer positive definite), by an exact
    Fincke-Pohst enumeration; None if none is found within the node limit."""
    k = len(M)
    q = [[F(M[i][j]) for j in range(k)] for i in range(k)]
    for i in range(k):
        for j in range(i + 1, k):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for l in range(i + 1, k):
            for j in range(l, k):
                q[l][j] -= q[l][i] * q[i][j]
    x = [0] * k
    nodes = [0]

    def rec(i, T):
        nodes[0] += 1
        if nodes[0] > node_limit:
            return False
        c = -sum(q[i][j] * x[j] for j in range(i + 1, k))
        bound = T / q[i][i]
        if i == 0:
            if not is_square_Q(bound):
                return False
            rt = F(isqrt(bound.numerator), isqrt(bound.denominator))
            for cand in (c + rt, c - rt):
                if cand.denominator == 1:
                    x[0] = int(cand)
                    if any(x):
                        return True
            return False
        s = isqrt(floor_q(bound)) + 1
        for xi in range(floor_q(c) - s, floor_q(c) + s + 2):
            dlt = (xi - c) ** 2
            if dlt > bound:
                continue
            x[i] = xi
            if rec(i - 1, T - q[i][i] * dlt):
                return True
            if nodes[0] > node_limit:
                return False
        x[i] = 0
        return False

    return list(x) if rec(k - 1, F(m)) else None

def find_norm_vector(basis, a, limit):
    """y in the rational span of an integer basis with y.y = a, searched among
    lattice vectors of norm sigma j^2 in the span of the first five basis vectors."""
    k, t = len(basis), min(len(basis), 5)
    Gm = [[dot(basis[i], basis[j]) for j in range(t)] for i in range(t)]
    cont = 0
    for row in Gm:
        for v in row:
            cont = gcd(cont, int(v))
    Mp = [[v // cont for v in row] for row in Gm]
    a = F(a)
    sigma = sqfree(a / cont)
    rho2 = a / (cont * sigma)
    rho = F(isqrt(rho2.numerator), isqrt(rho2.denominator))
    for j in range(1, 80):
        c = vector_of_norm(Mp, sigma * j * j, limit)
        if c is not None:
            w = [sum(c[i] * basis[i][jj] for i in range(t)) for jj in range(len(basis[0]))]
            y = [F(xx) * rho / j for xx in w]
            return y, list(c) + [0] * (k - t)
    return None, None

def realize_diag(diag, n, limit=300000):
    """Pairwise orthogonal y_k in Q^n with y_k.y_k = diag[k], chosen greedily; the
    complement is kept as an LLL-reduced integer lattice.  By Witt's theorem every
    choice extends when an embedding exists."""
    basis = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    ys = []
    for a in diag:
        if not basis:
            return None
        basis = lll(basis)
        y, c = find_norm_vector(basis, a, limit)
        if y is None:
            return None
        ys.append(y)
        w = [sum(c[i] * basis[i][j] for i in range(len(basis))) for j in range(n)]
        ker = kernel_of_form([dot(b, w) for b in basis])
        basis = [[sum(x[i] * basis[i][j] for i in range(len(basis))) for j in range(n)] for x in ker]
    return ys

def nice_diag(G):
    """A G-orthogonal family chosen among short combinations so that the pivots have
    small squarefree parts.  Returns (pivots, l-vectors) with G = sum a_k l_k l_k^T."""
    N = len(G)
    Gf = [[F(x) for x in row] for row in G]
    Bf = lambda u, v: sum(u[i] * Gf[i][j] * v[j] for i in range(N) for j in range(N) if u[i] and v[j])
    C = [[F(1) if i == j else F(0) for j in range(N)] for i in range(N)]
    piv, ls = [], []
    while True:
        k = len(C)
        cands = [{i: s} for i in range(k) for s in (1, 2)]
        cands += [{i: s, j: t} for i in range(k) for j in range(i + 1, k)
                  for s, t in product((1, -1, 2, -2), repeat=2) if abs(s) + abs(t) < 4]
        best = None
        for cd in cands:
            u = [sum(cf * C[i][x] for i, cf in cd.items()) for x in range(N)]
            val = Bf(u, u)
            if val > 0:
                score = (abs(sqfree(val)), val.numerator + val.denominator)
                if best is None or score < best[0]:
                    best = (score, u, val)
        if best is None:
            return piv, ls
        _, u, a = best
        piv.append(a)
        ls.append([sum(Gf[i][j] * u[j] for j in range(N)) / a for i in range(N)])
        indep = []
        for c in C:
            v = [c[x] - Bf(c, u) / a * u[x] for x in range(N)]
            for (pi, b) in indep:
                if v[pi] != 0:
                    f = v[pi] / b[pi]
                    v = [x - f * y for x, y in zip(v, b)]
            nz = next((i for i, x in enumerate(v) if x != 0), None)
            if nz is not None:
                indep.append((nz, v))
        C = [primitive(v) for _, v in indep]

def gram_factor(G, n):
    """Explicit X in Q^{N x n} with X X^T = G, or None."""
    piv, vecs = nice_diag(G)
    ys = realize_diag(piv, n)
    if ys is None:
        return None
    return [[sum(vecs[k][i] * ys[k][j] for k in range(len(piv))) for j in range(n)]
            for i in range(len(G))]

def is_gram_factor(X, G):
    return all(dot(X[i], X[j]) == F(G[i][j]) for i in range(len(G)) for j in range(len(G)))

def verify(G, witness=True):
    """(g by the formula, list of problems).  Problems: the two forms of Theorem A
    disagree; no explicit factor with g columns; a local obstruction at n = g; no
    local certificate for some n < g."""
    piv, _ = ldl_psd(G)
    r = len(piv)
    if r == 0:
        return 0, []
    e = e_formula(piv)
    eta, d = eta_of(piv)
    probs = []
    if e != e_from_eta(d, eta):
        probs.append("two forms of Theorem A")
    g = r + e
    if witness:
        X = gram_factor(G, g)
        if X is None or not is_gram_factor(X, G):
            probs.append("no factor with %d columns" % g)
    S = primes_for(piv)
    if not all(locally_embeds(piv, g, p) for p in S):
        probs.append("local obstruction at n = g")
    for n in range(r, g):
        if all(locally_embeds(piv, n, p) for p in S):
            probs.append("no certificate for n = %d" % n)
    return g, probs

def diagm(entries):
    n = len(entries)
    return [[F(entries[i]) if i == j else F(0) for j in range(n)] for i in range(n)]

# ----------------------------------------------------------------- 2. Theorem A
def part_theorem_a():
    got, probs = [], []
    for r in range(1, 7):
        for c in (1, 2, 3, 7):
            g, pr = verify(diagm([1] * (r - 1) + [c]))
            got.append(g - r)
            probs += pr
    check("I_{r-1} + <c>, c = 1, 2, 3, 7, ranks 1..6: e = 0, 1, 2, 3 in each rank",
          got, [0, 1, 2, 3] * 6)
    check("  ... with explicit factors and local certificates", probs, [])
    rng = random.Random(20261224)
    hist, zero, probs = [0, 0, 0, 0], 0, []
    for trial in range(120):
        N, cols = rng.randint(1, 4), rng.randint(1, 5)
        Y = [[rng.randint(-2, 2) for _ in range(cols)] for _ in range(N)]
        lam = F(rng.choice([1, 2, 3, 5, 6, 7, 10, 11, 14, 15]), rng.choice([1, 1, 2, 3, 4, 7, 8]))
        G = [[lam * sum(Y[i][k] * Y[j][k] for k in range(cols)) for j in range(N)] for i in range(N)]
        piv, _ = ldl_psd(G)
        zero += not piv
        if piv:
            g, pr = verify(G)
            hist[g - len(piv)] += 1
            probs += ["random %d: %s" % (trial, x) for x in pr]
    check("120 seeded random Gram matrices: formula, factor and certificates agree", probs, [])
    check("random Gram matrices: counts of e = 0, 1, 2, 3 and of G = 0", hist + [zero], [15, 38, 48, 16, 3])

# ------------------------------------------------- 3. dilation dimension (38.12.6)
def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]

def mat_T(A):
    return [list(r) for r in zip(*A)]

def eye(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]

def mat_inv(A):
    n = len(A)
    M = [[F(x) for x in row] + eye(n)[i] for i, row in enumerate(A)]
    for c in range(n):
        pr = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[pr] = M[pr], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]

def col_basis(A):
    """Orthogonal rational basis of the column space."""
    cols = []
    for j in range(len(A[0])):
        w = [A[i][j] for i in range(len(A))]
        for b in cols:
            co = dot(w, b) / dot(b, b)
            w = [x - co * y for x, y in zip(w, b)]
        if any(w):
            cols.append(w)
    return cols

def pinv_sym(A):
    """Moore-Penrose inverse of a rational symmetric matrix."""
    n = len(A)
    cols = col_basis(A)
    Q = [[eye(n)[i][j] - sum(b[i] * b[j] / dot(b, b) for b in cols) for j in range(n)] for i in range(n)]
    Minv = mat_inv([[A[i][j] + Q[i][j] for j in range(n)] for i in range(n)])
    return [[Minv[i][j] - Q[i][j] for j in range(n)] for i in range(n)]

def dilation(A):
    """(n_Q(A) by the formula, problems): verifies g(A(I-A)), builds the projection
    R = [[A, B], [B^T, B^T A^+ B]] and checks R = R^T = R^2, and compares the
    invariants of A(I-A) with those of (A|_V)^{-1} - I on V = ran A(I-A)."""
    m = len(A)
    D = mat_mul(A, [[eye(m)[i][j] - A[i][j] for j in range(m)] for i in range(m)])
    n, probs = verify(D)
    if n == 0:
        return 0, probs
    B = gram_factor(D, n)
    BT = mat_T(B)
    C = mat_mul(mat_mul(BT, pinv_sym(A)), B)
    R = [A[i] + B[i] for i in range(m)] + [BT[j] + C[j] for j in range(n)]
    if R != mat_T(R) or mat_mul(R, R) != R:
        probs.append("R is not a symmetric idempotent")
    V = col_basis(D)
    r = len(V)
    Mv = [[dot(V[i], [sum(A[a][b] * V[j][b] for b in range(m)) for a in range(m)]) / dot(V[i], V[i])
           for j in range(r)] for i in range(r)]
    Mi = mat_inv(Mv)
    Ainv = [[sum(Mi[k][j] * V[k][a] for k in range(r)) for a in range(m)] for j in range(r)]
    H = [[dot(V[i], Ainv[j]) - dot(V[i], V[j]) for j in range(r)] for i in range(r)]
    pH, _ = ldl_psd(H)
    pD, _ = ldl_psd(D)
    S = sorted(set(primes_for(pH)) | set(primes_for(pD)))
    if len(pH) != r or not is_square_Q(disc(pH) / disc(pD)) or any(hasse(pH, p) != hasse(pD, p) for p in S):
        probs.append("A(I-A) and (A|V)^-1 - I not isometric")
    return n, probs

def part_dilation():
    probs = []
    families = [("n_Q((1/8) I_m) for m = 1..9 is 4 ceil(m/4)", [(0, m) for m in range(1, 10)]),
                ("n_Q(diag(1/2 x a, 1/8)) for a = 0..4 is a + 4", [(a, 1) for a in range(5)]),
                ("n_Q(diag(1/2 x a, 1/8 x m)) = a + 4 ceil(m/4) for a <= 2, m <= 5",
                 [(a, m) for a in range(3) for m in range(1, 6)])]
    for label, cases in families:
        got = []
        for a, m in cases:
            n, pr = dilation(diagm([F(1, 2)] * a + [F(1, 8)] * m))
            got.append(n)
            probs += pr
        check(label, got, [a - 4 * (-m // 4) for a, m in cases])
    rng = random.Random(7)
    rotated = 0
    for trial in range(8):
        v = [F(rng.randint(-3, 3), rng.randint(1, 3)) for _ in range(3)]
        Sk = [[F(0), v[0], v[1]], [-v[0], F(0), v[2]], [-v[1], -v[2], F(0)]]
        U = mat_mul([[eye(3)[i][j] - Sk[i][j] for j in range(3)] for i in range(3)],
                    mat_inv([[eye(3)[i][j] + Sk[i][j] for j in range(3)] for i in range(3)]))
        if mat_mul(U, mat_T(U)) != eye(3):
            probs.append("Cayley transform not orthogonal")
        lam = [rng.choice([F(0), F(1), F(1, 8), F(1, 4), F(1, 2), F(2, 3), F(3, 7), F(5, 9)]) for _ in range(3)]
        n, pr = dilation(mat_mul(mat_mul(U, diagm(lam)), mat_T(U)))
        probs += pr
        rotated += n > 0
    check("projections R built and checked; A(I-A) congruent to (A|V)^-1 - I (incl. %d rotated A)" % rotated,
          probs, [])
    P = [[F(1, 2), F(1, 2)], [F(1, 2), F(1, 2)]]
    n, pr = dilation(P)
    check("A already a projection: A(I-A) = 0, R = A, n_Q(A) = 0", (n, pr, mat_mul(P, P) == P), (0, [], True))
    L = [[2, -1, -1, -1], [1, 2, -1, 1], [1, 1, 2, -1], [1, -1, 1, 2]]
    check("quaternion matrix L of left multiplication by 2+i+j+k has L L^T = 7 I_4",
          mat_mul(L, mat_T(L)), [[7 if i == j else 0 for j in range(4)] for i in range(4)])
    ok = []
    for j in (1, 2, 3, 4):
        B = [[F(x, 8) for x in L[i]] for i in range(j)]
        ok.append(is_gram_factor(B, diagm([F(7, 64)] * j)))
    check("the first j rows of L/8 are a factor of (7/64) I_j in 4 coordinates, j = 1..4", ok, [True] * 4)
    sums = sorted({(x * x + y * y + z * z) % 8 for x in range(8) for y in range(8) for z in range(8)})
    check("residues of three squares mod 8 (7 is missing)", sums, [0, 1, 2, 3, 4, 5, 6])
    mods4 = [(x, y, z) for x in range(4) for y in range(4) for z in range(4)
             if (x * x + y * y + z * z) % 4 == 0 and (x % 2 or y % 2 or z % 2)]
    check("three squares divisible by 4 force three even integers", mods4, [])

# ------------------------------------------------------ 4. unit simplex (32.5.3)
def simplex_table(d):
    """The table of Section 32.5.3."""
    if d % 4 == 0:
        return 0 if isqrt(d + 1) ** 2 == d + 1 else 1
    if d % 4 == 1:
        if isqrt(d) ** 2 == d:
            return 0
        return (1 if two_sq_int(d) else 2) if two_sq_int(d + 1) else 3
    return 2 if d % 4 == 2 else 1

def simplex_eta_closed(d):
    """eta_p of a (1^perp) with a = (d+1)/d, from the proof of Corollary C3."""
    a = F(d + 1, d)
    out = {}
    for p in sorted(set(factor(d)) | set(factor(d + 1)) | {2}):
        c = hilbert(d + 1, -1, p) * hilbert(a, -1, p) ** ((d * (d - 1) // 2) % 2) \
            * hilbert(a, d + 1, p) ** ((d - 1) % 2)
        out[p] = c * hilbert(a ** d * (d + 1), -1, p)
    return out

def part_simplex():
    got, want, probs, closed = [], [], [], 0
    for d in range(1, 41):
        G = [[F(1) if i == j else F(-1, d) for j in range(d + 1)] for i in range(d + 1)]
        piv, _ = ldl_psd(G)
        e = e_formula(piv)
        got.append(e)
        want.append(simplex_table(d))
        eta, _ = eta_of(piv)
        ce = simplex_eta_closed(d)
        closed += any(eta.get(p, 1) != ce.get(p, 1) for p in set(eta) | set(ce))
        g, pr = verify(G, witness=d <= 9)
        probs += ["d=%d: %s" % (d, x) for x in pr]
    check("unit regular d-simplex, d = 1..40: formula equals the table of Section 32.5.3", got, want)
    check("  ... closed formula for eta_p, d = 1..40 (mismatches)", closed, 0)
    check("  ... certificates for every d, explicit factors for d <= 9", probs, [])
    check("  ... e = 0 exactly at d", [d for d in range(1, 41) if got[d - 1] == 0], [1, 8, 9, 24, 25])

# --------------------------------------- 5. odd-prime matrix, cospectral pair
def paired(t):
    t = F(t)
    return [[1, t, t, 2 * t], [t, 1, 2 * t, t], [t, 2 * t, 1, t], [2 * t, t, t, 1]]

def triangle(t):
    t = F(t)
    return [[1, 0, 0, 0], [0, 1, 2 * t, 2 * t], [0, 2 * t, 1, 2 * t], [0, 2 * t, 2 * t, 1]]

def conic_points(A, B, C, u0, v0, slopes):
    """Rational points of A u^2 + B v^2 = C on lines through (u0, v0)."""
    pts = [(F(u0), F(v0))]
    for k in slopes:
        s = -(2 * A * u0 + 2 * B * k * v0) / (A + B * k * k)
        pts.append((u0 + s, v0 + k * s))
    assert all(A * u * u + B * v * v == C for u, v in pts)
    return pts

def part_named():
    up = [F(-1, 3), F(-1, 2), F(-1, 2), F(1, 6), F(1, 6), F(1, 4)]
    G = [[F(1)] * 4 for _ in range(4)]
    k = 0
    for i in range(4):
        for j in range(i + 1, 4):
            G[i][j] = G[j][i] = up[k]
            k += 1
    check("odd-prime matrix of Section 32.5.3 needs exactly 7 coordinates", verify(G), (7, []))
    table = [(F(1, 16), (7, 6)), (F(1, 6), (5, 7)), (F(-1, 5), (7, 5)), (F(-6, 25), (4, 4)),
             (F(-3, 16), (6, 6)), (F(-1, 4), (5, 5)), (F(1, 2), (4, 2)), (F(0), (4, 4))]
    for t, want in table:
        gp, pp = verify(paired(t))
        gt, pt = verify(triangle(t))
        check("cospectral pair at t = %s needs (%d, %d) coordinates" % ((t,) + want),
              (gp, gt, pp + pt), want + ([],))
    slopes = [F(0), F(1), F(-1), F(1, 2), F(2), F(-3, 2)]
    families = [((5, 7, 3, F(1, 2), F(1, 2)), lambda u: (5 * u * u - 1) / 4, (7, 6)),
                ((5, 4, 9, F(1), F(1)), lambda u: (5 * u * u / 3 - 1) / 4, (5, 7)),
                ((1, 14, 15, F(1), F(1)), lambda u: (u * u / 5 - 1) / 4, (7, 5))]
    for conic, tmap, want in families:
        got, probs = [], []
        for u, v in conic_points(*conic, slopes):
            if u == 0:
                continue
            gp, pp = verify(paired(tmap(u)))
            gt, pt = verify(triangle(tmap(u)))
            got.append((gp, gt))
            probs += pp + pt
        check("7 points on the conic %du^2+%dv^2=%d give (%d, %d)" % (conic[:3] + want),
              (got, probs), ([want] * len(got), []))
    ts = sorted({F(a, b) for b in range(1, 41) for a in range(-b, b) if F(-1, 4) < F(a, b) < F(1, 2)})
    bad = 0
    for t in ts:
        al, be = 1 + 4 * t, 2 * (1 - 2 * t)
        S = primes_for([al, be, 3])
        etaP = {q: hilbert(al * be, -1, q) for q in S}
        etaT = {q: hilbert(3, -1, q) * hilbert(al * be, -3, q) for q in S}
        pP, _ = ldl_psd(paired(t))
        pT, _ = ldl_psd(triangle(t))
        eP, dP = eta_of(pP)
        eT, dT = eta_of(pT)
        bad += not (is_square_Q(dP / al) and is_square_Q(dT / al))
        bad += any(eP.get(q, 1) != etaP.get(q, 1) for q in set(eP) | set(etaP))
        bad += any(eT.get(q, 1) != etaT.get(q, 1) for q in set(eT) | set(etaT))
    check("closed invariants of the cospectral pair at %d rational t in (-1/4, 1/2)" % len(ts), bad, 0)
    check("triple (0, 0, 3/4) needs exactly 6 coordinates",
          verify([[1, 0, 0], [0, 1, F(3, 4)], [0, F(3, 4), 1]]), (6, []))

# --------------------------------------------------- 6. window shares (38.12.4)
def window_book(D, psi, kappa):
    """The list printed in Section 38.12.4, for 0 < kappa < 1."""
    N = dot(psi, psi)
    c = kappa * (1 - kappa)
    if D == 2:
        return is_square_Q(c)
    if D == 3:
        z0 = next(v for v in ([psi[1], -psi[0], 0], [psi[2], 0, -psi[0]], [0, psi[2], -psi[1]]) if any(v))
        s = dot(z0, z0)
        return all(hilbert(c * s, -N, p) == 1 for p in primes_for([c * s, N]) + ['inf'])
    if D == 4:
        return three_squares(c)
    return True

def part_windows():
    psis = {2: [[1, 0], [1, 1], [1, 2], [3, 4]],
            3: [[1, 0, 0], [1, 1, 0], [1, 1, 1], [1, 2, 2], [1, 1, 3]],
            4: [[1, 0, 0, 0], [1, 1, 1, 0], [1, 2, 3, 4]],
            5: [[1, 0, 0, 0, 0], [1, 1, 1, 1, 3]]}
    kappas = sorted({F(a, b) for b in range(2, 17) for a in range(1, b)})
    count, bad, bad3, probs, built = 0, 0, 0, [], 0
    for D, plist in psis.items():
        for psi in plist:
            psi = [F(x) for x in psi]
            N = dot(psi, psi)
            for kappa in kappas:
                c = kappa * (1 - kappa)
                diag = [N, c * N]
                ok = 2 + e_formula(diag) <= D
                count += 1
                bad += ok != window_book(D, psi, kappa)
                if D == 3:
                    bad3 += ok != all(hilbert(c, -N, q) == hilbert(N, -1, q) for q in primes_for([c, N]))
                if not ok:
                    if all(locally_embeds(diag, D, p) for p in primes_for(diag)):
                        probs.append("no certificate %s %s" % (psi, kappa))
                    continue
                if kappa.denominator > 8:
                    continue
                ys = realize_diag(diag, D)
                if ys is None:
                    probs.append("no window %s %s" % (psi, kappa))
                    continue
                x, z = ys
                if x != psi:
                    u = [a - b for a, b in zip(x, psi)]
                    z = [vi - 2 * dot(u, z) / dot(u, u) * ui for vi, ui in zip(z, u)]
                w = [kappa * a + b for a, b in zip(psi, z)]
                comp = col_basis(mat_T([psi, w] + eye(D)))[2:]
                for M in range(1, D):
                    Wb = col_basis(mat_T([w] + comp[:M - 1]))
                    read = sum(dot(psi, o) ** 2 / dot(o, o) for o in Wb) / N
                    if len(Wb) != M or read != kappa:
                        probs.append("window M=%d reads %s" % (M, read))
                    built += 1
    check("window criterion g(<N, cN>) <= D equals the printed list, %d cases, D = 2..5" % count, bad, 0)
    check("  ... D = 3 equals (c, -N)_p = (N, -1)_p at every prime", bad3, 0)
    check("  ... %d windows of every dimension built and read back; certificates" % built, probs, [])
    dyadic = [F(a, 2 ** k) for k in range(1, 7) for a in range(1, 2 ** k) if a % 2 or k == 1]
    check("dyadic interior shares readable in Q^4",
          sorted({x for x in dyadic if 2 + e_formula([F(3), 3 * x * (1 - x)]) <= 4}),
          [F(1, 4), F(1, 2), F(3, 4)])

# --------------------------------------------------- 7. payload table (J.7)
def part_payload():
    MUS = [mu for mu in range(1, 80) if sqfree(mu) == mu]
    count, bad, probs, wit = 0, 0, [], 0
    for T in range(1, 9):
        for a in range(-T, T + 1):
            for b in range(-T + 1, T + 1):
                x, z = F(a, T), F(b, T)
                Delta = 1 - x * x - z * z
                if Delta <= 0 or x.denominator * z.denominator // gcd(x.denominator, z.denominator) != T:
                    continue
                count += 1
                kt = 2 if is_square_Q(Delta) else (3 if three_squares(Delta) else 5)
                bad += min(2 + e_formula([F(mu), mu * Delta]) for mu in MUS) != kt
                for k in range(2, kt):
                    if not any(all(not locally_embeds([F(mu), mu * Delta], k, p) for mu in class_reps(p))
                               for p in primes_for([Delta])):
                        probs.append("(%s,%s) k=%d not excluded for all mu" % (x, z, k))
                if T > 6:
                    continue
                mu = next(mu for mu in MUS if 2 + e_formula([F(mu), mu * Delta]) == kt)
                lam = mu / ((1 + z) / 2)
                Gm = [[lam * (1 + z) / 2, lam * x / 2], [lam * x / 2, lam * (1 - z) / 2]]
                X = gram_factor(Gm, kt)
                if X is None or not is_gram_factor(X, Gm):
                    probs.append("no preparation (%s,%s)" % (x, z))
                    continue
                av, bv = X
                L = dot(av, av) + dot(bv, bv)
                if 2 * dot(av, bv) / L != x or (dot(av, av) - dot(bv, bv)) / L != z:
                    probs.append("readout (%s,%s)" % (x, z))
                wit += 1
    check("payload table: min over mu of g(<mu, mu Delta>) at %d points, denominator <= 8" % count, bad, 0)
    check("  ... lower bounds for every square class of mu; %d explicit preparations" % wit, probs, [])

# ------------------------------------------------- 8. Theorem D, common scale
def ebar_formula(diag):
    r = len(diag)
    eta, d = eta_of(diag)
    S = primes_for(diag)
    T = [p for p in S if eta[p] == -1]
    if r % 4 == 1:
        bad = [p for p in S if hasse(diag, p) == -1]
        return 0 if not bad else (2 if any(p % 4 == 1 for p in bad) else 1)
    if r % 4 == 3:
        return 2 if T else 0
    if r % 4 == 2:
        if any(is_square_Qp(-d, p) for p in T):
            return 3
        return 0 if is_square_Q(d) else 1
    B = [p for p in T if is_square_Qp(d, p)]
    if not B:
        return 0 if is_square_Q(d) else 1
    return 3 if any(p % 4 == 1 for p in B) else 2

def subset_products(S):
    out = [1]
    for p in S:
        out += [x * p for x in out]
    return out

def part_scale():
    primes = [p for p in range(2, 50) if all(p % q for q in range(2, p))]
    named = [([1], 0), ([1, 1], 0), ([1, 2], 1), ([1, 7], 3), ([1, 1, 1], 0), ([1, 3, 3], 2),
             ([1, 1, 1, 1], 0), ([1, 1, 3, 3], 2), ([1, 2, 5, 10], 3),
             ([1, 1, 1, 2], 1), ([1, 3, 3, 7], 2), ([1, 2, 5, 110], 3),
             ([1, 1, 1, 1, 1], 0), ([1, 1, 1, 3, 3], 1), ([1, 1, 1, 2, 5], 2)]
    forms = [[F(x) for x in dg] for dg, _ in named]
    check("Theorem D on the 15 forms of the example table",
          [ebar_formula(f) for f in forms], [w for _, w in named])
    rng = random.Random(20261224)
    for r in range(1, 8):
        for _ in range(40):
            forms.append([F(rng.choice([1, 1, 2, 3, 5, 6, 7, 10, 13])) for _ in range(r)])
    seen, tested, laws, below, unattained, lawbad = set(), 0, 0, 0, 0, 0
    for dg in forms:
        r = len(dg)
        eta, d = eta_of(dg)
        S = primes_for(dg)
        lams = [x * q for x in subset_products(S) for q in [1] + [p for p in primes if p not in S]]
        want = ebar_formula(dg)
        best = 9
        for k, lam in enumerate(lams):
            places = set(S) | {p for p in primes if lam % p == 0}
            new = {p: eta.get(p, 1) * hilbert(lam, -1, p) ** (r * (r + 1) // 2)
                   * hilbert(lam, d, p) ** (r - 1) for p in places}
            e = e_from_eta(d * lam if r % 2 else d, new)
            if k % 97 == 0:
                lawbad += e != e_formula([lam * a for a in dg])
                laws += 1
            below += e < want
            best = min(best, e)
            tested += 1
        unattained += best != want
        seen.add((r % 4, want))
    check("scaling law (S) against direct evaluation, %d scaled forms" % laws, lawbad, 0)
    check("%d forms of rank 1..7, %d squarefree scalings: e(lambda q) never below Theorem D"
          % (len(forms), tested), below, 0)
    check("  ... and the minimum of Theorem D is attained in every case", unattained, 0)
    check("  ... pairs (rank mod 4, value) that occur", sorted(seen),
          [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 3), (3, 0), (3, 2)])
    LAMS = [x for x in range(1, 31) if sqfree(x) == x]
    bad = 0
    for d in range(1, 13):
        for lam in LAMS:
            piv, _ = ldl_psd([[lam * (2 if i == j else 1) for j in range(d)] for i in range(d)])
            eta, dsc = eta_of(piv)
            sign = {0: lambda p: hilbert(lam, d + 1, p), 1: lambda p: hilbert(lam, -1, p),
                    2: lambda p: hilbert(lam, -(d + 1), p), 3: lambda p: 1}[d % 4]
            bad += sqfree(dsc) != sqfree(d + 1 if d % 2 == 0 else lam * (d + 1))
            bad += any(eta.get(p, 1) != sign(p) for p in set(eta) | set(primes_for([lam, d + 1])))
    check("table of Corollary D2 for lambda (I + J), d <= 12, %d squarefree lambda <= 30" % len(LAMS), bad, 0)
    zero = []
    for d in range(1, 41):
        H = [F(k * (k + 1)) for k in range(1, d + 1)]
        if ebar_formula(H) == 0:
            zero.append(d)
    check("regular d-simplex in Q^d for some edge, d <= 40 (Schoenberg's list)", zero,
          [d for d in range(1, 41) if (d % 2 == 0 and isqrt(d + 1) ** 2 == d + 1)
           or d % 4 == 3 or (d % 4 == 1 and two_sq_int(d + 1))])
    built = []
    for d in [x for x in zero if x <= 9]:
        H = [F(k * (k + 1)) for k in range(1, d + 1)]
        lam = next(x for x in sorted(subset_products(primes_for(H))) if e_formula([x * h for h in H]) == 0)
        A = [[F(lam) * (2 if i == j else 1) for j in range(d)] for i in range(d)]
        X = gram_factor(A, d)
        if X is not None and is_gram_factor(X, A):
            built.append((d, 2 * lam))
    check("explicit regular simplices in Q^d, (d, squared edge)", built,
          [(1, 4), (3, 2), (7, 4), (8, 2), (9, 20)])

def main():
    for part in (part_hilbert, part_theorem_a, part_dilation, part_simplex, part_named,
                 part_windows, part_payload, part_scale):
        part()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)

if __name__ == "__main__":
    main()
