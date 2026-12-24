#!/usr/bin/env python3
"""Finite checks for the note on memoryless dephasing and the Walsh cone
(section 38.33 of Geometric Intuition for Quantum Computing).

A real function r on F_2^n with r(0) = 0 gives the maps
    Phi_t(rho)_ij = exp(-t r(i xor j)) rho_ij
and the Walsh weights
    w_m = -2^(1-n) sum_s (-1)^(m.s) r(s),   m != 0.
The note memoryless-dephasing-walsh-cone.md proves that one snapshot Phi_t has a
memoryless past exactly when all w_m >= 0, gives the corresponding criterion for
every entrywise multiplier without zeros, and treats all finite abelian groups.

With integer rates and q = exp(-t) every eigenvalue of the multiplier is an
integer polynomial in q.  Its sign on the whole interval 0 < q < 1 is decided
exactly with Sturm sequences.  All checks use integers and fractions, except the
lines marked (floating point).  Random samples have fixed seeds.  In the printed
lines a snapshot is called legal if it is a quantum channel.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/memoryless-dephasing-walsh-cone.py
"""
import cmath
import math
import random
import sys
from fractions import Fraction as Fr
from itertools import product

CHECKS = 0
FAILURES = 0


def check(label, got, expected=True):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


# ---------------------------------------------------------------------------
# Walsh analysis on F_2^n
# ---------------------------------------------------------------------------

def dot(a, b):
    return bin(a & b).count("1") & 1


def chi(m, s):
    return -1 if dot(m, s) else 1


def weights(r):
    """w_1, ..., w_{N-1} as a dictionary, for a list r of length N = 2^n."""
    N = len(r)
    return {m: Fr(-2, N) * sum(chi(m, s) * r[s] for s in range(N)) for m in range(1, N)}


def rates(w, N):
    return [sum((w[m] for m in range(1, N) if dot(m, s)), Fr(0)) for s in range(N)]


def eigenvalues(r, q):
    """Walsh eigenvalues sum_s chi_m(s) q^r(s) for integer rates and rational q."""
    N = len(r)
    f = [q ** r[s] for s in range(N)]
    return [sum(chi(m, s) * f[s] for s in range(N)) for m in range(N)]


def one_class(n, s0, rho):
    r = [Fr(0)] + [Fr(1)] * (2 ** n - 1)
    r[s0] = Fr(rho)
    return r


# ---------------------------------------------------------------------------
# Exact positive semidefiniteness, exact sign of a polynomial on (0, 1)
# ---------------------------------------------------------------------------

def psd(M):
    """Exact test for a real symmetric matrix of fractions."""
    A = [[Fr(x) for x in row] for row in M]
    n = len(A)
    for k in range(n):
        d = A[k][k]
        if d < 0:
            return False
        if d == 0:
            if any(A[k][j] != 0 for j in range(k, n)):
                return False
            continue
        for i in range(k + 1, n):
            f = A[i][k] / d
            if f:
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
    return True


def negative_type(D):
    """sum v_a v_b D_ab <= 0 for all zero-sum v: the matrix D_a0 + D_0b - D_ab is PSD."""
    n = len(D)
    return psd([[D[a][0] + D[0][b] - D[a][b] - D[0][0] for b in range(1, n)]
                for a in range(1, n)])


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return trim(out)


def pdivmod(a, b):
    a = [Fr(x) for x in a]
    quo = [Fr(0)] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]
        k = len(a) - len(b)
        quo[k] = f
        for i, y in enumerate(b):
            a[k + i] -= f * y
        a.pop()
        trim(a)
    return trim(quo), a


def pgcd(a, b):
    a, b = trim(list(a)), trim(list(b))
    while b:
        a, b = b, pdivmod(a, b)[1]
    return [x / a[-1] for x in a]


def pder(p):
    return trim([k * p[k] for k in range(1, len(p))])


def pval(p, x):
    v = Fr(0)
    for c in reversed(p):
        v = v * x + c
    return v


def psub(a, b):
    n = max(len(a), len(b))
    a, b = list(a) + [Fr(0)] * (n - len(a)), list(b) + [Fr(0)] * (n - len(b))
    return trim([x - y for x, y in zip(a, b)])


def odd_part(p):
    """Product of the squarefree factors of odd multiplicity (Yun's algorithm)."""
    out = [Fr(1)]
    if len(p) <= 1:
        return out
    a = pgcd(p, pder(p))
    b, c = pdivmod(p, a)[0], pdivmod(pder(p), a)[0]
    k = 1
    while len(b) > 1:
        d = psub(c, pder(b))
        g = pgcd(b, d)
        if k % 2:
            out = pmul(out, g)
        b, c = pdivmod(b, g)[0], pdivmod(d, g)[0]
        k += 1
    return out


def roots_between(p, lo, hi):
    """Number of distinct real roots in the open interval; p(lo), p(hi) != 0."""
    seq = [p, pder(p)]
    while seq[-1]:
        seq.append([-x for x in pdivmod(seq[-2], seq[-1])[1]])
    seq.pop()

    def changes(x):
        v = [s for s in (pval(s, x) for s in seq) if s != 0]
        return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))
    return changes(lo) - changes(hi)


def strip_ends(p):
    """Divide out the roots 0 and 1; return the rest and the parity of the root 1."""
    p, parity = trim(list(p)), 0
    while p and p[0] == 0:
        p = p[1:]
    while p and pval(p, Fr(1)) == 0:
        p = [-x for x in pdivmod(p, [Fr(-1), Fr(1)])[0]]      # quotient by 1 - q
        parity += 1
    return p, parity


def eigenpolynomial(r, m, char=chi):
    """The polynomial sum_s char(m, s) q^(r(s) - min r)."""
    low = min(r)
    p = [Fr(0)] * (max(r) - low + 1)
    for s, x in enumerate(r):
        p[x - low] += char(m, s)
    return trim(p)


def sign_changes_inside(p):
    """Number of sign changes of the polynomial p on 0 < q < 1."""
    p, _ = strip_ends(p)
    o = odd_part(p)
    return roots_between(o, Fr(0), Fr(1)) if len(o) > 1 else 0


def nonnegative_on_unit_interval(p):
    p, _ = strip_ends(p)
    if not p:
        return True
    return pval(p, Fr(0)) > 0 and sign_changes_inside(p) == 0


def nonnegative_near_one(p):
    """Sign of p(q) for q slightly below 1."""
    p, _ = strip_ends(p)
    return not p or pval(p, Fr(1)) > 0


# ---------------------------------------------------------------------------
# Floating point: Hermitian matrices as nested lists
# ---------------------------------------------------------------------------

def mul(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def adj(A):
    return [[complex(x).conjugate() for x in col] for col in zip(*A)]


def least_eigenvalue(H):
    """Least eigenvalue of a Hermitian matrix, by Jacobi rotations on the real form."""
    n = len(H)
    A = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            z = complex(H[i][j])
            A[i][j] = A[n + i][n + j] = z.real
            A[i][n + j], A[n + i][j] = -z.imag, z.imag
    n *= 2
    for _ in range(60):
        if sum(A[i][j] ** 2 for i in range(n) for j in range(i)) < 1e-28:
            break
        for i in range(n):
            for j in range(i):
                if abs(A[i][j]) < 1e-18:
                    continue
                th = (A[j][j] - A[i][i]) / (2 * A[i][j])
                t = (1 if th >= 0 else -1) / (abs(th) + math.hypot(th, 1))
                c = 1 / math.hypot(t, 1)
                s = t * c
                for k in range(n):
                    x, y = A[k][i], A[k][j]
                    A[k][i], A[k][j] = c * x - s * y, s * x + c * y
                for k in range(n):
                    x, y = A[i][k], A[j][k]
                    A[i][k], A[j][k] = c * x - s * y, s * x + c * y
    return min(A[i][i] for i in range(n))


def least_on_zero_sum(L):
    """Least value of v*Lv over unit zero-sum v (Helmert basis)."""
    n = len(L)
    B = [[1 / math.sqrt(k * (k + 1)) if i < k else (-k / math.sqrt(k * (k + 1)) if i == k else 0.0)
          for k in range(1, n)] for i in range(n)]
    return least_eigenvalue(mul(adj(B), mul(L, B)))


def close(A, B, tol=1e-9):
    return all(abs(x - y) < tol for ra, rb in zip(A, B) for x, y in zip(ra, rb))


def random_unitary(n, rng):
    cols = []
    for _ in range(n):
        v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        for u in cols:
            c = sum(x.conjugate() * y for x, y in zip(u, v))
            v = [y - c * x for x, y in zip(u, v)]
        s = math.sqrt(sum(abs(x) ** 2 for x in v))
        cols.append([x / s for x in v])
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def walsh_algebra():
    rng = random.Random(1)
    ok = True
    for n in range(1, 6):
        N = 2 ** n
        for _ in range(10):
            r = [Fr(0)] + [Fr(rng.randint(-20, 20), rng.randint(1, 7)) for _ in range(N - 1)]
            ok &= rates(weights(r), N) == r
            w = {m: Fr(rng.randint(-9, 9), rng.randint(1, 5)) for m in range(1, N)}
            ok &= weights(rates(w, N)) == w
    check("Lemma F: r(s) = sum of w_m over m.s = 1 and its inverse, 100 random vectors, n = 1..5", ok)
    ok = chars = gen = True
    for n in range(1, 5):
        N = 2 ** n
        for _ in range(10):
            r = [Fr(0)] + [Fr(rng.randint(-20, 20), rng.randint(1, 7)) for _ in range(N - 1)]
            w = weights(r)
            v = [rng.randint(-9, 9) for _ in range(N - 1)]
            v.append(-sum(v))
            lhs = sum(v[a] * v[b] * r[a ^ b] for a in range(N) for b in range(N))
            vh = [sum(v[a] * chi(m, a) for a in range(N)) for m in range(N)]
            ok &= lhs == -sum(w[m] * vh[m] ** 2 for m in w) / 2
            for m in w:
                chars &= sum(chi(m, a) * chi(m, b) * -r[a ^ b]
                             for a in range(N) for b in range(N)) == N * 2 ** (n - 1) * w[m]
            gen &= all(-r[a ^ b] == sum(w[m] / 2 * (chi(m, a) * chi(m, b) - 1) for m in w)
                       for a in range(N) for b in range(N))
    check("Lemma F: quadratic identity for 40 random zero-sum vectors, n = 1..4", ok)
    check("Lemma F: the vector chi_m gives N 2^(n-1) w_m for every mask, n = 1..4", chars)
    check("Lemma F: -r(a xor b) is the multiplier of sum_m (w_m/2)(Z^m . Z^m - id), n = 1..4", gen)


def three_bit_interval():
    rng = random.Random(2)
    ok = formula = True
    inside = 0
    for k in range(1500):
        r = [Fr(0)] + [Fr(rng.randint(0, 12), rng.randint(1, 4)) for _ in range(7)]
        A = {m: -sum(chi(m, s) * r[s] for s in range(1, 7)) for m in range(1, 8)}
        lo = max(-A[m] for m in A if dot(m, 7))
        hi = min(A[m] for m in A if not dot(m, 7))
        if k % 3 == 0:
            r[7] = lo if k % 2 else hi
        w = weights(r)
        cone = min(w.values()) >= 0
        inside += cone
        ok &= cone == (lo <= r[7] <= hi)
        formula &= all(4 * w[m] == A[m] - chi(m, 7) * r[7] for m in A)
    check("n = 3: w >= 0 is the interval for r_7 of section 38.33, 1500 rational vectors, both cases occur",
          (ok, 0 < inside < 1500), (True, True))
    check("n = 3: 4 w_m = A_m - (-1)^(m.7) r_7", formula)


def equivalences_on_cube():
    def verdicts(r):
        """(i), (ii) for all t, (iii) near t = 0, (v) negative type."""
        N = len(r)
        ps = [eigenpolynomial(r, m) for m in range(N)]
        D = [[r[a ^ b] for b in range(N)] for a in range(N)]
        return (min(weights(r).values()) >= 0, all(map(nonnegative_on_unit_interval, ps)),
                all(map(nonnegative_near_one, ps)), negative_type(D))

    cases = [[0] + list(x) for x in product(range(-1, 6), repeat=3)]
    v = [verdicts(r) for r in cases]
    check("Theorem 1, n = 2: (i), (ii), (iii), (v) agree for all 343 integer rate vectors with -1 <= r <= 5",
          all(len(set(x)) == 1 for x in v))
    check("  the cone is the set of the triples with r_a <= r_b + r_c, 111 of these vectors",
          (all(x[0] == (2 * max(r) <= sum(r)) for x, r in zip(v, cases)), sum(x[0] for x in v)), (True, 111))
    cases = [[0] + list(x) for x in product(range(3), repeat=7)]
    v = [verdicts(r) for r in cases]
    check("Theorem 1, n = 3: the same for all 2187 vectors with rates 0, 1, 2",
          all(len(set(x)) == 1 for x in v))
    check("  of these, 143 vectors lie in the cone", sum(x[0] for x in v), 143)
    rng = random.Random(3)
    ok, inside = True, 0
    for k in range(300):
        if k % 2:
            w = {m: rng.choice([0, 0, 1, 2]) for m in range(1, 8)}
            r = [sum(w[m] for m in w if dot(m, s)) for s in range(8)]
            if k % 4 == 1:
                r[rng.randint(1, 7)] += rng.choice([-1, 1])
        else:
            r = [0] + [rng.randint(0, 9) for _ in range(7)]
        x = verdicts(r)
        ok &= len(set(x)) == 1
        inside += x[0]
    check("Theorem 1, n = 3: the same for 300 further vectors, some inside and some outside",
          (ok, 0 < inside < 300), (True, True))
    ok = True
    for _ in range(60):
        n = rng.choice([2, 3])
        r = [0] + [rng.randint(0, 5) for _ in range(2 ** n - 1)]
        q = Fr(rng.randint(1, 19), 20)
        C = [[q ** r[a ^ b] for b in range(2 ** n)] for a in range(2 ** n)]
        ok &= psd(C) == (min(eigenvalues(r, q)) >= 0)
    check("Lemma B: the matrix C_t is PSD exactly when its Walsh eigenvalues are >= 0, 60 random cases", ok)
    ok = True
    for _ in range(40):
        n = rng.choice([2, 3, 4])
        N = 2 ** n
        w = {m: Fr(rng.randint(0, 6), rng.randint(1, 3)) for m in range(1, N)}
        r = rates(w, N)
        ok &= all(r[i ^ j] == sum(w[m] * (dot(m, i) != dot(m, j)) for m in w)
                  for i in range(N) for j in range(N))
    check("Lemma G: r(i xor j) = sum_m w_m [m.i != m.j], a sum of hyperplane cuts, n = 2..4", ok)
    ok = True
    for _ in range(40):
        n = rng.choice([1, 2, 3])
        N = 2 ** n
        x = {m: Fr(rng.randint(1, 9), 9) for m in range(1, N)}       # x_m = exp(-t w_m)
        for a in range(N):
            for b in range(N):
                lhs = rhs = Fr(1)
                for m in x:
                    lhs *= x[m] if dot(m, a ^ b) else 1
                    rhs *= (1 + x[m]) / 2 + (1 - x[m]) / 2 * chi(m, a) * chi(m, b)
                ok &= lhs == rhs
    check("Theorem 1: C_t is an entrywise product of phase-flip mixtures, n = 1..3", ok)


def snapshots():
    ok = eig = True
    for n in range(1, 8):
        N = 2 ** n
        for s0 in {1, N - 1}:
            for rho in (Fr(0), Fr(1, 2), Fr(2), Fr(7, 3), Fr(3)):
                w = weights(one_class(n, s0, rho))
                ok &= all(2 ** (n - 1) * w[m] == (rho if dot(m, s0) else 2 - rho) for m in w)
            for rho, q in ((3, Fr(1, 2)), (5, Fr(2, 3)), (4, Fr(9, 10))):
                lam = eigenvalues([int(x) for x in one_class(n, s0, rho)], q)
                eig &= lam[0] == 1 + (N - 2) * q + q ** rho
                eig &= all(lam[m] == (1 - q ** rho if dot(m, s0) else 1 - 2 * q + q ** rho)
                           for m in range(1, N))
    check("Proposition 6: 2^(n-1) w_m = rho or 2 - rho for the one-class rates, n = 1..7", ok)
    check("Proposition 6: the three eigenvalue formulas, n = 1..7", eig)
    w = weights(one_class(2, 3, 3))
    check("Proposition 6: n = 2, r = (1,1,3), q = 1/2 has eigenvalues 17/8, 7/8, 7/8, 1/8 and w_11 = -1/2",
          (eigenvalues([0, 1, 1, 3], Fr(1, 2)), w[3]),
          ([Fr(17, 8), Fr(7, 8), Fr(7, 8), Fr(1, 8)], Fr(-1, 2)))
    got = []
    for rho in range(3, 13):
        p = trim([Fr(1), Fr(-2)] + [Fr(0)] * (rho - 2) + [Fr(1)])
        rest, k = strip_ends(p)
        got.append((k, sign_changes_inside(p), pval(p, Fr(1, 2)) > 0,
                    roots_between(rest, Fr(1, 2), Fr(1)), nonnegative_near_one(p)))
    check("Proposition 6: 1 - 2q + q^rho has one zero in (0,1), it lies in (1/2,1), rho = 3..12",
          got, [(1, 1, True, 1, False)] * 10)
    check("Section 1: 1 - 2q + q^3 = (1 - q)(1 - q - q^2), value -5/64 at 3/4",
          (pmul([Fr(1), Fr(-1)], [Fr(1), Fr(-1), Fr(-1)]), 1 - 2 * Fr(3, 4) + Fr(3, 4) ** 3),
          ([1, -2, 0, 1], Fr(-5, 64)))
    r = [0] + [1] * 6 + [3]
    a, b = min(eigenvalues(r, Fr(9, 16))), min(eigenvalues(r, Fr(3, 4)))
    check("Section 1: for r_7 = 3 the snapshot at q = 9/16 is legal and its entrywise square root, q = 3/4, is not",
          (a > 0, b), (True, Fr(-5, 64)))

    qs = [Fr(1, 2), Fr(77, 100), Fr(83, 100), Fr(19, 20)]
    r = [0, 5, 5, 5, 2, 2, 2, 12]
    check("Proposition 6: r = (5,5,5,2,2,2,12) is legal at q = 1/2, 83/100 and illegal at 77/100, 19/20",
          [min(eigenvalues(r, q)) >= 0 for q in qs], [True, False, True, False])
    check("  the masks with a negative eigenvalue at 77/100 and at 19/20",
          [[m for m, x in enumerate(eigenvalues(r, q)) if x < 0] for q in (qs[1], qs[3])], [[4], [3, 5, 6]])
    check("  the masks with a sign change on 0 < q < 1, and the number of changes",
          {m: sign_changes_inside(eigenpolynomial(r, m)) for m in range(8)
           if sign_changes_inside(eigenpolynomial(r, m))}, {3: 1, 4: 2, 5: 1, 6: 1})
    check("  so it is legal exactly for q <= 0.7306... and 0.8146... <= q <= 0.8398...",
          [min(eigenvalues(r, Fr(k, 10000))) >= 0 for k in (7306, 7307, 8146, 8147, 8398, 8399)],
          [True, False, False, True, True, False])
    check("  its weights 4 w_1, ..., 4 w_7", [4 * weights(r)[m] for m in range(1, 8)],
          [15, 15, -5, 3, -5, -5, 15])
    r2 = [0, 5, 5, 2, 5, 2, 2, 12]
    check("  with rate 5 on 001, 010, 100 instead, q = 77/100 is legal",
          [min(eigenvalues(r2, q)) >= 0 for q in qs], [True, True, True, False])
    rng = random.Random(4)
    ok = True
    for _ in range(50):
        n = rng.choice([2, 3, 4])
        N = 2 ** n
        r = [0] + [rng.randint(1, 6) for _ in range(N - 1)]
        ok &= min(eigenvalues(r, Fr(1, N))) > 0
    check("Proposition 6: positive integer rates give a legal snapshot at q = 1/N, 50 random vectors", ok)


def one_snapshot_many_generators():
    ok = zero = True
    rng = random.Random(5)
    for n in (2, 3):
        N = 2 ** n
        for g in range(1, N):
            r = [None] * N
            for s in range(N):
                if r[s] is None:
                    r[s] = r[s ^ g] = Fr(0) if s in (0, g) else Fr(rng.randint(0, 9))
            w = weights(r)
            zero &= all(w[m] == 0 for m in w if dot(m, g))
            for m in range(N):
                if not dot(m, g):                  # Z^m X^g = X^g Z^m on basis vectors
                    ok &= all(chi(m, i ^ g) == chi(m, i) for i in range(N))
    check("Proposition 7: a period g of r forces w_m = 0 when m.g = 1, n = 2, 3", zero)
    check("Proposition 7: X^g commutes with every Z^m that remains", ok)


def three_level_value(C):
    """16 Area^2 - s^2 for a 3 x 3 multiplier without zeros."""
    x, y, z = (-math.log(abs(C[a][b])) for a, b in ((0, 1), (1, 2), (0, 2)))
    s = cmath.phase(C[0][1] * C[1][2] * C[2][0])
    return 2 * (x * y + y * z + z * x) - x * x - y * y - z * z - s * s


def logarithm(C, k=0):
    """Hermitian entrywise logarithm of a 3 x 3 multiplier, with 2 pi i k on one pair."""
    L = [[0j] * 3 for _ in range(3)]
    for a, b in ((0, 1), (1, 2), (0, 2)):
        L[a][b] = cmath.log(C[a][b]) + (2j * math.pi * k if (a, b) == (0, 1) else 0)
        L[b][a] = L[a][b].conjugate()
    return L


def random_correlation(n, rng):
    X = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)] for _ in range(n)]
    X = [[z / math.sqrt(sum(abs(y) ** 2 for y in row)) for z in row] for row in X]
    return mul(X, adj(X))


def entrywise_exp(L, s=1.0):
    return [[cmath.exp(s * z) for z in row] for row in L]


def theorem_two():
    rng = random.Random(6)
    ok = bound = True
    for _ in range(400):
        x, y, z = (Fr(rng.randint(30, 40), 40) for _ in range(3))
        a, b, c = 1 - x, 1 - y, 1 - z
        left = 1 + 2 * x * y * z - x * x - y * y - z * z
        ok &= left == 2 * (a * b + b * c + c * a) - (a * a + b * b + c * c) - 2 * a * b * c
        bound &= left <= (a + b + c) ** 2 / 3
    check("Theorem 2: the 3 x 3 minor identity and its bound by (a+b+c)^2/3, 400 rational triples",
          (ok, bound), (True, True))
    C = [[Fr(1), Fr(1, 2), Fr(1, 32)], [Fr(1, 2), Fr(1), Fr(1, 2)], [Fr(1, 32), Fr(1, 2), Fr(1)]]
    v, D = (1, -2, 1), ((0, 1, 5), (1, 0, 1), (5, 1, 0))
    check("Corollary 3: entries 1/2, 1/2, 1/32 give a channel, but v = (1,-2,1) has v'(-log2 C)v = 2",
          (psd(C), sum(v[a] * v[b] * D[a][b] for a in range(3) for b in range(3))), (True, 2))
    check("Corollary 3: the multiplier with off-diagonal entries -x is a channel exactly for x <= 1/2",
          [psd([[1 if a == b else -x for b in range(3)] for a in range(3)])
           for x in (Fr(1, 10), Fr(1, 2), Fr(51, 100))], [True, True, False])

    # closed form for three levels against a search over the branches of the logarithm
    agree, yes, total = True, 0, 0
    for _ in range(300):
        C = random_correlation(3, rng)
        val = three_level_value(C)
        if abs(val) < 1e-6 or min(abs(C[0][1]), abs(C[1][2]), abs(C[0][2])) < 1e-3:
            continue
        best = max(least_on_zero_sum(logarithm(C, k)) for k in range(-2, 3))
        total += 1
        yes += val > 0
        agree &= (val > 0) == (best > 0)
    check("Corollary 3: the area criterion agrees with a search over branches, random 3 x 3 channels "
          "(floating point)", (agree, total > 250, 0 < yes < total), (True, True, True))
    x0 = math.exp(-math.pi / math.sqrt(3))
    vals = [three_level_value([[1 if a == b else complex(-x) for b in range(3)] for a in range(3)])
            for x in (x0 - 1e-4, x0 + 1e-4)]
    check("Corollary 3: off-diagonal entries -x have a memoryless past up to x = exp(-pi/sqrt 3) = 0.16303 "
          "(floating point)", (vals[0] > 0, vals[1] < 0, round(x0, 5)), (True, True, 0.16303))

    # (d) => (a): exponentials of conditionally PSD matrices
    worst = 0.0
    for _ in range(12):
        n = rng.choice([3, 4])
        X = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)] for _ in range(n)]
        K = mul(X, adj(X))
        th = [rng.gauss(0, 2) for _ in range(n)]
        L = [[K[a][b] - (K[a][a] + K[b][b]) / 2 + 1j * (th[a] - th[b]) for b in range(n)] for a in range(n)]
        for s in (0.05, 0.4, 1.0, 3.0):
            worst = min(worst, least_eigenvalue(entrywise_exp(L, s)))
    check("Lemma C: exp(sL) stays PSD for 12 conditionally PSD matrices L (floating point)", worst > -1e-10)


def rotating_chain(seed, steps, one_jump):
    """Compose small channels T_k in a rotating frame and read the multiplier off the maps T_k.

    Returns three verdicts and the least value of the summed logarithms on zero-sum vectors."""
    rng = random.Random(seed)
    n = 3
    W = random_unitary(n, rng)
    ang = [rng.uniform(-3, 3) for _ in range(n)]
    jumps = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)] for _ in range(2)]
    M = [[1 + 0j] * n for _ in range(n)]
    old, prev, total = [[1.0] * n for _ in range(n)], M, [[0j] * n for _ in range(n)]
    trace_ok = decreasing = invariant = True
    for k in range(1, steps + 1):
        # One small step: a Gram matrix of rows (1, sqrt(h) J_a) of length 1, whose logarithm is not
        # conditionally positive, with phase kicks of order steps^(-1/2).
        kick = [rng.gauss(0, 1) * 2 / math.sqrt(steps) for _ in range(n)]
        h = (1 + math.sin(6.0 * k / steps)) / steps
        J = jumps[0 if one_jump else k % 2]
        norm = [math.sqrt(1 + h * abs(z) ** 2) for z in J]
        M = [[M[a][b] * (1 + h * J[a] * J[b].conjugate()) / (norm[a] * norm[b])
              * cmath.exp(1j * (kick[a] - kick[b])) for b in range(n)] for a in range(n)]
        # The frame U is the identity at both ends of the chain.
        z = [cmath.exp(1j * ang[j] * math.sin(math.pi * k / steps)) for j in range(n)]
        U = mul([[W[a][j] * z[j] for j in range(n)] for a in range(n)], adj(W))
        T = {(a, b): [[U[i][a] * M[a][b] * U[j][b].conjugate() for j in range(n)] for i in range(n)]
             for a in range(n) for b in range(n)}      # T_k(E_ab)

        def tr(*keys):
            P = T[keys[0]]
            for key in keys[1:]:
                P = mul(P, T[key])
            return sum(P[i][i] for i in range(n))
        G = [[tr((a, a), (a, b), (b, b), (b, a)).real for b in range(n)] for a in range(n)]
        trace_ok &= close(G, [[abs(x) ** 2 for x in row] for row in M])
        decreasing &= all(x <= y + 1e-12 for ra, rb in zip(G, old) for x, y in zip(ra, rb))
        old = G
        F = [[tr((0, 0), (0, a), (a, a), (a, b), (b, b), (b, 0)) / math.sqrt(G[0][a] * G[0][b])
              for b in range(n)] for a in range(n)]
        d = [M[0][a] / abs(M[0][a]) for a in range(n)]
        invariant &= close(F, [[d[a] * M[a][b] * d[b].conjugate() for b in range(n)] for a in range(n)])
        total = [[total[a][b] + cmath.log(F[a][b] / prev[a][b]) for b in range(n)] for a in range(n)]
        prev = F
    return trace_ok, decreasing, invariant and close(entrywise_exp(total), prev), least_on_zero_sum(total)


def chains():
    runs = [rotating_chain(seed, 100, False) for seed in range(1, 4)]
    coarse = [rotating_chain(seed, 50, True) for seed in range(4, 7)]
    fine = [rotating_chain(seed, 200, True) for seed in range(4, 7)]
    every = runs + coarse + fine
    check("Lemma D: the trace formula gives |M_ab|^2 along nine chains in a rotating frame (floating point)",
          all(x[0] for x in every))
    check("Lemma D: these moduli never increase along the chains (floating point)", all(x[1] for x in every))
    check("Theorem 2: F(T_k) does not depend on frame and phases, and the summed logarithms exponentiate "
          "to F at the end (floating point)", all(x[2] for x in every))
    check("Theorem 2: chains with two jumps end inside the criterion (floating point)",
          all(x[3] > 0.01 for x in runs))
    check("Theorem 2: chains with one jump end on its boundary; the least value on zero-sum vectors is "
          "negative and four times smaller for four times as many steps (floating point)",
          all(x[3] < 0 and 0.2 < y[3] / x[3] < 0.3 for x, y in zip(coarse, fine)))


def class_means():
    rng = random.Random(8)
    ok = cone = True
    for _ in range(200):
        n = rng.choice([2, 3, 4])
        N = 2 ** n
        jumps = [[(rng.randint(-5, 5), rng.randint(-5, 5)) for _ in range(N)] for _ in range(rng.randint(1, 3))]
        mean = [sum(Fr((J[a][0] - J[a ^ s][0]) ** 2 + (J[a][1] - J[a ^ s][1]) ** 2, 2)
                    for J in jumps for a in range(N)) / N for s in range(N)]
        w = weights(mean)
        for m in w:
            c = sum((Fr(sum(chi(m, a) * J[a][i] for a in range(N)), N) ** 2
                     for J in jumps for i in (0, 1)), Fr(0))
            ok &= w[m] == 2 * c
        cone &= min(w.values()) >= 0
    check("Theorem 4: class means of 200 random complex diagonal jumps u have weights "
          "2 |(1/N) sum_a chi_m(a) u_a|^2 >= 0",
          (ok, cone), (True, True))
    ok = True
    for _ in range(60):
        n = rng.choice([2, 3])
        N = 2 ** n
        X = [[rng.randint(-4, 4) for _ in range(3)] for _ in range(N)]
        D = [[sum((x - y) ** 2 for x, y in zip(X[a], X[b])) for b in range(N)] for a in range(N)]
        avg = [[Fr(sum(D[a ^ g][b ^ g] for g in range(N)), N) for b in range(N)] for a in range(N)]
        mean = [Fr(sum(D[a][a ^ s] for a in range(N)), N) for s in range(N)]
        ok &= all(avg[a][b] == mean[a ^ b] for a in range(N) for b in range(N))
        ok &= negative_type(D) and min(weights(mean).values()) >= 0
    check("Theorem 4: translates of a squared distance average to its class means, which lie in the cone", ok)


def slice_vector(n, a, R):
    r = [R] * 2 ** n
    r[0] = Fr(0)
    for i in range(n):
        r[1 << i] = a[i]
    return r


def edge_readout():
    rng = random.Random(9)
    ok = formula = True
    boundary = inside = outside = 0
    for n in range(2, 6):
        for k in range(500 if n < 5 else 200):
            R = Fr(rng.randint(-1, 6))
            if k % 3 == 0:          # near the one inequality that the cone does not contain
                a = [R + R / (n - 1) - Fr(rng.randint(0, 3), 12) for _ in range(n)]
            elif k % 3 == 1:
                a = [R + rng.choice([Fr(0), Fr(1, 2), Fr(1), R / n]) * rng.choice([-1, 1]) for _ in range(n)]
            else:
                a = [Fr(rng.randint(-2, 12), rng.randint(1, 3)) for _ in range(n)]
            w = weights(slice_vector(n, a, R))
            gap = R - sum(abs(R - x) for x in a)
            boundary += gap == 0
            cone = min(w.values()) >= 0
            extra = (n + 1) * R >= sum(a)
            inside += gap >= 0
            outside += cone and not extra
            ok &= (gap >= 0) == (cone and extra)
            formula &= all(w[m] == Fr(2, 2 ** n) * (R + sum(chi(m, 1 << i) * (R - a[i]) for i in range(n)))
                           for m in w)
    check("Proposition 5(a): sum |R - a_i| <= R is w >= 0 and (n+1)R >= sum a_i, 1700 slices, n = 2..5",
          (ok, boundary > 50, inside > 100, outside > 50), (True, True, True, True))
    check("Proposition 5(a): the weights on the slice", formula)

    def means(n, jumps):
        """Class means; a jump is (x, i, A^2, B^2, AB) on the edge {x, x xor e_i}."""
        N = 2 ** n
        out = [Fr(0)] * N
        for x, i, a2, b2, ab in jumps:
            y = x ^ (1 << i)
            sq = {x: a2, y: b2}
            for a in range(N):
                for s in range(1, N):
                    b = a ^ s
                    out[s] += a2 + b2 - 2 * ab if {a, b} == {x, y} else sq.get(a, 0) + sq.get(b, 0)
        return [z / N for z in out]
    ok = True
    for _ in range(30):
        n = rng.randint(2, 5)
        jumps, P, Q = [], [Fr(0)] * n, [Fr(0)] * n
        for _ in range(rng.randint(1, 6)):
            i, x = rng.randrange(n), rng.randrange(2 ** n)
            A, B = Fr(rng.randint(-5, 5), 3), Fr(rng.randint(-5, 5), 2)
            jumps.append((x, i, A * A, B * B, A * B))
            P[i] += (A + B) ** 2 / 2 ** n
            Q[i] += (A - B) ** 2 / 2 ** n
        R = sum(P) + sum(Q)
        a = [R - p + q for p, q in zip(P, Q)]
        ok &= means(n, jumps) == slice_vector(n, a, R) and sum(abs(R - x) for x in a) <= R
    check("Proposition 5(b): random independent edge jumps give a slice vector with sum |R - a_i| <= R", ok)
    ok = True
    for _ in range(30):
        n = rng.randint(2, 5)
        N = 2 ** n
        d = [Fr(rng.randint(-6, 6), 2) for _ in range(n)]
        R = sum(map(abs, d)) + Fr(rng.randint(0, 4), 3)
        slack = (R - sum(map(abs, d))) / 2
        jumps = []
        for i, x in enumerate(d):
            p = max(x, Fr(0)) + (slack if i == 0 else 0)
            q = max(-x, Fr(0)) + (slack if i == 0 else 0)
            jumps += [(0, i, N * p / 4, N * p / 4, N * p / 4), (0, i, N * q / 4, N * q / 4, -N * q / 4)]
        ok &= means(n, jumps) == slice_vector(n, [R - x for x in d], R)
    check("Proposition 5(b): the construction of the converse reproduces 30 prescribed slice vectors", ok)
    w = weights(slice_vector(3, [Fr(1)] * 3, Fr(1, 2)))
    check("Section 1: edge rates 1 and other rates 1/2 have weights 0,0,1/4,0,1/4,1/4,1/2",
          [w[m] for m in range(1, 8)], [0, 0, Fr(1, 4), 0, Fr(1, 4), Fr(1, 4), Fr(1, 2)])


def group(orders):
    return list(product(*map(range, orders)))


def minus(x, y, orders):
    return tuple((a - b) % o for a, b, o in zip(x, y, orders))


TWICE_COS = {0: 2, 12: -2, 6: 0, 18: 0, 8: -1, 16: -1, 4: 1, 20: 1}      # 2 cos(2 pi k/24)


def re_char(orders):
    """Re chi_k(x) as an exact number for groups of exponent 2, 3, 4 or 6."""
    G = group(orders)

    def f(k, x):
        e = sum(a * b * (24 // o) for a, b, o in zip(G[k], G[x], orders)) % 24
        return Fr(TWICE_COS[e], 2)
    return G, f


def abelian_groups():
    rng = random.Random(10)
    ok, counts = True, 0
    for orders in ((3,), (4,), (6,), (2, 4), (3, 3)):
        G, char = re_char(orders)
        N = len(G)
        pos = {x: i for i, x in enumerate(G)}
        neg = [pos[minus(G[0], x, orders)] for x in G]
        inside = 0
        for k in range(60):
            if k % 2:           # a nonnegative combination of 1 - Re chi, scaled to integers
                mu = [rng.choice([0, 0, 1, 2]) for _ in range(N)]
                psi = [int(2 * sum(mu[c] * (1 - char(c, x)) for c in range(N))) for x in range(N)]
                if k % 4 == 1:
                    x = rng.randrange(1, N)
                    psi[x] += 1
                    psi[neg[x]] = psi[x]
            else:
                psi = [0] * N
                for x in range(1, N):
                    psi[x] = psi[neg[x]] = rng.randint(-1, 5)
            mu = [-sum(psi[x] * char(c, x) for x in range(N)) / N for c in range(1, N)]
            ps = [eigenpolynomial(psi, c, char) for c in range(N)]
            D = [[psi[pos[minus(a, b, orders)]] for b in G] for a in G]
            x = (min(mu) >= 0, all(map(nonnegative_on_unit_interval, ps)),
                 all(map(nonnegative_near_one, ps)), negative_type(D))
            ok &= len(set(x)) == 1
            inside += x[0]
        counts += 0 < inside < 60
    check("Theorem 8: (i), (ii), (iii), (v) agree for 300 integer rates on Z_3, Z_4, Z_6, Z_2 x Z_4, Z_3^2",
          (ok, counts), (True, 5))

    ok = True
    for orders in ((2, 2), (4,), (2, 4), (4, 4), (3,), (3, 3)):
        G, char = re_char(orders)
        N = len(G)
        for c in range(1, N):
            order = next(k for k in (2, 3, 4) if all(k * a % o == 0 for a, o in zip(G[c], orders)))
            val = {x: sum(a * b * (order * (12 // o)) for a, b, o in zip(G[c], x, orders)) // 12 % order for x in G}
            cuts = {2: [(2, {0})], 3: [(Fr(3, 4), {j}) for j in range(3)], 4: [(1, {0, 1}), (1, {1, 2})]}[order]
            for i in G:
                for j in G:
                    d = sum(f * ((val[i] in S) != (val[j] in S)) for f, S in cuts)
                    ok &= d == 1 - char(c, G.index(minus(i, j, orders)))
    check("Proposition 9: for exponent at most 4 every 1 - Re chi is an explicit sum of cuts, six groups", ok)
    ok = True
    for e in range(5, 61):
        c = math.cos(2 * math.pi / e)
        excess = (1 - math.cos(4 * math.pi / e)) - 2 * (1 - c)
        ok &= excess > 1e-3 and abs(excess - 2 * c * (1 - c)) < 1e-12
    check("Proposition 9: for a character of order 5..60 the triangle inequality fails by 2c(1-c) "
          "(floating point)", ok)

    ok = True
    for orders in ((4,), (2, 2), (6,), (8,), (2, 4), (2, 2, 2), (3, 3), (9,), (5,), (7,), (11,), (13,)):
        G = group(orders)
        N = len(G)

        def order(x):
            return next(k for k in range(1, N + 1) if all(k * a % o == 0 for a, o in zip(x, orders)))
        prime = len(orders) == 1 and all(orders[0] % d for d in range(2, orders[0]))
        s = (1,) if prime else next(x for x in G[1:] if order(x) < N)
        psi = {x: (0 if x == G[0] else 1) + 2 * (x in (s, minus(G[0], s, orders))) for x in G}

        def mu(c):
            return -sum(psi[x] * math.cos(2 * math.pi * sum(a * b / o for a, b, o in zip(c, x, orders)))
                        for x in G) / N
        ok &= min(mu(c) for c in G[1:]) < -1e-2                 # outside the cone
        q = Fr(1, N)
        ok &= sum(q ** psi[x] for x in G[1:]) < 1               # diagonally dominant, hence a channel
    check("Proposition 10: legal snapshots outside the cone on 12 groups of order 4..13 "
          "(weights in floating point)", ok)


def complex_rates():
    om = cmath.exp(2j * math.pi / 3)
    psi = [0, 1 + 2j * math.pi / 3, 1 - 2j * math.pi / 3]
    mu = [-sum(psi[s] * om ** (-c * s) for s in range(3)) / 3 for c in (1, 2)]
    check("Proposition 11: mu_1 = (1 - 2 pi/sqrt 3)/3 = -0.876 and mu_2 = 1.543 (floating point)",
          ([round(z.real, 3) for z in mu], abs(mu[0] - (1 - 2 * math.pi / math.sqrt(3)) / 3) < 1e-12),
          ([-0.876, 1.543], True))

    def snap(t):
        return [[cmath.exp(-t * psi[(i - j) % 3]) for j in range(3)] for i in range(3)]

    def path(s):
        return [[cmath.exp((-s if i != j else 0) + 2j * math.pi * s * (j - i) / 3) for j in range(3)]
                for i in range(3)]
    check("Proposition 11: the snapshot at t = 1 is a channel, those at t = 0.01 and 0.5 are not (floating point)",
          [least_eigenvalue(snap(t)) >= 0 for t in (1, 0.01, 0.5)], [True, False, False])
    grid = [k / 12 for k in range(13)]
    ok = close(path(1.0), snap(1)) and close(path(0.0), [[1] * 3] * 3)
    for i, s in enumerate(grid):
        for u in grid[i:]:
            a, b = path(s), path(u)
            ok &= least_eigenvalue([[y / x for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]) > -1e-12
    check("Proposition 11: the explicit path from the identity to it has channels between all grid times "
          "(floating point)", ok)


def main():
    walsh_algebra()
    three_bit_interval()
    equivalences_on_cube()
    snapshots()
    one_snapshot_many_generators()
    theorem_two()
    chains()
    class_means()
    edge_readout()
    abelian_groups()
    complex_rates()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
