#!/usr/bin/env python3
"""Finite checks for the note repeatable-binary-settings-rank.md.

A repeatable binary setting in C^d is a Hermitian matrix A with -I <= A <= I
together with density matrices s+ and s- such that A s+ = s+ and A s- = -s-.
A family of settings realises the real matrix H if Tr(A_j s_i^a) = a H_ij
for all i, j and both signs a.

Everything is exact.  Complex matrices are pairs (Re, Im) of matrices with
integer or Fraction entries.  Positive semidefiniteness is decided by exact
symmetric elimination.  Ranks of large integer matrices are computed modulo
the prime 2^61 - 1, which gives a lower bound for the rank over the
rationals; the matching upper bound is printed as a separate check.

Sections:
  A  sphere family of Theorem 1 for d = 2..6, degenerate vectors included,
     and the record probabilities of measure-and-prepare instruments
  B  dimension three: the six off-diagonal Gell-Mann settings (H = I_6), and
     families whose state sums Q_i span a plane (rank at most 5, Theorem 3)
  C  even d = 2, 4, 6, 8: rank d^2 - 1 (Theorem 2)
  D  odd d = 7, 9, 11, 11 from (p, q) = (3,3), (3,5), (5,5), (3,7):
     rank d^2 - 2 (Theorem 2)
  E  d = 5: rank 22 (Theorem 2)
  F  the covering condition of Theorem 4 for d = 3, and the case analysis of
     Proposition 5 for d = 5
  G  the table of least dimensions in Corollary 6

The program is deterministic and reads no files; sample points come from a
congruential generator with fixed seeds.  It exits with status 1 if a check
fails.
"""

import sys
from fractions import Fraction as Fr
from itertools import combinations, product
from math import gcd, lcm

N_CHECKS = 0
N_FAIL = 0


def check(claim, got, expected):
    global N_CHECKS, N_FAIL
    N_CHECKS += 1
    if got == expected:
        print("ok   " + claim)
    else:
        N_FAIL += 1
        print("FAIL %s: got %s, expected %s" % (claim, got, expected))


# ---------------------------------------------------------------- linear algebra

def zeros(n, m=None):
    return [[0] * (n if m is None else m) for _ in range(n)]


def mmul(X, Y):
    out = []
    m = len(Y[0])
    for Xi in X:
        row = [0] * m
        for k, x in enumerate(Xi):
            if x:
                Yk = Y[k]
                for j in range(m):
                    y = Yk[j]
                    if y:
                        row[j] += x * y
        out.append(row)
    return out


def madd(X, Y, s=1):
    return [[x + s * y for x, y in zip(a, b)] for a, b in zip(X, Y)]


def cmul(A, B):
    Ar, Ai = A
    Br, Bi = B
    RR, II, RI, IR = mmul(Ar, Br), mmul(Ai, Bi), mmul(Ar, Bi), mmul(Ai, Br)
    return madd(RR, II, -1), madd(RI, IR)


def cscale(A, c):
    return [[c * x for x in r] for r in A[0]], [[c * x for x in r] for r in A[1]]


def cadd(A, B, s=1):
    return madd(A[0], B[0], s), madd(A[1], B[1], s)


def ident(n):
    I = zeros(n)
    for k in range(n):
        I[k][k] = 1
    return I


def is_hermitian(A):
    R, I = A
    n = len(R)
    return all(R[i][j] == R[j][i] and I[i][j] == -I[j][i] for i in range(n) for j in range(n))


def trace_re(A):
    return sum(A[0][k][k] for k in range(len(A[0])))


def tr_prod_re(A, B):
    """Real part of Tr(AB)."""
    Ar, Ai = A
    Br, Bi = B
    n = len(Ar)
    return sum(Ar[k][l] * Br[l][k] - Ai[k][l] * Bi[l][k] for k in range(n) for l in range(n))


def to_int(A):
    den = 1
    for M in A:
        for r in M:
            for x in r:
                if isinstance(x, Fr):
                    den = lcm(den, x.denominator)
    return tuple([[int(x * den) for x in r] for r in M] for M in A)


def is_psd(A, strict=False):
    """Exact test of A >= 0 (A > 0 if strict) for a Hermitian Gaussian-rational matrix."""
    R, I = to_int(A)
    act = list(range(len(R)))
    while act:
        k = act[0]
        rest = act[1:]
        p = R[k][k]
        if I[k][k] != 0 or p < 0 or (strict and p == 0):
            return False
        if p == 0:
            if any(R[k][j] or I[k][j] for j in rest):
                return False
            act = rest
            continue
        g = 0
        for i in rest:
            xr, xi = R[i][k], I[i][k]
            Ri, Ii = R[i], I[i]
            for j in rest:
                yr, yi = R[k][j], I[k][j]
                Ri[j] = p * Ri[j] - (xr * yr - xi * yi)
                Ii[j] = p * Ii[j] - (xr * yi + xi * yr)
                g = gcd(g, gcd(Ri[j], Ii[j]))
        if g > 1:
            for i in rest:
                for j in rest:
                    R[i][j] //= g
                    I[i][j] //= g
        act = rest
    return True


def rank_exact(rows):
    """Rank over the rationals and indices of pivot columns."""
    M = [[Fr(x) for x in r] for r in rows]
    rk = 0
    piv = []
    if not M:
        return 0, piv
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        pr = M[rk]
        inv = 1 / pr[c]
        pr = [x * inv for x in pr]
        M[rk] = pr
        for i in range(rk + 1, len(M)):
            f = M[i][c]
            if f != 0:
                M[i] = [a - f * b for a, b in zip(M[i], pr)]
        piv.append(c)
        rk += 1
    return rk, piv


PRIME = (1 << 61) - 1


def rank_mod_p(rows):
    """Rank modulo PRIME (a lower bound for the rational rank) and pivot columns."""
    M = [[x % PRIME for x in r] for r in rows]
    rk = 0
    piv = []
    if not M:
        return 0, piv
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        inv = pow(M[rk][c], PRIME - 2, PRIME)
        pr = [(x * inv) % PRIME for x in M[rk]]
        M[rk] = pr
        for i in range(rk + 1, len(M)):
            f = M[i][c]
            if f:
                M[i] = [(a - f * b) % PRIME for a, b in zip(M[i], pr)]
        piv.append(c)
        rk += 1
    return rk, piv


def solve_affine(eqs, n):
    """Solve the linear system eqs = [(coefficients, rhs)] over Q.
    Returns None if inconsistent, else (particular solution, null-space basis)."""
    M = [[Fr(x) for x in co] + [Fr(r)] for co, r in eqs]
    rk = 0
    piv = []
    for c in range(n):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        inv = 1 / M[rk][c]
        M[rk] = [x * inv for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        piv.append(c)
        rk += 1
    if any(all(x == 0 for x in r[:n]) and r[n] != 0 for r in M):
        return None
    x0 = [Fr(0)] * n
    for i, c in enumerate(piv):
        x0[c] = M[i][n]
    null = []
    for f in range(n):
        if f in piv:
            continue
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -M[i][f]
        null.append(v)
    return x0, null


# ---------------------------------------------------------------- families with diagonal Q

class Family:
    """Settings (A, Q) with A = (Ar + i Ai)/L and Q = diag(q)/LQ, integer data.
    The states are s^a = Q (I + a A)/2."""

    def __init__(self, d, L, LQ):
        self.d, self.L, self.LQ = d, L, LQ
        self.A, self.q, self.group = [], [], []

    def add(self, Ar, Ai, q, group=0):
        self.A.append((Ar, Ai))
        self.q.append(list(q))
        self.group.append(group)

    def states(self, k):
        """Integer matrices 2 L LQ s^+ and 2 L LQ s^-."""
        d, L = self.d, self.L
        Ar, Ai = self.A[k]
        q = self.q[k]
        out = []
        for a in (1, -1):
            Sr = [[q[i] * ((L if i == j else 0) + a * Ar[i][j]) for j in range(d)] for i in range(d)]
            Si = [[q[i] * a * Ai[i][j] for j in range(d)] for i in range(d)]
            out.append((Sr, Si))
        return out

    def validate(self, name):
        """Check the definition of a repeatable setting for every member."""
        d, L, LQ = self.d, self.L, self.LQ
        n = len(self.A)
        bad = []
        LI = [[L * L if i == j else 0 for j in range(d)] for i in range(d)]
        for k in range(n):
            A = self.A[k]
            q = self.q[k]
            ok = is_hermitian(A)
            ok = ok and all(x >= 0 for x in q) and sum(q) == 2 * LQ
            A2 = cmul(A, A)
            ok = ok and is_psd((madd(LI, A2[0], -1), [[-x for x in r] for r in A2[1]]))
            for a, S in zip((1, -1), self.states(k)):
                AS = cmul(A, S)
                ok = ok and is_hermitian(S) and is_psd(S)
                ok = ok and trace_re(S) == 2 * L * LQ
                ok = ok and AS == cscale(S, a * L)
            if not ok:
                bad.append(k)
        check("%s: all %d members are repeatable settings (A Hermitian, I - A^2 >= 0, "
              "s+- states with A s+- = +-s+-)" % (name, n), bad, [])

    def realised(self, name):
        """Compute T^a_ij = 2 L^2 LQ Tr(A_j s_i^a) exactly; check T^- = -T^+.
        Returns the integer matrix T^+ = 2 L^2 LQ H."""
        n = len(self.A)
        dicts = []
        for Ar, Ai in self.A:
            dct = {}
            for i in range(self.d):
                for j in range(self.d):
                    if Ar[i][j] or Ai[i][j]:
                        dct[(i, j)] = (Ar[i][j], Ai[i][j])
            dicts.append(dct)
        Tp = zeros(n)
        mismatch = 0
        for i in range(n):
            Sp, Sm = self.states(i)
            lists = []
            for Sr, Si in (Sp, Sm):
                lst = []
                for k in range(self.d):
                    for l in range(self.d):
                        if Sr[k][l] or Si[k][l]:
                            lst.append(((l, k), Sr[k][l], Si[k][l]))
                lists.append(lst)
            for j in range(n):
                Aj = dicts[j]
                t = []
                for lst in lists:
                    s = 0
                    for key, sr, si in lst:
                        v = Aj.get(key)
                        if v:
                            s += v[0] * sr - v[1] * si
                    t.append(s)
                Tp[i][j] = t[0]
                if t[1] != -t[0]:
                    mismatch += 1
        check("%s: Tr(A_j s_i^-) = -Tr(A_j s_i^+) for all %d ordered pairs (the family realises "
              "H_ij = Tr(A_j s_i^+))" % (name, n * n), mismatch, 0)
        scale = 2 * self.L * self.L * self.LQ
        check("%s: H has unit diagonal" % name, all(Tp[i][i] == scale for i in range(n)), True)
        check("%s: H is symmetric" % name,
              all(Tp[i][j] == Tp[j][i] for i in range(n) for j in range(i)), True)
        return Tp

    def dim_VQ(self):
        return rank_exact(self.q)[0]


def offdiag(d, k, l, w, L):
    """L (w E_kl + conj(w) E_lk) with w in {1, -1, 'i'}."""
    Ar, Ai = zeros(d), zeros(d)
    if w == 'i':
        Ai[k][l], Ai[l][k] = L, -L
    else:
        Ar[k][l] = Ar[l][k] = w * L
    return Ar, Ai


def matching_settings(d, S, L):
    """Zero-diagonal Hermitian involutions R_(M, w) on the even index set S: a perfect
    matching M containing {k, l}, phase w in {1, -1, i} on {k, l}, phase 1 elsewhere."""
    out = []
    S = list(S)
    for k, l in combinations(S, 2):
        rest = [x for x in S if x not in (k, l)]
        for w in (1, -1, 'i'):
            Ar, Ai = offdiag(d, k, l, w, L)
            for t in range(0, len(rest), 2):
                Br, Bi = offdiag(d, rest[t], rest[t + 1], 1, L)
                Ar, Ai = madd(Ar, Br), madd(Ai, Bi)
            out.append((Ar, Ai))
    return out


def certify_rank(name, Tp, groups, expected_blocks, upper):
    """Block structure, block ranks, PD subfamily of full rank."""
    n = len(Tp)
    gs = sorted(set(groups))
    idx = {g: [i for i in range(n) if groups[i] == g] for g in gs}
    if len(gs) > 1:
        cross = all(Tp[i][j] == 0 for g in gs for h in gs if g != h for i in idx[g] for j in idx[h])
        check("%s: H is block diagonal over the %d groups of settings" % (name, len(gs)), cross, True)
    ranks, pd_ok, chosen = [], True, 0
    for g in gs:
        B = [[Tp[i][j] for j in idx[g]] for i in idx[g]]
        r, piv = rank_mod_p(B)
        ranks.append(r)
        sub = [[B[i][j] for j in piv] for i in piv]
        pd_ok = pd_ok and is_psd((sub, zeros(len(piv))), strict=True)
        chosen += len(piv)
    check("%s: block ranks of H modulo 2^61-1" % name, ranks, expected_blocks)
    total = sum(ranks)
    check("%s: rank H >= %d (sum of the block ranks modulo a prime)" % (name, total), total, upper)
    check("%s: %d of the settings have a positive definite H (exact elimination)" % (name, chosen),
          pd_ok and chosen == upper, True)
    return total


# ---------------------------------------------------------------- A: sphere family

class LCG:
    def __init__(self, seed):
        self.x = seed

    def randint(self, lo, hi):
        self.x = (self.x * 6364136223846793005 + 1442695040888963407) % (1 << 64)
        return lo + (self.x >> 33) % (hi - lo + 1)


def sphere_point(rng, m):
    y = [Fr(rng.randint(-6, 6), rng.randint(1, 4)) for _ in range(m - 1)]
    s = sum(t * t for t in y)
    return [(s - 1) / (s + 1)] + [2 * t / (s + 1) for t in y]


def sphere_setting(d, x, tau_kind):
    """A_x = z(2N - I) + |n><u| + |u><n| on C^d = C n + F, n = e_0, and the states.
    x = (z, u) with u in C^(d-1) written as 2d-2 real coordinates."""
    z = x[0]
    u = [(x[1 + 2 * k], x[2 + 2 * k]) for k in range(d - 1)]
    Ar, Ai = [[Fr(0)] * d for _ in range(d)], [[Fr(0)] * d for _ in range(d)]
    Ar[0][0] = z
    for k in range(1, d):
        Ar[k][k] = -z
        ur, ui = u[k - 1]
        Ar[0][k], Ai[0][k] = ur, -ui      # <n|A|e_k> = conj(u_k)
        Ar[k][0], Ai[k][0] = ur, ui       # <e_k|A|n> = u_k
    A = (Ar, Ai)
    uu = sum(a * a + b * b for a, b in u)
    I = [[Fr(int(i == j)) for j in range(d)] for i in range(d)]
    O = [[Fr(0)] * d for _ in range(d)]
    N = ([[Fr(int(i == j == 0)) for j in range(d)] for i in range(d)], O)
    if uu != 0:
        Qr, Qi = [[Fr(0)] * d for _ in range(d)], [[Fr(0)] * d for _ in range(d)]
        Qr[0][0] = Fr(1)
        for k in range(1, d):
            for l in range(1, d):
                ar, ai = u[k - 1]
                br, bi = u[l - 1]
                Qr[k][l] = (ar * br + ai * bi) / uu
                Qi[k][l] = (ai * br - ar * bi) / uu
        Q = (Qr, Qi)
        sp = cscale(cmul(Q, cadd((I, O), A)), Fr(1, 2))
        sm = cscale(cmul(Q, cadd((I, O), A, -1)), Fr(1, 2))
        return A, sp, sm
    # u = 0, z = +-1: the sign of z gets N, the other sign a state tau on F
    if tau_kind == 'mixed':
        tau = ([[Fr(int(i == j and i > 0), d - 1) for j in range(d)] for i in range(d)], O)
    else:
        tau = ([[Fr(int(i == j == d - 1)) for j in range(d)] for i in range(d)], O)
    return (A, N, tau) if z > 0 else (A, tau, N)


def is_setting(d, A, sp, sm):
    """The definition of a repeatable setting: A Hermitian, I - A^2 >= 0, s+- states, A s+- = +-s+-."""
    I = [[Fr(int(i == j)) for j in range(d)] for i in range(d)]
    A2 = cmul(A, A)
    ok = is_hermitian(A) and is_psd((madd(I, A2[0], -1), [[-x for x in r] for r in A2[1]]))
    for a, S in ((1, sp), (-1, sm)):
        ok = ok and is_hermitian(S) and is_psd(S) and trace_re(S) == 1 and cmul(A, S) == cscale(S, a)
    return ok


def section_A():
    print("# A. Sphere family (Theorem 1)")
    for d in (2, 3, 4, 5, 6):
        m = 2 * d - 1
        rng = LCG(1000 + d)
        pts = [sphere_point(rng, m) for _ in range(2 * d + 1)]
        e = lambda k, c=Fr(1): [c if t == k else Fr(0) for t in range(m)]
        deg = [e(0), e(0, Fr(-1)), e(1), e(m - 1), list(pts[0]), [-t for t in pts[1]]]
        kinds = ['mixed', 'pure', None, None, None, None]
        allpts = pts + deg
        fam = [sphere_setting(d, x, kind) for x, kind in zip(allpts, ['pure'] * len(pts) + kinds)]
        check("sphere d=%d: %d vectors are unit vectors in R^%d" % (d, len(allpts), m),
              all(sum(t * t for t in x) == 1 for x in allpts), True)
        ok = all(is_setting(d, A, sp, sm) for A, sp, sm in fam)
        check("sphere d=%d: every A_x is Hermitian with -I <= A_x <= I and s+-, s- are states with "
              "A s+- = +-s+- (exact)" % d, ok, True)
        bad = 0
        for i, (_, sp, sm) in enumerate(fam):
            for j, (Aj, _, _) in enumerate(fam):
                g = sum(a * b for a, b in zip(allpts[i], allpts[j]))
                if tr_prod_re(Aj, sp) != g or tr_prod_re(Aj, sm) != -g:
                    bad += 1
        check("sphere d=%d: Tr(A_j s_i^a) = a <x_i, x_j> for all %d ordered pairs and both signs"
              % (d, len(fam) ** 2), bad, 0)
        G = [[sum(a * b for a, b in zip(x, y)) for y in allpts] for x in allpts]
        check("sphere d=%d: the realised H has rank 2d-1 = %d" % (d, m), rank_exact(G)[0], m)
    # records of the measure-and-prepare instruments, d = 3, five generic settings
    d = 3
    rng = LCG(77)
    pts = [sphere_point(rng, 5) for _ in range(5)]
    fam = [sphere_setting(d, x, 'pure') for x in pts]
    H = [[sum(a * b for a, b in zip(x, y)) for y in pts] for x in pts]
    rho0 = cscale(cadd(fam[0][1], fam[0][2]), Fr(1, 2))
    I = ([[Fr(int(i == j)) for j in range(d)] for i in range(d)], [[Fr(0)] * d for _ in range(d)])
    eff = [[cscale(cadd(I, A, a), Fr(1, 2)) for a in (1, -1)] for A, _, _ in fam]
    first = all(tr_prod_re(eff[j][0], rho0) == Fr(1, 2) for j in range(5))
    check("records d=3: from rho_0 = (s_1^+ + s_1^-)/2 every first outcome has probability 1/2", first, True)
    bad = 0
    sign = (1, -1)
    for seq in product(range(5), repeat=3):
        for outs in product((0, 1), repeat=3):
            p = tr_prod_re(eff[seq[0]][outs[0]], rho0)
            state = fam[seq[0]][1 + outs[0]]
            for t in (1, 2):
                p *= tr_prod_re(eff[seq[t]][outs[t]], state)
                state = fam[seq[t]][1 + outs[t]]
            pred = Fr(1, 2)
            for t in (1, 2):
                pred *= (1 + sign[outs[t - 1]] * sign[outs[t]] * H[seq[t - 1]][seq[t]]) / 2
            if p != pred:
                bad += 1
    check("records d=3: all 1000 records of length 3 have probability "
          "(1/2) prod (1 + a b H_ij)/2", bad, 0)


# ---------------------------------------------------------------- B: dimension three

def cvec(rng):
    """A nonzero vector of C^3 with small Gaussian-integer entries."""
    while True:
        v = [(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(3)]
        if any(x or y for x, y in v):
            return v


def outer(v, w):
    """|v><w| for vectors given as lists of pairs."""
    R = [[Fr(a * c + b * e) for c, e in w] for a, b in v]
    I = [[Fr(b * c - a * e) for c, e in w] for a, b in v]
    return R, I


def norm2(v):
    return sum(a * a + b * b for a, b in v)


def ident_c(d):
    return [[Fr(int(i == j)) for j in range(d)] for i in range(d)], [[Fr(0)] * d for _ in range(d)]


def herm_basis(d):
    out = []
    for k in range(d):
        R, I = zeros(d), zeros(d)
        R[k][k] = 1
        out.append((R, I))
    for k, l in combinations(range(d), 2):
        for w in (1, 'i'):
            out.append(offdiag(d, k, l, w, 1))
    return out


def flat(A):
    return [x for M in A for r in M for x in r]


def det3(A):
    """Determinant of a 3 x 3 complex matrix given as (Re, Im)."""
    z = [[(A[0][i][j], A[1][i][j]) for j in range(3)] for i in range(3)]
    re = im = 0
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                         ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1)):
        t = gmul(gmul(z[0][i], z[1][j]), z[2][k])
        re += s * t[0]
        im += s * t[1]
    return re, im


def section_B():
    print("# B. Dimension three")
    fam = Family(3, 1, 1)
    for k, l in ((0, 1), (0, 2), (1, 2)):
        q = [0, 0, 0]
        q[k] = q[l] = 1
        for w in (1, 'i'):
            Ar, Ai = offdiag(3, k, l, w, 1)
            fam.add(Ar, Ai, q)
    fam.validate("Gell-Mann d=3")
    Tp = fam.realised("Gell-Mann d=3")
    s = 2 * fam.L ** 2 * fam.LQ
    check("Gell-Mann d=3: H = I_6", all(Tp[i][j] == (s if i == j else 0) for i in range(6) for j in range(6)),
          True)
    check("Gell-Mann d=3: (dim span{Q_i}, dim span{A_i}) = (3, 6)",
          (fam.dim_VQ(), rank_exact([flat(A) for A in fam.A])[0]), (3, 6))

    # Two rank-two projections Q, Q' in general position.  The real linear space of all Hermitian A
    # that commute with one of them and are orthogonal to both contains every admissible A.
    basis = herm_basis(3)
    I = ident_c(3)
    rng = LCG(4242)
    dims, inside, vanish, n_pairs = [], True, True, 0
    while n_pairs < 25:
        w1, w2 = cvec(rng), cvec(rng)
        cr = [tuple(a - b for a, b in zip(gmul(w1[(k + 1) % 3], w2[(k + 2) % 3]),
                                          gmul(w1[(k + 2) % 3], w2[(k + 1) % 3]))) for k in range(3)]
        u = [(a, -b) for a, b in cr]                      # orthogonal to w1 and w2
        if norm2(u) == 0:
            continue
        n_pairs += 1
        Qs = [cadd(I, cscale(outer(w, w), Fr(1, norm2(w))), -1) for w in (w1, w2)]
        for t in range(4):                                 # det(T(s) - I) = 0 at s = 0, 1, 2, 3
            T = cadd(cscale(Qs[0], 1 - t), cscale(Qs[1], t))
            vanish = vanish and det3(cadd(T, I, -1)) == (0, 0)
        spanning = []
        for Q in Qs:
            cols = [flat(cadd(cmul(B, Q), cmul(Q, B), -1)) + [tr_prod_re(B, Qs[0]), tr_prod_re(B, Qs[1])]
                    for B in basis]
            _, null = solve_affine([(row, 0) for row in zip(*cols)], 9)
            spanning += null
        dims.append(rank_exact(spanning)[0])
        # L_u = R (2|u><u|/|u|^2 - I) + { |u><v| + |v><u| : v orthogonal to u }
        P = cscale(outer(u, u), Fr(1, norm2(u)))
        Lu = [cadd(cscale(P, 2), I, -1)]
        for B in basis:                                    # P B (I - P) + adjoint
            PB, BP = cmul(P, B), cmul(B, P)
            Lu.append(cadd(cadd(PB, BP), cscale(cmul(PB, P), 2), -1))
        Lu = [[M[0][k][k] for k in range(3)] +
              [x for k, l in combinations(range(3), 2) for x in (M[0][k][l], M[1][k][l])] for M in Lu]
        inside = inside and rank_exact(Lu)[0] == 5 and rank_exact(Lu + spanning)[0] == 5
    check("d=3: for %d pairs of rank-two projections Q, Q' the cubic det((1-s)Q + sQ' - I) is zero at four "
          "points s" % n_pairs, vanish, True)
    check("d=3: for the same pairs all A commuting with Q or Q' and orthogonal to both span dimension 5",
          sorted(set(dims)), [5])
    check("d=3: that span is R(2|u><u| - I) + {|u><v| + |v><u| : v orth. u}, u the common eigenvector",
          inside, True)

    # Seven settings whose sums Q_i lie on a line at three different points; H has rank 5.
    c, s = Fr(3, 5), Fr(4, 5)
    f1 = [(Fr(1), Fr(0)), (Fr(0), Fr(0))]
    f2 = [(c, Fr(0)), (Fr(0), s)]
    pts = []
    for f in (f1, f2):
        for z, r in ((Fr(0), (Fr(1), Fr(0))), (Fr(0), (Fr(0), Fr(1))), (c, (s, Fr(0)))):
            pts.append([z] + [t for comp in f for t in gmul(r, comp)])
    fam = [sphere_setting(3, x, 'pure') for x in pts]
    N = ([[Fr(int(i == j == 0)) for j in range(3)] for i in range(3)], [[Fr(0)] * 3 for _ in range(3)])
    tau = cscale(cadd(cadd(cadd(fam[0][1], fam[0][2]), cadd(fam[3][1], fam[3][2])), cscale(N, 2), -1), Fr(1, 2))
    pole = cadd(cscale(N, 2), ident_c(3), -1)
    fam.append((pole, N, tau))
    pts.append([Fr(1)] + [Fr(0)] * 4)
    ok = all(is_setting(3, A, sp, sm) for A, sp, sm in fam)
    good = all(tr_prod_re(Aj, sp) == sum(a * b for a, b in zip(x, y)) == -tr_prod_re(Aj, sm)
               for x, (_, sp, sm) in zip(pts, fam) for y, (Aj, _, _) in zip(pts, fam))
    check("d=3: seven repeatable settings at three points of one line of sums realise the Gram matrix of "
          "seven unit vectors of R^5", ok and good, True)
    G = [[sum(a * b for a, b in zip(x, y)) for y in pts] for x in pts]
    check("d=3: their sums Q_i span a plane and H has rank 5",
          (rank_exact([flat(cadd(sp, sm)) for _, sp, sm in fam])[0], rank_exact(G)[0]), (2, 5))


# ---------------------------------------------------------------- C: even d

def section_C():
    print("# C. Even d: rank d^2 - 1")
    for d in (2, 4, 6, 8):
        fam = Family(d, 1, d)
        q = [2] * d
        for Ar, Ai in matching_settings(d, range(d), 1):
            fam.add(Ar, Ai, q)
        for plus in combinations(range(d), d // 2):
            fam.add([[(1 if i in plus else -1) if i == j else 0 for j in range(d)] for i in range(d)],
                    zeros(d), q)
        name = "even d=%d" % d
        fam.validate(name)
        Tp = fam.realised(name)
        check("%s: dim span{Q_i} = 1, so rank H <= d^2 - 1 = %d" % (name, d * d - 1), fam.dim_VQ(), 1)
        certify_rank(name, Tp, fam.group, [d * d - 1], d * d - 1)


# ---------------------------------------------------------------- D: odd d >= 7

PYTH = [(3, 4, 5), (5, 12, 13)]


def odd_family(p, q):
    d = 1 + p + q
    b0, b1, b2 = [0], list(range(1, 1 + p)), list(range(1 + p, d))
    L = 65
    LQ = (1 + p) * (1 + q) * (d + 1)
    al, be, mu = Fr(2, 1 + p), Fr(2, 1 + q), Fr(2, d + 1)

    def qv(vals):
        return [int(Fr(v) * LQ) for v in vals]

    q0 = qv([al] * (1 + p) + [0] * q)
    q1 = qv([be] + [0] * p + [be] * q)
    qm = qv([2 * mu] + [mu] * (p + q))
    fam = Family(d, L, LQ)
    for Ar, Ai in matching_settings(d, b0 + b1, L):
        fam.add(Ar, Ai, q0, 0)
    for Ar, Ai in matching_settings(d, b0 + b2, L):
        fam.add(Ar, Ai, q1, 1)
    for ii in range(p):
        for jj in range(q):
            i, i2 = b1[ii], b1[(ii + 1) % p]
            j, j2 = b2[jj], b2[(jj + 1) % q]
            rest1 = [x for x in b1 if x not in (i, i2)]
            rest2 = [x for x in b2 if x not in (j, j2)]
            for a in (1, -1):
                for c, s, den in PYTH:
                    f = L // den
                    for w in (1, -1, 'i'):
                        Ar, Ai = zeros(d), zeros(d)
                        Ar[0][0] = a * L
                        Ar[i][i], Ar[j][j] = c * f, -c * f
                        if w == 'i':
                            Ai[i][j], Ai[j][i] = s * f, -s * f
                        else:
                            Ar[i][j] = Ar[j][i] = w * s * f
                        Ar[i2][i2], Ar[j2][j2] = -c * f, c * f
                        Ar[i2][j2] = Ar[j2][i2] = s * f
                        for rest in (rest1, rest2):
                            npos = (len(rest) - a) // 2
                            for t, x in enumerate(rest):
                                Ar[x][x] = (1 if t < npos else -1) * L
                        fam.add(Ar, Ai, qm, 2)
    return fam


def section_D():
    print("# D. Odd d >= 7: rank d^2 - 2")
    for p, q in ((3, 3), (3, 5), (5, 5), (3, 7)):
        d = 1 + p + q
        fam = odd_family(p, q)
        name = "odd d=%d (p,q)=(%d,%d)" % (d, p, q)
        fam.validate(name)
        Tp = fam.realised(name)
        check("%s: dim span{Q_i} = 2, so rank H <= d^2 - 2 = %d" % (name, d * d - 2), fam.dim_VQ(), 2)
        certify_rank(name, Tp, fam.group, [p * (p + 1), q * (q + 1), 2 * p * q + p + q - 1], d * d - 2)


# ---------------------------------------------------------------- E: d = 5

def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gmat_mul(X, Y):
    n = len(X)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            re = im = Fr(0)
            for k in range(n):
                a, b = gmul(X[i][k], Y[k][j])
                re += a
                im += b
            row.append((re, im))
        out.append(row)
    return out


def gadj(X):
    n = len(X)
    return [[(X[j][i][0], -X[j][i][1]) for j in range(n)] for i in range(n)]


def section_E():
    print("# E. d = 5: rank 22")
    u = [1, 1, 1, 1]
    v = [1, -1, 2, -2]
    R0 = [[Fr(u[a] * u[b], 2) + Fr(v[a] * v[b], 5) - (1 if a == b else 0) for b in range(4)] for a in range(4)]
    R0c = [[(x, Fr(0)) for x in r] for r in R0]
    R0sq = gmat_mul(R0c, R0c)
    check("d=5: R_0 = 2P - I on (s, s', 3, 4) is an involution with trace 0 and R_ss = R_s's' = -3/10",
          (R0sq == [[(Fr(int(a == b)), Fr(0)) for b in range(4)] for a in range(4)],
           sum(R0[k][k] for k in range(4)), R0[0][0], R0[1][1]), (True, 0, Fr(-3, 10), Fr(-3, 10)))
    check("d=5: projections of R_0 on the five components: (s,s') entry, column s, column s', "
          "(3,4) off-diagonal entry, (s,s) entry",
          (R0[0][1], (R0[2][0], R0[3][0]), (R0[2][1], R0[3][1]), R0[2][3], R0[0][0]),
          (Fr(3, 10), (Fr(9, 10), Fr(1, 10)), (Fr(1, 10), Fr(9, 10)), Fr(-3, 10), Fr(-3, 10)))
    one, zero = (Fr(1), Fr(0)), (Fr(0), Fr(0))
    ph, phc = (Fr(3, 5), Fr(4, 5)), (Fr(3, 5), Fr(-4, 5))
    I2 = [[one, zero], [zero, one]]
    rot = [[(Fr(3, 5), Fr(0)), (Fr(-4, 5), Fr(0))], [(Fr(4, 5), Fr(0)), (Fr(3, 5), Fr(0))]]
    crot = [[(Fr(3, 5), Fr(0)), (Fr(0), Fr(4, 5))], [(Fr(0), Fr(4, 5)), (Fr(3, 5), Fr(0))]]
    zph = [[one, zero], [zero, ph]]
    Vs = [I2, rot, crot, zph, gmat_mul(rot, zph)]
    gens = []
    for V in Vs:
        for w1, w2 in ((one, one), (ph, one), (one, ph), (ph, phc)):
            U = [[zero] * 4 for _ in range(4)]
            U[0][0], U[1][1] = w1, w2
            for x in range(2):
                for y in range(2):
                    U[2 + x][2 + y] = V[x][y]
            gens.append(U)
    Us = gens + [gmat_mul(gens[i], gens[(7 * i + 3) % len(gens)]) for i in range(len(gens))]
    Rs = [gmat_mul(gmat_mul(U, R0c), gadj(U)) for U in Us]
    inT = all(R[0][0] == R[1][1] and R[0][0][1] == 0 and sum(R[k][k][0] for k in range(4)) == 0 for R in Rs)
    check("d=5: the %d conjugates U R_0 U* (U in G) lie in T_r" % len(Rs), inT, True)
    vecs = [[x for row in R for e in row for x in e] for R in Rs]
    check("d=5: the conjugates span T_r (dimension 14)", rank_exact(vecs)[0], 14)
    L = 1
    for R in Rs:
        for row in R:
            for x, y in row:
                L = lcm(L, x.denominator, y.denominator)
    fam = Family(5, L, 2)
    thetas = []
    for r in (0, 1, 2):
        s1, s2 = [x for x in (0, 1, 2) if x != r]
        coords = [s1, s2, 3, 4]
        q = [1] * 5
        q[r] = 0
        for R in Rs:
            Ar, Ai = zeros(5), zeros(5)
            for a in range(4):
                for b in range(4):
                    Ar[coords[a]][coords[b]] = int(R[a][b][0] * L)
                    Ai[coords[a]][coords[b]] = int(R[a][b][1] * L)
            Ar[r][r] = int(R[0][0][0] * L)
            fam.add(Ar, Ai, q)
            thetas.append(Ar[0][0])
    name = "d=5"
    fam.validate(name)
    Tp = fam.realised(name)
    n = len(fam.A)
    ok = True
    for i in range(n):
        for j in range(n):
            g = tr_prod_re(fam.A[i], fam.A[j])
            # 4 H_ij = <A_i, A_j> - theta(A_i) theta(A_j), theta(A) = A_00, and Tp = 2 L^2 LQ H = 4 L^2 H
            ok = ok and Tp[i][j] == g - thetas[i] * thetas[j]
    check("d=5: 4 H_ij = Tr(A_i A_j) - theta(A_i) theta(A_j) for all pairs (H is a Gram matrix)", ok, True)
    check("d=5: dim span{Q_0, Q_1, Q_2} = 3, so rank H <= 22", fam.dim_VQ(), 3)
    certify_rank(name, Tp, fam.group, [22], 22)


# ---------------------------------------------------------------- F: case analysis

def traces(size, covering):
    b = size - 2 if covering else size
    return [t for t in range(-b, b + 1) if (t - size) % 2 == 0]


def covering_points(d, sizes, c1, c2):
    """Points of a line (values per line class) where classes c1 and c2 meet with a
    positive common value, and the block data (classes, value, trace) of each
    possible setting there.  Only for at most three classes."""
    m = len(sizes)
    others = [c for c in range(m) if c not in (c1, c2)]
    s = sizes[c1] + sizes[c2]
    pts = {}

    def put(vals, blocks):
        pts.setdefault(tuple(vals[c] for c in range(m)), []).append(blocks)

    if not others:
        lam = Fr(2, d)
        for t in traces(d, True):
            if lam * t == 0:
                put({c1: lam, c2: lam}, [((c1, c2), lam, t)])
        return pts
    assert len(others) == 1
    o = others[0]
    r = sizes[o]
    # the third class at the same value: one block of size d
    for t in traces(d, True):
        if Fr(2, d) * t == 0:
            put({c: Fr(2, d) for c in range(m)}, [((0, 1, 2), Fr(2, d), t)])
    # the third class at value 0
    lam = Fr(2, s)
    if 0 in traces(s, True):
        put({c1: lam, c2: lam, o: Fr(0)}, [((c1, c2), lam, 0)])
    # the third class positive with a different value
    for ts in traces(s, True):
        for tr in traces(r, False):
            det = s * tr - r * ts
            if det == 0:
                assert ts == 0 and tr == 0, "one-parameter family not handled"
                continue
            lam, mu = Fr(2 * tr, det), Fr(-2 * ts, det)
            if lam > 0 and mu > 0 and lam != mu:
                put({c1: lam, c2: lam, o: mu}, [((c1, c2), lam, ts), ((o,), mu, tr)])
    return pts


def collinear(P):
    P = [list(x) for x in dict.fromkeys(P)]
    if len(P) < 2:
        return None
    a = P[0]
    v = [x - y for x, y in zip(P[1], a)]
    for b in P[2:]:
        w = [x - y for x, y in zip(b, a)]
        if any(v[i] * w[j] - v[j] * w[i] != 0 for i in range(3) for j in range(3)):
            return False
    return True


def pair_excluded(sizes, coords, VQ, blocks, c1, c2):
    """True if no setting with these blocks can have a nonzero entry between c1 and c2:
    its diagonal must be orthogonal to V_Q and have the block traces; an entry of
    absolute value 1 on the diagonal of an involution kills its row."""
    d = sum(sizes)
    eqs = [(v, 0) for v in VQ]
    for cls, val, t in blocks:
        co = [0] * d
        for c in cls:
            for k in coords[c]:
                co[k] = 1
        eqs.append((co, t))
    sol = solve_affine(eqs, d)
    if sol is None:
        return True
    x0, null = sol
    forced = {k: x0[k] for k in range(d) if all(v[k] == 0 for v in null)}
    if any(abs(x) > 1 for x in forced.values()):
        return True
    return any(all(k in forced and abs(forced[k]) == 1 for k in coords[c]) for c in (c1, c2))


def analyse_type(d, sizes):
    """Return (list of candidate points per cross pair, number of collinear choices,
    number of collinear choices not excluded)."""
    m = len(sizes)
    coords, st = [], 0
    for c in sizes:
        coords.append(list(range(st, st + c)))
        st += c
    pairs = list(combinations(range(m), 2))
    cand = {pr: covering_points(d, sizes, *pr) for pr in pairs}
    if any(not cand[pr] for pr in pairs):
        return cand, 0, 0
    ncol = nfree = 0
    for choice in product(*[list(cand[pr].keys()) for pr in pairs]):
        col = collinear(choice)
        assert col is not None
        if not col:
            continue
        ncol += 1
        distinct = list(dict.fromkeys(choice))
        VQ = [[P[c] for c in range(m) for _ in coords[c]] for P in distinct[:2]]
        excluded = False
        for pr, P in zip(pairs, choice):
            if all(pair_excluded(sizes, coords, VQ, b, pr[0], pr[1]) for b in cand[pr][P]):
                excluded = True
        if not excluded:
            nfree += 1
    return cand, ncol, nfree


def section_F():
    print("# F. Case analysis with commuting Q's on a line")
    pts = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    check("d=3: diag(1,1,0), diag(1,0,1), diag(0,1,1) are not collinear", collinear(pts), False)
    for sizes in ((2, 1), (1, 1, 1)):
        cand, ncol, nfree = analyse_type(3, sizes)
        if len(sizes) == 3:
            check("d=3, classes of equal f_k of sizes %s: every pair is covered only at diag(1,1,0), diag(1,0,1) or diag(0,1,1)" % (sizes,),
                  sorted(k for v in cand.values() for k in v),
                  [(0, 1, 1), (1, 0, 1), (1, 1, 0)])
        check("d=3, classes of equal f_k of sizes %s: no admissible line (rank 7 is impossible)" % (sizes,), nfree, 0)
    h = Fr(1, 2)
    expect = {
        (4, 1): {(0, 1): []},
        (3, 2): {(0, 1): []},
        (2, 2, 1): {(0, 1): [(Fr(1, 3), Fr(1, 3), Fr(2, 3)), (h, h, 0)],
                    (0, 2): [(h, Fr(1, 4), h)],
                    (1, 2): [(Fr(1, 4), h, h)]},
        (3, 1, 1): {(0, 1): [(Fr(1, 3), Fr(1, 3), Fr(2, 3)), (h, h, 0)],
                    (0, 2): [(Fr(1, 3), Fr(2, 3), Fr(1, 3)), (h, 0, h)],
                    (1, 2): [(0, 1, 1)]},
    }
    ncol_expect = {(4, 1): 0, (3, 2): 0, (2, 2, 1): 0, (3, 1, 1): 2}
    for sizes in ((4, 1), (3, 2), (2, 2, 1), (3, 1, 1)):
        cand, ncol, nfree = analyse_type(5, sizes)
        got = {pr: sorted(v.keys()) for pr, v in cand.items()}
        want = {pr: sorted(tuple(Fr(x) for x in P) for P in v) for pr, v in expect[sizes].items()}
        check("d=5, classes of equal f_k of sizes %s: meeting points where a pair can be covered" % (sizes,), got, want)
        check("d=5, classes of equal f_k of sizes %s: number of lines through one meeting point of every pair"
              % (sizes,), ncol, ncol_expect[sizes])
        check("d=5, classes of equal f_k of sizes %s: no admissible line remains" % (sizes,), nfree, 0)


# ---------------------------------------------------------------- G: least dimensions

def section_G():
    print("# G. Least dimensions (Corollary 6)")
    # M(1) = 0: no setting exists in dimension 1.  M(5) is 22 or 23; both give the same rows.
    for M5 in (22, 23):
        M = {1: 0, 2: 3, 3: 6, 4: 15, 5: M5, 6: 35}
        rows = []
        for n in range(1, 9):
            lo = min(dd for dd in M if M[dd] >= n)
            hi = max(2, -(-(n + 1) // 2))
            rows.append((n, lo, hi))
        check("least dimension brackets for n = 1..8 with M(5) = %d" % M5, rows,
              [(1, 2, 2), (2, 2, 2), (3, 2, 2), (4, 3, 3), (5, 3, 3), (6, 3, 4), (7, 4, 4), (8, 4, 5)])
    check("the sphere family needs d >= 2 and 2d - 1 >= n: d = max(2, ceil((n+1)/2)) is the least such d, "
          "n = 1..40",
          all(max(2, -(-(n + 1) // 2)) == min(dd for dd in range(2, 50) if 2 * dd - 1 >= n) for n in range(1, 41)),
          True)


def main():
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    section_F()
    section_G()
    print("%d checks, %d failures" % (N_CHECKS, N_FAIL))
    sys.exit(1 if N_FAIL else 0)


if __name__ == "__main__":
    main()
