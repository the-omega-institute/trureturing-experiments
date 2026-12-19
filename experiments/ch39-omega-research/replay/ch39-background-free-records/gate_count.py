#!/usr/bin/env python3
"""The gate-count law for Hurwitz gates: exhaustive search over all short gate words.

Setting as in register_pairs.py.  Cells 1, 2 are the recorded pair (up up), cells 3..2+2m
the register, blank in m singlets on (3, 4), (5, 6), ...  A word has L_D gates g(-1) on
(1, 2, a) (D gates, a in the register) and L_H Hurwitz gates g(x) on register triples
(x one of the 23 Hurwitz units other than 1), L = L_D + L_H.  For the product U and the
product H of the word's register gates,

    A = (-1)^L_D <up up, H R0 | U | up up, R0> / <R0|R0>.

Claim (hand derivation): 3^L_D 9^L_H A is a nonzero element of Z[sqrt(-2)], so
|A| >= 3^-L_D 9^-L_H, and |A| >= 9^-(L-1) for L >= 2.

 1. exhaustive.m{1,2,3}: every word of length L <= Lmax (meet in the middle, below).  For
    every pair of halves the program asserts that 9^L 2^m A is divisible by 2^m 3^L_D
    (the integrality) and that A != 0, so the claim holds for every word in the range.
    It reports the smallest |A|^2 overall and for each (L_D, L_H); each minimum comes with
    a witness word, which is recomputed from the definition in the k-subset basis.
    For m = 3 the smallest |A| for L = 2, 3, 4, 5 is 9^-1, 9^-2, 9^-3, 9^-4, and the bound
    3^-L_D 9^-L_H is attained at (L_D, L_H) = (2,0), (2,1), (2,2), (2,3), (3,0), (3,1),
    (4,1), (5,0) and missed by a factor 7 at (3,2) and (4,0).  For m = 2 the smallest |A|
    is 3^-L or 3^-(L-1).
 2. brute.m3_L3: every word with (L_D, L_H) = (3, 0) and (2, 1) for m = 3, computed one by
    one from the definition, without meet in the middle, symmetry or reduced coordinates.
 3. witness.m3_L3: the word "Hurwitz gate on (4, 6, 8) with x = (1/2, 1/2, -1/2, 1/2), then
    g(-1) on (1, 2, 3) and on (1, 2, 8)" gives A = 1/81, computed in the full 2^8-dim
    computational basis by separate code, which also checks that each gate is unitary.
 4. witness.m3_L6_to_8: three words for m = 3 with L = 6, 7, 8 (L_D = 2, L_H = L - 2), found
    by a search outside this program.  The program only checks them: every x is a Hurwitz
    unit, every gate acts on three distinct cells and equals one of the gates of the
    exhaustive search, and A = 9^-(L-1) exactly, both by direct_A and in the full 2^8-dim
    basis.  So the bound 9^-(L-1) is attained for L <= 5 (exhaustive) and for L = 6, 7, 8
    (these witnesses).  Whether it is attained for every L is not proved.

Meet in the middle.  A word is split into a left part of a gates and a right part of b
gates ending in a D gate (a word ending in a register gate has the same A as the word
without it).  Left states are pairs (u, w) = (U_left psi0, H_left psi0); right parts are
matrices Y = H_right^dagger K U_right.  States live in the smallest subspaces V_u, V_w
that contain psi0 and are invariant under the gates (found by closure and then verified
exactly: G M = M G_reduced for every gate); coordinates are integers.  Duplicates are
removed; for m = 3 left states are also reduced modulo the 48 relabellings of the register
that keep its pairing.  Products are taken in int64, and in float64 only where every
partial sum is an integer below 2^52 (asserted), so no rounding occurs.

Default run: m = 1 to L = 14, m = 2 to L = 7, m = 3 to L = 5 (about two minutes).
With --full: also m = 2 to L = 9 (about 3 GB of memory; one run had not finished after
about an hour, so these results are unchecked).
Needs numpy.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

import numpy as np

RESULT = {}
FAILED = []
FULL = "--full" in sys.argv


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


# ---------- Z[sqrt(-2)] and the k-subset basis (as in gap_height.py) ----------

def r_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def r_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


class Cells:
    """the states of n cells with k cells down, basis = k-subsets"""

    def __init__(self, n, k):
        self.basis = [frozenset(c) for c in itertools.combinations(range(1, n + 1), k)]
        self.idx = {b: i for i, b in enumerate(self.basis)}
        self.N = len(self.basis)
        self._swap = {}

    def swap(self, a, b):
        key = (min(a, b), max(a, b))
        if key not in self._swap:
            f = lambda c: b if c == a else a if c == b else c
            self._swap[key] = [self.idx[frozenset(f(c) for c in s)] for s in self.basis]
        return self._swap[key]

    def gate(self, a, b, c, x):
        """3 g(x) on cells a, b, c for a Hurwitz unit x (integer coefficients)"""
        x0, x1, x2, x3 = x
        assert x0 * x0 + x1 * x1 + x2 * x2 + x3 * x3 == 1
        s = x1 + x2 + x3
        co = [1 + 2 * x0, 1 - x0 - s, 1 - x0 + s, -(x1 - x2), -(x2 - x3), -(x3 - x1)]
        assert all(Fr(t).denominator == 1 for t in co)
        co = [int(t) for t in co]
        Sab, Sbc, Sca = self.swap(a, b), self.swap(b, c), self.swap(c, a)
        C = [Sab[Sbc[i]] for i in range(self.N)]
        Ci = [Sbc[Sab[i]] for i in range(self.N)]
        Id = list(range(self.N))
        return [((co[0], 0), Id), ((co[1], 0), C), ((co[2], 0), Ci),
                ((0, co[3]), Sab), ((0, co[4]), Sbc), ((0, co[5]), Sca)]

    def apply(self, g, x):
        y = [(0, 0)] * self.N
        for c, p in g:
            if c != (0, 0):
                for i in range(self.N):
                    if x[i] != (0, 0):
                        y[p[i]] = r_add(y[p[i]], r_mul(c, x[i]))
        return y

    def blank(self, pairs):
        x = [(0, 0)] * self.N
        for signs in itertools.product((0, 1), repeat=len(pairs)):
            x[self.idx[frozenset(p[b] for p, b in zip(pairs, signs))]] = ((-1) ** sum(signs), 0)
        return x

    def herm(self, u, v):
        s = (0, 0)
        for a, b in zip(u, v):
            if a != (0, 0) and b != (0, 0):
                s = r_add(s, r_mul((a[0], -a[1]), b))
        return s


half = Fr(1, 2)
HURWITZ = [tuple(Fr(s) * half for s in sg) for sg in itertools.product((1, -1), repeat=4)]
HURWITZ += [tuple(Fr(s) * (i == j) for j in range(4)) for i in range(4) for s in (1, -1) if (i, s) != (0, 1)]
MINUS = (Fr(-1), Fr(0), Fr(0), Fr(0))


def xstr(x):
    return "(" + ",".join(str(t) for t in x) + ")"


def direct_A(m, gates, word):
    """A from the definition in the k-subset basis: (p, q, den) with A = (p + q sqrt(-2))/den"""
    n = 2 + 2 * m
    sp = Cells(n, m)
    start = sp.blank([(3 + 2 * i, 4 + 2 * i) for i in range(m)])
    u = w = start
    for gi in word:
        kind, cells, x = gates[gi]
        g = sp.gate(*cells, x)
        u = sp.apply(g, u)
        if kind == "H":
            w = sp.apply(g, w)
    s = sp.herm(w, u)
    LD = sum(gates[g][0] == "D" for g in word)
    sign = (-1) ** LD
    den = 3 ** (len(word) + len(word) - LD) * 2 ** m        # u scaled by 3^L, w by 3^L_H
    t = math.gcd(math.gcd(s[0], s[1]), den)
    return (sign * s[0] // t, sign * s[1] // t, den // t)


# ---------- exact linear algebra helpers ----------

def solve_frac(A, B):
    """A (d x d) Fractions, B (d x k) -> A^-1 B exactly"""
    d = len(A)
    M = [list(A[i]) + list(B[i]) for i in range(d)]
    for c in range(d):
        p = next(r for r in range(c, d) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [t / pv for t in M[c]]
        for r in range(d):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[d:] for row in M]


def rank_frac(rows):
    rows = [[Fr(int(t)) for t in r] for r in rows]
    rank = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        p = next((r for r in range(rank, len(rows)) if rows[r][c] != 0), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        for r in range(len(rows)):
            if r != rank and rows[r][c] != 0:
                f = rows[r][c] / rows[rank][c]
                rows[r] = [a - f * b for a, b in zip(rows[r], rows[rank])]
        rank += 1
    return rank


def coords(B):
    """rows R with B[R] invertible and M = B B[R]^-1 integral (local search on R)"""
    N, d = B.shape
    Bfr = [[Fr(int(t)) for t in row] for row in B]

    def evalR(R):
        A = [[Bfr[r][i] for r in R] for i in range(d)]               # (B[R])^T
        if np.linalg.matrix_rank(np.array([[float(t) for t in row] for row in A])) < d:
            return None
        Bt = [[Bfr[r][i] for r in range(N)] for i in range(d)]
        try:
            Mt = solve_frac(A, Bt)
        except StopIteration:
            return None
        D = 1
        for row in Mt:
            for t in row:
                D = D * t.denominator // math.gcd(D, t.denominator)
        return D, Mt
    R, rows = [], []
    for r in range(N):
        if np.linalg.matrix_rank(np.array(rows + [B[r]], dtype=float)) > len(rows):
            rows.append(B[r])
            R.append(r)
        if len(R) == d:
            break
    D, Mt = evalR(R)
    for _ in range(3):
        if D == 1:
            break
        improved = False
        for pos in range(d):
            for r in range(N):
                if r in R:
                    continue
                R2 = sorted(R[:pos] + [r] + R[pos + 1:])
                e = evalR(R2)
                if e and e[0] < D:
                    R, (D, Mt) = R2, e
                    improved = True
        if not improved:
            break
    assert D == 1, "no integral coordinates"
    MD = np.array([[int(Mt[j][i]) for j in range(d)] for i in range(N)], dtype=np.int64)
    return R, MD


class Setup:
    def __init__(self, m):
        self.m = m
        self.n = n = 2 + 2 * m
        self.sp = sp = Cells(n, m)
        self.N = N = sp.N
        self.pairs = [(3 + 2 * i, 4 + 2 * i) for i in range(m)]
        reg = list(range(3, n + 1))
        self.gates = [("D", (1, 2, a), MINUS) for a in reg]
        self.gates += [("H", tr, x) for tr in itertools.combinations(reg, 3) for x in HURWITZ]
        self.isD = np.array([k == "D" for k, _, _ in self.gates])
        self.Didx = np.nonzero(self.isD)[0]
        self.Hidx = np.nonzero(~self.isD)[0]
        ng = len(self.gates)
        self.G0 = np.zeros((ng, N, N), np.int64)
        self.G1 = np.zeros((ng, N, N), np.int64)
        for gi, (k, c, x) in enumerate(self.gates):
            for (c0, c1), p in sp.gate(*c, x):
                for i in range(N):
                    self.G0[gi, p[i], i] += c0
                    self.G1[gi, p[i], i] += c1
        self.psi0 = np.array([t[0] for t in sp.blank(self.pairs)], np.int64)
        self.Ru, self.Mu = coords(self.closure(range(ng)))
        self.Rw, self.Mw = coords(self.closure(self.Hidx))
        self.reduce()

    def closure(self, kinds):
        """span of psi0 under the gates (real and sqrt(-2) parts apart); membership is tested
        in float, the invariance of the result is verified exactly in reduce()"""
        basis = [self.psi0.copy()]
        Q = [self.psi0 / np.linalg.norm(self.psi0)]
        frontier = [self.psi0.copy()]
        while frontier:
            nxt = []
            for v in frontier:
                for gi in kinds:
                    for w in (self.G0[gi] @ v, self.G1[gi] @ v):
                        if not w.any():
                            continue
                        r = w.astype(float)
                        for q in Q:
                            r = r - (q @ r) * q
                        if np.linalg.norm(r) > 1e-8 * np.linalg.norm(w):
                            g = int(np.gcd.reduce(np.abs(w)))
                            w = w // g
                            basis.append(w)
                            nxt.append(w)
                            Q.append(r / np.linalg.norm(r))
            frontier = nxt
        B = np.array(basis, dtype=np.int64).T
        assert rank_frac([list(map(int, row)) for row in B.T]) == B.shape[1]
        return B

    def reduce(self):
        Mu, Mw = self.Mu, self.Mw
        ng = len(self.gates)
        self.du, self.dw = Mu.shape[1], Mw.shape[1]
        self.Gu0 = np.einsum("gij,jk->gik", self.G0[:, self.Ru, :], Mu)
        self.Gu1 = np.einsum("gij,jk->gik", self.G1[:, self.Ru, :], Mu)
        self.Gw0 = np.zeros((ng, self.dw, self.dw), np.int64)
        self.Gw1 = np.zeros((ng, self.dw, self.dw), np.int64)
        for gi in range(ng):
            assert (self.G0[gi] @ Mu == Mu @ self.Gu0[gi]).all() and (self.G1[gi] @ Mu == Mu @ self.Gu1[gi]).all()
            if self.isD[gi]:
                self.Gw0[gi] = 3 * np.eye(self.dw, dtype=np.int64)    # w is not touched by D gates; keep the scale 3
            else:
                self.Gw0[gi] = self.G0[gi][self.Rw, :] @ Mw
                self.Gw1[gi] = self.G1[gi][self.Rw, :] @ Mw
                assert (self.G0[gi] @ Mw == Mw @ self.Gw0[gi]).all() and (self.G1[gi] @ Mw == Mw @ self.Gw1[gi]).all()
        self.K = Mw.T @ Mu
        self.psi_u = self.psi0[self.Ru]
        self.psi_w = self.psi0[self.Rw]
        assert (Mu @ self.psi_u == self.psi0).all() and (Mw @ self.psi_w == self.psi0).all()
        assert self.psi_w @ self.K @ self.psi_u == 2 ** self.m
        # relabellings of the register that keep the pairing, in reduced coordinates
        self.syms = []
        for pp in itertools.permutations(range(self.m)):
            for flips in itertools.product((0, 1), repeat=self.m):
                sig = {}
                for i, j in enumerate(pp):
                    a, b = self.pairs[i]
                    c, d = self.pairs[j]
                    if flips[i]:
                        c, d = d, c
                    sig[a], sig[b] = c, d
                P = np.array([self.sp.idx[frozenset(sig.get(c, c) for c in s)] for s in self.sp.basis])
                PMu = np.zeros_like(Mu)
                PMu[P] = Mu
                PMw = np.zeros_like(Mw)
                PMw[P] = Mw
                Su, Sw = PMu[self.Ru], PMw[self.Rw]
                assert (Mu @ Su == PMu).all() and (Mw @ Sw == PMw).all()
                self.syms.append((sig, Su, Sw, P))
        table = {(self.G0[gi].tobytes(), self.G1[gi].tobytes()): gi for gi in range(ng)}
        self.gate_perm = []
        for sig, Su, Sw, P in self.syms:
            Pm = np.zeros((self.N, self.N), np.int64)
            Pm[P, np.arange(self.N)] = 1
            self.gate_perm.append([table[((Pm @ self.G0[gi] @ Pm.T).tobytes(), (Pm @ self.G1[gi] @ Pm.T).tobytes())]
                                   for gi in range(ng)])


# ---------- breadth-first levels with exact deduplication ----------
BIG = np.int64(2 ** 62)


def sign_normalise(flat):
    nz = flat != 0
    first = np.argmax(nz, axis=1)
    v = flat[np.arange(flat.shape[0]), first]
    return flat * np.where(v < 0, -1, 1).astype(np.int64)[:, None]


def dedup(arr):
    arr = np.ascontiguousarray(arr)
    keys = arr.view(np.dtype((np.void, arr.dtype.itemsize * arr.shape[1]))).ravel()
    _, first = np.unique(keys, return_index=True)
    return first


def canon_sym(S, flat, cu, cw):
    K = flat.shape[0]
    nu, nw = S.du * cu, S.dw * cw
    u0 = flat[:, :nu].reshape(K, S.du, cu)
    u1 = flat[:, nu:2 * nu].reshape(K, S.du, cu)
    w0 = flat[:, 2 * nu:2 * nu + nw].reshape(K, S.dw, cw)
    w1 = flat[:, 2 * nu + nw:].reshape(K, S.dw, cw)
    imgs = []
    for sig, Su, Sw, P in S.syms:
        a = np.concatenate([np.einsum("ij,kjc->kic", Su, u0).reshape(K, -1),
                            np.einsum("ij,kjc->kic", Su, u1).reshape(K, -1),
                            np.einsum("ij,kjc->kic", Sw, w0).reshape(K, -1),
                            np.einsum("ij,kjc->kic", Sw, w1).reshape(K, -1)], axis=1)
        imgs.append(sign_normalise(a))
    img = np.stack(imgs, axis=1)
    mask = np.ones(img.shape[:2], bool)
    for c in range(img.shape[2]):
        col = img[:, :, c]
        mn = np.where(mask, col, BIG).min(axis=1)
        mask &= col == mn[:, None]
        if (mask.sum(axis=1) == 1).all():
            break
    which = np.argmax(mask, axis=1)
    return img[np.arange(K), which], which


class Level:
    pass


def bfs(S, depth, kind, use_sym=False):
    du, dw = S.du, S.dw
    if kind == "left":
        cu = cw = 1
        U0, W0 = S.psi_u.reshape(1, du, 1), S.psi_w.reshape(1, dw, 1)
    else:
        cu, cw = du, dw
        U0, W0 = np.eye(du, dtype=np.int64)[None], np.eye(dw, dtype=np.int64)[None]
    nu, nw = du * cu, dw * cw
    lv = Level()
    lv.flat = np.concatenate([U0.reshape(1, -1), np.zeros((1, nu), np.int64),
                              W0.reshape(1, -1), np.zeros((1, nw), np.int64)], axis=1)
    lv.nD = np.zeros(1, np.int64)
    lv.parent, lv.gate, lv.sym = np.full(1, -1), np.full(1, -1), np.zeros(1, np.int64)
    levels = [lv]
    ng = len(S.gates)
    for j in range(1, depth + 1):
        prev = levels[-1]
        K = prev.flat.shape[0]
        u0 = prev.flat[:, :nu].reshape(K, du, cu)
        u1 = prev.flat[:, nu:2 * nu].reshape(K, du, cu)
        w0 = prev.flat[:, 2 * nu:2 * nu + nw].reshape(K, dw, cw)
        w1 = prev.flat[:, 2 * nu + nw:].reshape(K, dw, cw)
        keys, nDs, par, gat, syms = [], [], [], [], []
        lim = max(10000, int(1.2e9 // (8 * (prev.flat.shape[1] + 1))))
        mu = max(int(np.abs(u0).max()), int(np.abs(u1).max()))
        mw = max(int(np.abs(w0).max()), int(np.abs(w1).max()))
        for gi in range(ng):
            A0, A1, B0, B1 = S.Gu0[gi], S.Gu1[gi], S.Gw0[gi], S.Gw1[gi]
            # before the products: every entry of a, b, c, d is at most (row sum of |G0| + 2 row sum of |G1|)
            # times the largest input entry, so int64 cannot overflow
            ru = int((np.abs(A0).sum(1) + 2 * np.abs(A1).sum(1)).max())
            rw = int((np.abs(B0).sum(1) + 2 * np.abs(B1).sum(1)).max())
            assert ru * mu < 2 ** 62 and rw * mw < 2 ** 62
            a = np.einsum("ij,kjc->kic", A0, u0) - 2 * np.einsum("ij,kjc->kic", A1, u1)
            b = np.einsum("ij,kjc->kic", A0, u1) + np.einsum("ij,kjc->kic", A1, u0)
            c = np.einsum("ij,kjc->kic", B0, w0) - 2 * np.einsum("ij,kjc->kic", B1, w1)
            d = np.einsum("ij,kjc->kic", B0, w1) + np.einsum("ij,kjc->kic", B1, w0)
            f = np.concatenate([a.reshape(K, -1), b.reshape(K, -1), c.reshape(K, -1), d.reshape(K, -1)], axis=1)
            if use_sym:
                f, sy = canon_sym(S, f, cu, cw)
            else:
                f, sy = sign_normalise(f), np.zeros(K, np.int64)
            keys.append(f)
            nDs.append(prev.nD + int(S.isD[gi]))
            par.append(np.arange(K))
            gat.append(np.full(K, gi))
            syms.append(sy)
            if sum(x.shape[0] for x in keys) > lim or gi == ng - 1:
                F, Dn = np.concatenate(keys), np.concatenate(nDs)
                Pa, Ga, Sy = np.concatenate(par), np.concatenate(gat), np.concatenate(syms)
                first = dedup(np.concatenate([F, Dn[:, None]], axis=1))
                keys, nDs, par, gat, syms = [F[first]], [Dn[first]], [Pa[first]], [Ga[first]], [Sy[first]]
        lv = Level()
        lv.flat, lv.nD, lv.parent, lv.gate, lv.sym = keys[0], nDs[0], par[0], gat[0], syms[0]
        levels.append(lv)
    return levels, (du, dw, cu, cw)


def word_of(S, levels, j, i):
    if j == 0:
        return []
    lv = levels[j]
    w = word_of(S, levels, j - 1, int(lv.parent[i])) + [int(lv.gate[i])]
    s = int(lv.sym[i])
    if s:
        w = [S.gate_perm[s][g] for g in w]
    return w


def left_pairs(lv, info):
    du, dw, cu, cw = info
    K = lv.flat.shape[0]
    u0, u1 = lv.flat[:, :du], lv.flat[:, du:2 * du]
    w0, w1 = lv.flat[:, 2 * du:2 * du + dw], lv.flat[:, 2 * du + dw:]
    t0 = (w0[:, :, None] * u0[:, None, :] + 2 * w1[:, :, None] * u1[:, None, :]).reshape(K, -1)
    t1 = (w0[:, :, None] * u1[:, None, :] - w1[:, :, None] * u0[:, None, :]).reshape(K, -1)
    T = np.concatenate([t0, t1], axis=1)
    first = dedup(np.concatenate([T, lv.nD[:, None]], axis=1))
    return T[first], lv.nD[first], first


def right_Y(S, lv, info):
    du, dw, cu, cw = info
    K = lv.flat.shape[0]
    nu, nw = du * du, dw * dw
    u0, u1 = lv.flat[:, :nu].reshape(K, du, du), lv.flat[:, nu:2 * nu].reshape(K, du, du)
    w0, w1 = lv.flat[:, 2 * nu:2 * nu + nw].reshape(K, dw, dw), lv.flat[:, 2 * nu + nw:].reshape(K, dw, dw)
    Ys, nDs, src, dg = [], [], [], []
    for gi in S.Didx:
        a = np.einsum("ij,kjc->kic", S.Gu0[gi], u0) - 2 * np.einsum("ij,kjc->kic", S.Gu1[gi], u1)
        b = np.einsum("ij,kjc->kic", S.Gu0[gi], u1) + np.einsum("ij,kjc->kic", S.Gu1[gi], u0)
        c, d = 3 * w0, 3 * w1
        Ka, Kb = np.einsum("ij,kjc->kic", S.K, a), np.einsum("ij,kjc->kic", S.K, b)
        Y0 = np.einsum("kji,kjl->kil", c, Ka) + 2 * np.einsum("kji,kjl->kil", d, Kb)
        Y1 = np.einsum("kji,kjl->kil", c, Kb) - np.einsum("kji,kjl->kil", d, Ka)
        Ys.append(np.concatenate([Y0.reshape(K, -1), Y1.reshape(K, -1)], axis=1))
        nDs.append(lv.nD + 1)
        src.append(np.arange(K))
        dg.append(np.full(K, gi))
    Y, nD = sign_normalise(np.concatenate(Ys)), np.concatenate(nDs)
    src, dg = np.concatenate(src), np.concatenate(dg)
    first = dedup(np.concatenate([Y, nD[:, None]], axis=1))
    return Y[first], nD[first], src[first], dg[first]


def pair_minima(S, T, nDl, Y, nDr):
    """for all pairs: s = sum t Y = 9^L 2^m A (up to sign); assert 2^m 3^L_D | s and s != 0;
    returns min of |s/(2^m 3^L_D)|^2 per (dl, dr) with the pair attaining it"""
    d = T.shape[1] // 2
    t0, t1 = T[:, :d], T[:, d:]
    y0, y1 = Y[:, :d], Y[:, d:]
    bound = int((np.abs(t0).sum(1) + 2 * np.abs(t1).sum(1)).max()) * int(max(np.abs(y0).max(), np.abs(y1).max()))
    assert bound < 2 ** 52
    Lf = np.concatenate([t0, t1], axis=1).astype(np.float64)
    Rp = np.concatenate([y0, -2 * y1], axis=1).astype(np.float64).T.copy()
    Rq = np.concatenate([y1, y0], axis=1).astype(np.float64).T.copy()
    order = np.argsort(nDr, kind="stable")
    Rp, Rq, nDr_s = Rp[:, order], Rq[:, order], nDr[order]
    drs, starts = np.unique(nDr_s, return_index=True)
    nr = Rp.shape[1]
    best = {}
    chunk = max(1, int(3e7 // max(nr, 1)))
    pairs = 0
    for s in range(0, Lf.shape[0], chunk):
        blk = Lf[s:s + chunk]
        p = (blk @ Rp).astype(np.int64)
        q = (blk @ Rq).astype(np.int64)
        dls = nDl[s:s + chunk]
        colpow = 3 ** nDr_s.astype(np.int64)
        for dl in np.unique(dls):
            rows = np.nonzero(dls == dl)[0]
            div = (2 ** S.m) * (3 ** int(dl)) * colpow
            Pq, Qq = p[rows], q[rows]
            assert not (Pq % div).any() and not (Qq % div).any()       # 3^L_D 9^L_H A in Z[sqrt(-2)]
            Pq, Qq = Pq // div, Qq // div
            assert (Pq.astype(np.float64) ** 2 + 2 * Qq.astype(np.float64) ** 2).max() < 2.0 ** 62
            V = Pq * Pq + 2 * Qq * Qq
            assert V.min() >= 1                                           # A != 0
            pairs += V.size
            colmin = V.min(axis=0)
            gm = np.minimum.reduceat(colmin, starts)
            for k, dr in enumerate(drs):
                key = (int(dl), int(dr))
                if key not in best or gm[k] < best[key][0]:
                    e = starts[k]
                    f = starts[k + 1] if k + 1 < len(starts) else nr
                    sub = V[:, e:f]
                    r, c = np.unravel_index(np.argmin(sub), sub.shape)
                    best[key] = (int(gm[k]), int(s + rows[r]), int(order[e + c]))
    return best, pairs


def exhaustive(m, Lmax, amax, use_sym):
    S = Setup(m)
    left, linfo = bfs(S, amax, "left", use_sym)
    nleft = [lv.flat.shape[0] for lv in left]
    need_b = max(L - min(amax, L - 1) for L in range(1, Lmax + 1)) - 1
    right, rinfo = bfs(S, need_b, "right")
    nright = [lv.flat.shape[0] for lv in right]
    out = {"cells": S.n, "gates": len(S.gates), "dim_V_u": S.du, "dim_V_w": S.dw,
           "left_states_per_level": nleft, "right_states_per_level": nright, "L": {}}
    prev = {}
    pairs_total = 0
    for L in range(1, Lmax + 1):
        opts = [(nleft[a] * nright[L - a - 1] * len(S.Didx), a, L - a)
                for a in range(0, min(amax, L - 1) + 1) if L - a - 1 <= len(right) - 1]
        _, a, b = min(opts)
        T, nDl, lidx = left_pairs(left[a], linfo)
        Y, nDr, ridx, rgate = right_Y(S, right[b - 1], rinfo)
        best, pairs = pair_minima(S, T, nDl, Y, nDr)
        pairs_total += pairs
        groups = {}
        for (dl, dr), (V, li, ri) in best.items():
            LD = dl + dr
            word = word_of(S, left, a, int(lidx[li])) + word_of(S, right, b - 1, int(ridx[ri])) + [int(rgate[ri])]
            A2 = Fr(V, 9 ** LD * 81 ** (L - LD))                       # |A|^2 = V / (9^L_D 81^L_H)
            if (LD, L - LD) not in groups or A2 < groups[(LD, L - LD)][0]:
                groups[(LD, L - LD)] = (A2, word)
        if len(S.Hidx):                                               # m = 1 has no register gates
            for (LD, LH), (A2, word) in prev.items():                 # words ending in a register gate
                if (LD, LH + 1) not in groups or A2 < groups[(LD, LH + 1)][0]:
                    groups[(LD, LH + 1)] = (A2, word + [int(S.Hidx[0])])
            groups[(0, L)] = (Fr(1), [int(S.Hidx[0])] * L)            # register gates only: A = 1
        prev = groups
        rows = []
        overall = None
        for (LD, LH), (A2, word) in sorted(groups.items()):
            p, q, den = direct_A(m, S.gates, word)
            assert Fr(p * p + 2 * q * q, den * den) == A2 and len(word) == L
            assert sum(S.gates[g][0] == "D" for g in word) == LD
            row = {"L_D": LD, "L_H": LH, "min_abs_A_squared": str(A2),
                   "times_9^L_D_81^L_H": str(A2 * 9 ** LD * 81 ** LH),
                   "A": "(%d%+d*sqrt(-2))/%d" % (p, q, den),
                   "word": [[S.gates[g][0], list(S.gates[g][1]), xstr(S.gates[g][2])] for g in word]}
            rows.append(row)
            if overall is None or A2 < overall[0]:
                overall = (A2, row)
        out["L"][str(L)] = {"split": [a, b], "min_abs_A_squared": str(overall[0]),
                            "witness": overall[1], "groups": rows}
    out["pairs_checked"] = pairs_total
    return out


def min_table(res):
    return {L: v["min_abs_A_squared"] for L, v in res["L"].items()}


def group_ratio(res, L, LD):
    for g in res["L"][str(L)]["groups"]:
        if g["L_D"] == LD:
            return Fr(g["times_9^L_D_81^L_H"])
    return None


# ---------- part 1: exhaustive minima ----------
r1 = exhaustive(1, 14, 7, False)
check("exhaustive.m1", True, {"largest_L": 14, "min_abs_A_squared": min_table(r1),
                              "pairs_checked": r1["pairs_checked"]})

r2 = exhaustive(2, 9 if FULL else 7, 5 if FULL else 4, False)
ok = True
for L, v in r2["L"].items():
    A2 = Fr(v["min_abs_A_squared"])
    ok &= A2 in (Fr(1, 9 ** int(L)), Fr(1, 9 ** (int(L) - 1)))
check("exhaustive.m2", ok, {"largest_L": 9 if FULL else 7, "min_abs_A_squared": min_table(r2),
                            "pairs_checked": r2["pairs_checked"], "left_states_per_level": r2["left_states_per_level"]})

r3 = exhaustive(3, 5, 3, True)
ok = all(Fr(r3["L"][str(L)]["min_abs_A_squared"]) == Fr(1, 81 ** (L - 1)) for L in (2, 3, 4, 5))
attained = [(2, 0), (2, 1), (2, 2), (2, 3), (3, 0), (3, 1), (4, 1), (5, 0)]
ok &= all(group_ratio(r3, LD + LH, LD) == 1 for LD, LH in attained)
ok &= group_ratio(r3, 5, 3) == 49 and group_ratio(r3, 4, 4) == 49
table = {}
for L, v in r3["L"].items():
    for g in v["groups"]:
        table["%d,%d" % (g["L_D"], g["L_H"])] = g["times_9^L_D_81^L_H"]
check("exhaustive.m3", ok, {"largest_L": 5, "min_abs_A_squared": min_table(r3),
                            "abs_A_squared_times_9^L_D_81^L_H_by_L_D_L_H": table,
                            "witness_L_3": r3["L"]["3"]["witness"]["word"],
                            "pairs_checked": r3["pairs_checked"], "left_states_per_level": r3["left_states_per_level"]})

# ---------- part 2: plain brute force, m = 3, L = 3 ----------
S3 = Setup(3)
sp = S3.sp
start = sp.blank(S3.pairs)
G = [sp.gate(*c, x) for k, c, x in S3.gates]
ok = True
brute = {}
for LD, LH in ((3, 0), (2, 1)):
    best = None
    count = 0
    for hpos in itertools.combinations(range(3), LH):
        for hs in itertools.product(S3.Hidx, repeat=LH):
            for ds in itertools.product(S3.Didx, repeat=LD):
                hi, di = iter(hs), iter(ds)
                word = [int(next(hi)) if i in hpos else int(next(di)) for i in range(3)]
                u = w = start
                for g in word:
                    u = sp.apply(G[g], u)
                    if not S3.isD[g]:
                        w = sp.apply(G[g], w)
                s = sp.herm(w, u)
                A2 = Fr(s[0] ** 2 + 2 * s[1] ** 2, (3 ** (3 + LH) * 2 ** 3) ** 2)
                ok &= A2 > 0
                count += 1
                if best is None or A2 < best:
                    best = A2
    brute["%d,%d" % (LD, LH)] = {"words": count, "min_abs_A_squared": str(best)}
    ok &= str(best) == next(g["min_abs_A_squared"] for g in r3["L"]["3"]["groups"] if (g["L_D"], g["L_H"]) == (LD, LH))
check("brute.m3_L3", ok, brute)

# ---------- part 3: the witness word in the full computational basis ----------


def fb_gate(state, cells, x):
    a, b, c = cells
    x0, x1, x2, x3 = x
    s = x1 + x2 + x3

    def sw(t, i, j):
        t = list(t)
        t[i - 1], t[j - 1] = t[j - 1], t[i - 1]
        return tuple(t)
    terms = [((1 + 2 * x0, 0), lambda t: t), ((1 - x0 - s, 0), lambda t: sw(sw(t, b, c), a, b)),
             ((1 - x0 + s, 0), lambda t: sw(sw(t, a, b), b, c)),
             ((0, -(x1 - x2)), lambda t: sw(t, a, b)), ((0, -(x2 - x3)), lambda t: sw(t, b, c)),
             ((0, -(x3 - x1)), lambda t: sw(t, c, a))]
    out = {}
    for coef, f in terms:
        coef = (Fr(coef[0]) / 3, Fr(coef[1]) / 3)
        for t, v in state.items():
            k = f(t)
            out[k] = r_add(out.get(k, (Fr(0), Fr(0))), r_mul(coef, v))
    return {k: v for k, v in out.items() if v != (0, 0)}


def fb_inner(w, u):
    tot = (Fr(0), Fr(0))
    for k, v in u.items():
        if k in w:
            tot = r_add(tot, r_mul((w[k][0], -w[k][1]), v))
    return tot


n8 = 8
word = [("H", (4, 6, 8), (half, half, -half, half)), ("D", (1, 2, 3), MINUS), ("D", (1, 2, 8), MINUS)]
ok = True
for kind, cells, x in word:
    imgs = [fb_gate({t: (Fr(1), Fr(0))}, cells, x) for t in itertools.product((0, 1), repeat=n8)]
    ok &= all(fb_inner(imgs[i], imgs[j]) == ((1, 0) if i == j else (0, 0))
              for i in range(len(imgs)) for j in range(i, len(imgs)))
psi = {}
for signs in itertools.product((0, 1), repeat=3):
    bits = [0, 0]
    for sg in signs:
        bits += [0, 1] if sg == 0 else [1, 0]
    psi[tuple(bits)] = (Fr((-1) ** sum(signs)), Fr(0))
u, w = dict(psi), dict(psi)
for kind, cells, x in word:
    u = fb_gate(u, cells, x)
    if kind == "H":
        w = fb_gate(w, cells, x)
a = fb_inner(w, u)
A = (a[0] / 8, a[1] / 8)                                             # (-1)^2 = 1
ok &= A == (Fr(1, 81), 0)
check("witness.m3_L3", ok, {"word": [[k, list(c), xstr(x)] for k, c, x in word], "A": str(A[0]),
                            "gates_unitary_on_2^8_states": True})

# ---------- part 4: witness words for L = 6, 7, 8 (m = 3) ----------
# The words come from a search outside this program; it only checks them.
WITNESSES = {
    6: ([((3, 7, 5), (half, half, half, -half)), ((3, 8, 7), (half, -half, -half, -half)),
         ((3, 5, 6), (-half, half, -half, half)), ((4, 5, 6), (half, -half, half, half))], (3, 4)),
    7: ([((4, 6, 7), (-half, half, half, -half)), ((3, 8, 6), (-half, -half, half, -half)),
         ((4, 7, 6), (0, 0, 0, 1)), ((6, 7, 8), (half, -half, -half, -half)),
         ((3, 6, 7), (half, -half, -half, -half))], (3, 5)),
    8: ([((3, 6, 8), (half, -half, -half, -half)), ((4, 5, 8), (half, -half, -half, -half)),
         ((4, 6, 5), (0, 0, 0, 1)), ((3, 5, 6), (half, half, -half, -half)),
         ((3, 7, 8), (-1, 0, 0, 0)), ((3, 6, 7), (half, half, half, -half))], (3, 4)),
}


def operator(c, x):
    """the action of 3 g(x) on cells c on the 56 basis states of S3"""
    return [tuple(sp.apply(sp.gate(*c, x), [(1, 0) if j == i else (0, 0) for j in range(sp.N)]))
            for i in range(sp.N)]


alphabet = {}
for k, c, x in S3.gates:
    alphabet.setdefault(k + repr(operator(c, x)), (k, c, x))
witnesses = {}
ok = True
for L, (hs, ds) in WITNESSES.items():
    gates = [("H", c, tuple(Fr(t) for t in x)) for c, x in hs] + [("D", (1, 2, a), MINUS) for a in ds]
    for k, c, x in gates:
        ok &= x in HURWITZ and len(set(c)) == 3 and all(3 <= t <= 8 for t in c) == (k == "H")
        ok &= k + repr(operator(c, x)) in alphabet       # the gate is one of the searched gates
    ok &= len(gates) == L and gates[-1][0] == "D"
    A = direct_A(3, gates, list(range(L)))
    ok &= A == (1, 0, 9 ** (L - 1))
    u, w = dict(psi), dict(psi)                          # again in the full 2^8-dim basis
    for kind, cells, x in gates:
        u = fb_gate(u, cells, x)
        if kind == "H":
            w = fb_gate(w, cells, x)
    a = fb_inner(w, u)
    ok &= (a[0] / 8, a[1] / 8) == (Fr(1, 9 ** (L - 1)), 0)   # (-1)^2 = 1
    witnesses[str(L)] = {"word": [[k, list(c), xstr(x)] for k, c, x in gates],
                         "L_D": len(ds), "L_H": len(hs), "A": "%d/%d" % (A[0], A[2])}
check("witness.m3_L6_to_8", ok, witnesses)

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
