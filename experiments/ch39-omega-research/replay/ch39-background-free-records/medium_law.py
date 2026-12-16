#!/usr/bin/env python3
"""The medium law: two D gates on a register pair that is not a perfect singlet.

Setting as in register_pairs.py.  Cells 1, 2 are the recorded pair, the other cells are
the register.  A D gate D_a(z) is g(x) on cells (1, 2, a) with x = (x0; x1, -x1, 0) and
z = x0 - sqrt(-2) x1.  For a register state R and a product U of D gates,

    A = prod(z_j) * <up up, R| U |up up, R> / <R|R>

is the overlap amplitude of the register states that the two branches S12 = +1 and
S12 = -1 leave behind.

Claim (hand derivation; checked here on finite sets).  Let R be invariant under common
rotations and let M = -<sigma_a . sigma_b>/3 = (1 - 2 <S_ab>)/3 be the singlet content
of the register pair (a, b).  Then D_a(z) D_b(z') gives

    A = z z' [(2 + z)(2 + z') - 2 M (1 - z)(1 - z')] / 9.

Two gates g(-1) give A = (1 - 8M)/9, so A = 0 exactly when M = 1/8.

 1. medium.hurwitz_then_two_d_gates: R = H R0, where R0 is three singlet pairs on cells
    3..8 and H is one Hurwitz gate on a register triple (20 triples, 23 units other than
    1).  For each of the 15 register pairs (a, b): the two gates g(-1) (all 6900 cases),
    and one further pair of D gates with rational z, z' per case (6900 more cases).
 2. medium.example_state: on four register cells, R = sqrt(11/32)|ss> + sqrt(21/32)|tt>
    (|ss> two singlets, |tt> the spin-0 state of two triplets) has M = 1/8 on the pair
    (3, 4), and the two gates g(-1) on cells 3 and 4 give A = 0.  The cross terms between
    |ss> and |tt> vanish exactly, so only rational numbers enter.
 3. medium.three_pair_comparisons: seven cells.  The register pair (2, 3) starts in the
    singlet; cells 4, 5, 6 are maximally mixed.  Cell 3 is compared, unread, with cells
    4, 5, 6 in turn (rho -> (rho + S rho S)/2).  After 0, 1, 2, 3 comparisons M is 1, 1/2,
    1/4, 1/8, and the coherence between the triplet block and the singlet of the system
    pair (0, 1) after g(-1) on (0, 1, 2) and on (0, 1, 3) is multiplied by
    (1 - 8M)/9 = -7/9, -1/3, -1/9, 0.  Exact density matrices on 2^7 states.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


# ---------- Z[sqrt(-2)] and Q(sqrt(-2)): (m, n) = m + n sqrt(-2) ----------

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
        """g(x) on cells a, b, c for rational x:
        3 g = (1 + 2 x0) + (1 - x0 - s) C + (1 - x0 + s) C^-1
              - sqrt(-2) [(x1 - x2) S_ab + (x2 - x3) S_bc + (x3 - x1) S_ca]"""
        x0, x1, x2, x3 = x
        assert x0 * x0 + x1 * x1 + x2 * x2 + x3 * x3 == 1
        s = x1 + x2 + x3
        co = [1 + 2 * x0, 1 - x0 - s, 1 - x0 + s, -(x1 - x2), -(x2 - x3), -(x3 - x1)]
        den = 1
        for t in co:
            den = den * Fr(t).denominator // math.gcd(den, Fr(t).denominator)
        co = [int(Fr(t) * den) for t in co]
        Sab, Sbc, Sca = self.swap(a, b), self.swap(b, c), self.swap(c, a)
        C = [Sab[Sbc[i]] for i in range(self.N)]
        Ci = [Sbc[Sab[i]] for i in range(self.N)]
        Id = list(range(self.N))
        return (3 * den, [((co[0], 0), Id), ((co[1], 0), C), ((co[2], 0), Ci),
                          ((0, co[3]), Sab), ((0, co[4]), Sbc), ((0, co[5]), Sca)])

    def apply(self, g, v):
        dg, terms = g
        dv, x = v
        y = [(0, 0)] * self.N
        nz = [i for i in range(self.N) if x[i] != (0, 0)]
        for c, p in terms:
            if c != (0, 0):
                for i in nz:
                    j = p[i]
                    y[j] = r_add(y[j], r_mul(c, x[i]))
        den = dg * dv
        common = den
        for m, n in y:
            common = math.gcd(common, math.gcd(m, n))
        return (den // common, tuple((m // common, n // common) for m, n in y))

    def blank(self, pairs):
        x = [(0, 0)] * self.N
        for signs in itertools.product((0, 1), repeat=len(pairs)):
            x[self.idx[frozenset(p[b] for p, b in zip(pairs, signs))]] = ((-1) ** sum(signs), 0)
        return (1, tuple(x))

    def vector(self, entries):
        """integer vector from {down-set: coefficient}"""
        x = [(0, 0)] * self.N
        for cells, c in entries.items():
            x[self.idx[frozenset(cells)]] = (c, 0)
        return (1, tuple(x))

    def herm(self, u, v):
        """<u|v> as a pair of fractions"""
        s = (0, 0)
        for a, b in zip(u[1], v[1]):
            if a != (0, 0) and b != (0, 0):
                s = r_add(s, r_mul((a[0], -a[1]), b))
        return (Fr(s[0], u[0] * v[0]), Fr(s[1], u[0] * v[0]))

    def permuted(self, p, v):
        dv, x = v
        y = [(0, 0)] * self.N
        for i in range(self.N):
            y[p[i]] = x[i]
        return (dv, tuple(y))


def qdiv(a, b):
    """a / b in Q(sqrt(-2))"""
    n = b[0] * b[0] + 2 * b[1] * b[1]
    c = r_mul(a, (b[0], -b[1]))
    return (Fr(c[0]) / n, Fr(c[1]) / n)


def content(sp, w, a, b):
    """M = (1 - 2 <S_ab>)/3 in the state w; <S_ab> is real"""
    num = sp.herm(w, sp.permuted(sp.swap(a, b), w))
    nrm = sp.herm(w, w)
    assert num[1] == 0 and nrm[1] == 0
    return (1 - 2 * num[0] / nrm[0]) / 3


def two_d_gates(sp, w, a, xa, b, xb):
    """A = z z' <w| D_b D_a |w> / <w|w>"""
    u = sp.apply(sp.gate(1, 2, a, xa), w)
    u = sp.apply(sp.gate(1, 2, b, xb), u)
    z = (xa[0], -xa[1])
    zp = (xb[0], -xb[1])
    return r_mul(r_mul(z, zp), qdiv(sp.herm(w, u), sp.herm(w, w)))


def medium_formula(xa, xb, M):
    z = (xa[0], -xa[1])
    zp = (xb[0], -xb[1])
    first = r_mul((2 + z[0], z[1]), (2 + zp[0], zp[1]))
    second = r_mul((1 - z[0], -z[1]), (1 - zp[0], -zp[1]))
    inner = (first[0] - 2 * M * second[0], first[1] - 2 * M * second[1])
    zz = r_mul(z, zp)
    out = r_mul(zz, inner)
    return (out[0] / 9, out[1] / 9)


half = Fr(1, 2)
HURWITZ = [tuple(Fr(s) * half for s in sg) for sg in itertools.product((1, -1), repeat=4)]
HURWITZ += [tuple(Fr(s) * (i == j) for j in range(4)) for i in range(4) for s in (1, -1) if (i, s) != (0, 1)]
MINUS = (Fr(-1), Fr(0), Fr(0), Fr(0))
# D-gate rays (x0, x1): x = (x0; x1, -x1, 0) with x0^2 + 2 x1^2 = 1
D_PHASES = [(Fr(-1), Fr(0)), (Fr(-1, 3), Fr(-2, 3)), (Fr(-1, 3), Fr(2, 3)), (Fr(1, 3), Fr(2, 3)),
            (Fr(1, 3), Fr(-2, 3)), (Fr(7, 9), Fr(4, 9)), (Fr(-7, 9), Fr(4, 9))]


def d_ray(p):
    return (p[0], p[1], -p[1], Fr(0))


# ---------- part 1: one Hurwitz gate, then two D gates ----------

sp = Cells(8, 3)
R0 = sp.blank([(3, 4), (5, 6), (7, 8)])
reg = list(range(3, 9))
ok = True
cases_minus = 0
cases_general = 0
by_M = {}
for t, (tr, x) in enumerate(itertools.product(itertools.combinations(reg, 3), HURWITZ)):
    w = sp.apply(sp.gate(*tr, x), R0)
    for s, (a, b) in enumerate(itertools.combinations(reg, 2)):
        M = content(sp, w, a, b)
        A = two_d_gates(sp, w, a, MINUS, b, MINUS)
        ok &= A == medium_formula(MINUS, MINUS, M) == ((1 - 8 * M) / 9, 0)
        by_M.setdefault(M, set()).add(A[0])
        cases_minus += 1
        k = (15 * t + s) % 48 + 1                      # one further pair of D gates per case
        xa, xb = d_ray(D_PHASES[k // 7]), d_ray(D_PHASES[k % 7])
        ok &= two_d_gates(sp, w, a, xa, b, xb) == medium_formula(xa, xb, M)
        cases_general += 1
check("medium.hurwitz_then_two_d_gates", ok,
      {"cases_with_two_g(-1)": cases_minus, "cases_with_other_rational_z": cases_general,
       "singlet_contents_and_A": {str(M): sorted(str(v) for v in by_M[M]) for M in sorted(by_M)}})

# ---------- part 2: the example state with M = 1/8 ----------

sp = Cells(6, 2)
ss = sp.blank([(3, 4), (5, 6)])                                     # 2|ss>, norm^2 4
tt = sp.vector({(5, 6): 2, (3, 4): 2, (4, 6): -1, (4, 5): -1, (3, 6): -1, (3, 5): -1})   # 2 sqrt3 |tt>, norm^2 12
ok = sp.herm(ss, ss) == (4, 0) and sp.herm(tt, tt) == (12, 0) and sp.herm(ss, tt) == (0, 0)
S34 = sp.swap(3, 4)
cross_swap = sp.herm(ss, sp.permuted(S34, tt))
M_ss, M_tt = content(sp, ss, 3, 4), content(sp, tt, 3, 4)
M = Fr(11, 32) * M_ss + Fr(21, 32) * M_tt
ok &= cross_swap == (0, 0) and M_ss == 1 and M_tt == Fr(-1, 3) and M == Fr(1, 8)


def bilinear(x, y):
    u = sp.apply(sp.gate(1, 2, 3, MINUS), y)
    u = sp.apply(sp.gate(1, 2, 4, MINUS), u)
    return sp.herm(x, u)                                            # z z' = 1 for two g(-1)


A_ss = qdiv(bilinear(ss, ss), (4, 0))
A_tt = qdiv(bilinear(tt, tt), (12, 0))
A_st, A_ts = bilinear(ss, tt), bilinear(tt, ss)
A = (Fr(11, 32) * A_ss[0] + Fr(21, 32) * A_tt[0], Fr(11, 32) * A_ss[1] + Fr(21, 32) * A_tt[1])
ok &= A_st == (0, 0) and A_ts == (0, 0)
ok &= A_ss == (Fr(-7, 9), 0) and A_tt == (Fr(11, 27), 0) and A == (0, 0)
check("medium.example_state", ok,
      {"M_ss": str(M_ss), "M_tt": str(M_tt), "M": str(M), "A_ss": str(A_ss[0]), "A_tt": str(A_tt[0]),
       "cross_terms": [str(A_st[0]), str(A_ts[0])], "A": str(A[0])})

# ---------- part 3: three unread pair comparisons on seven cells ----------

n = 7
D = 2 ** n


def bit(s, c):
    return (s >> (n - 1 - c)) & 1


def perm_of(cells_map):
    """basis permutation for a permutation of cells: cell c -> cells_map[c]"""
    out = []
    for s in range(D):
        t = 0
        for c in range(n):
            if bit(s, c):
                t |= 1 << (n - 1 - cells_map.get(c, c))
        out.append(t)
    return out


def swap_perm(a, b):
    return perm_of({a: b, b: a})


def gminus(a, b, c):
    """3 g(-1) = -1 + 2 C + 2 C^-1 on cells a, b, c, as [(coefficient, permutation)]"""
    return [(-1, list(range(D))), (2, perm_of({a: b, b: c, c: a})), (2, perm_of({a: c, b: a, c: b}))]


def compose(G, H):
    """G H as a list of (coefficient, permutation); (P Q)[i] = P[Q[i]]"""
    return [(cg * ch, [pg[ph[i]] for i in range(D)]) for cg, pg in G for ch, ph in H]


# system pair (0, 1): psi = |00> + |01> - |10> = |00> + sqrt2 |s>  (0 = up)
psi = [1, 1, -1, 0]
s_vec = [0, 1, -1, 0]                                                # sqrt2 |s>
# register on cells 2..6: (1 - S_23) times the identity on 4, 5, 6 (unnormalised singlet projector)
S23 = swap_perm(2, 3)
rho = {}
for i in range(D):
    for j in range(D):
        x, y = i >> 5, j >> 5
        v = int((i & 31) == (j & 31)) - int((S23[i] & 31) == (j & 31))
        if v and psi[x] and psi[y]:
            rho[(i, j)] = psi[x] * psi[y] * v


def pinch(r, p):
    out = dict(r)
    for (i, j), v in r.items():
        key = (p[i], p[j])
        out[key] = out.get(key, 0) + v
    return {k: v for k, v in out.items() if v}


def trace(r):
    return sum(v for (i, j), v in r.items() if i == j)


def expect_perm(r, p):
    """Tr(rho P) for a real permutation matrix P: P|j> = |p[j]>"""
    return sum(v for (i, j), v in r.items() if p[j] == i)


U = compose(gminus(0, 1, 2), gminus(0, 1, 3))                       # g(-1) on (0,1,3) first, then (0,1,2)
inv = [[0] * D for _ in U]
for k, (c, p) in enumerate(U):
    for i in range(D):
        inv[k][p[i]] = i


def reduced01_after_U(r):
    """Tr_{2..6} (U rho U^T), 4 x 4, unnormalised (scaled by 81)"""
    dense = [[0] * D for _ in range(D)]
    for (i, j), v in r.items():
        dense[i][j] = v
    out = [[0] * 4 for _ in range(4)]
    for x in range(4):
        for y in range(4):
            tot = 0
            for rest in range(32):
                a, b = (x << 5) | rest, (y << 5) | rest
                for k1, (c1, _) in enumerate(U):
                    i = inv[k1][a]
                    row = dense[i]
                    for k2, (c2, _) in enumerate(U):
                        tot += c1 * c2 * row[inv[k2][b]]
            out[x][y] = tot
    return out


def coherence(mat):
    """2 P_t mat s, with 2 P_t = 2 - s s^T (s = sqrt2 |s>)"""
    ms = [sum(mat[x][y] * s_vec[y] for y in range(4)) for x in range(4)]
    proj = sum(s_vec[x] * ms[x] for x in range(4))
    return [2 * ms[x] - s_vec[x] * proj for x in range(4)]


sys_in = [[psi[x] * psi[y] for y in range(4)] for x in range(4)]
c_in = coherence(sys_in)
tr_in = sum(sys_in[x][x] for x in range(4))
rows = []
ok = True
fresh = [None, 4, 5, 6]
for k, f in enumerate(fresh):
    if f is not None:
        rho = pinch(rho, swap_perm(3, f))
    M = (1 - 2 * Fr(expect_perm(rho, S23), trace(rho))) / 3
    out = reduced01_after_U(rho)
    tr_out = sum(out[x][x] for x in range(4))
    c_out = coherence(out)
    # c_out / tr_out = kappa * c_in / tr_in
    ratios = {Fr(c_out[x] * tr_in, tr_out * c_in[x]) for x in range(4) if c_in[x]}
    zero_ok = all(c_out[x] == 0 for x in range(4) if c_in[x] == 0)
    ok &= len(ratios) == 1 and zero_ok
    kappa = ratios.pop()
    ok &= kappa == (1 - 8 * M) / 9
    rows.append({"comparisons": k, "M": str(M), "coherence_factor": str(kappa)})
ok &= [r["M"] for r in rows] == ["1", "1/2", "1/4", "1/8"]
ok &= [r["coherence_factor"] for r in rows] == ["-7/9", "-1/3", "-1/9", "0"]
check("medium.three_pair_comparisons", ok, {"cells": n, "steps": rows})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
