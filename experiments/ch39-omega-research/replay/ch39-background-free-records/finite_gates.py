#!/usr/bin/env python3
"""Exact replay: records on three two-level cells under the 24 Hurwitz gates,
and the two multipliers of the record induced by a third cell.

Arithmetic is exact in the field Q(i, sqrt 3).  An element a + b i + c r + d i r
(r = sqrt 3) is stored as four Fractions.  No floating point is used.
The program prints one JSON object and exits non-zero if any assertion fails.
"""
import json
import sys
from fractions import Fraction as Fr
from itertools import product


class F:
    """Element a + b*i + c*r + d*i*r of Q(i, r), r*r = 3."""

    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fr(a), Fr(b), Fr(c), Fr(d)

    def __add__(self, o):
        o = lift(o)
        return F(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return F(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, o):
        return self + (-lift(o))

    def __rsub__(self, o):
        return lift(o) + (-self)

    def __mul__(self, o):
        o = lift(o)
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = o.a, o.b, o.c, o.d
        return F(
            a1 * a2 - b1 * b2 + 3 * c1 * c2 - 3 * d1 * d2,
            a1 * b2 + b1 * a2 + 3 * c1 * d2 + 3 * d1 * c2,
            a1 * c2 + c1 * a2 - b1 * d2 - d1 * b2,
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2,
        )

    __rmul__ = __mul__

    def conj(self):
        return F(self.a, -self.b, self.c, -self.d)

    def galois(self):
        """The automorphism r -> -r that fixes i."""
        return F(self.a, self.b, -self.c, -self.d)

    def inv(self):
        n = self * self.conj()  # lies in Q(r): n.a + n.c r
        assert n.b == 0 and n.d == 0
        den = n.a * n.a - 3 * n.c * n.c
        assert den != 0
        return self.conj() * F(n.a / den, 0, -n.c / den, 0)

    def __truediv__(self, o):
        return self * lift(o).inv()

    def __eq__(self, o):
        o = lift(o)
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)

    def __hash__(self):
        return hash((self.a, self.b, self.c, self.d))

    def is_zero(self):
        return self.a == 0 and self.b == 0 and self.c == 0 and self.d == 0

    def in_gaussian_rationals(self):
        return self.c == 0 and self.d == 0

    def rational(self):
        assert self.b == 0 and self.c == 0 and self.d == 0, self
        return self.a

    def __repr__(self):
        return f"F({self.a},{self.b},{self.c},{self.d})"


def lift(x):
    return x if isinstance(x, F) else F(x)


ZERO, ONE, I_, R3 = F(0), F(1), F(0, 1), F(0, 0, 1)
W = F(Fr(-1, 2), 0, 0, Fr(1, 2))      # primitive cube root of unity
ZETA = F(Fr(1, 2), 0, 0, Fr(1, 2))    # exp(i pi / 3)


# ---------- matrices as lists of rows ----------
def mat(n, m=None, fill=ZERO):
    m = n if m is None else m
    return [[fill for _ in range(m)] for _ in range(n)]


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    out = []
    for i in range(n):
        row = []
        Ai = [(j, A[i][j]) for j in range(k) if not A[i][j].is_zero()]
        for c in range(m):
            s = ZERO
            for j, aij in Ai:
                b = B[j][c]
                if not b.is_zero():
                    s = s + aij * b
            row.append(s)
        out.append(row)
    return out


def madd(A, B, s=ONE):
    return [[A[i][j] + s * B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def scal(s, A):
    s = lift(s)
    return [[s * x for x in row] for row in A]


def dag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def tr(A):
    s = ZERO
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def meq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def is_zero_mat(A):
    return all(x.is_zero() for row in A for x in row)


def kron(A, B):
    n, m, p, q = len(A), len(A[0]), len(B), len(B[0])
    return [[A[i][j] * B[k][l] for j in range(m) for l in range(q)] for i in range(n) for k in range(p)]


def kron3(A, B, C):
    return kron(kron(A, B), C)


def mv(A, v):
    out = []
    for row in A:
        s = ZERO
        for x, y in zip(row, v):
            if not x.is_zero() and not y.is_zero():
                s = s + x * y
        out.append(s)
    return out


def inner(u, v):
    s = ZERO
    for x, y in zip(u, v):
        if not x.is_zero() and not y.is_zero():
            s = s + x.conj() * y
    return s


def parallel(u, v):
    """Exact test: u and v span the same line (Cauchy-Schwarz equality)."""
    uv = inner(u, v)
    return uv * uv.conj() == inner(u, u) * inner(v, v)


def check(cond, name):
    if not cond:
        print(f"FAILED: {name}", file=sys.stderr)
        sys.exit(1)
    return True


def fr(x):
    x = lift(x).rational()
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


# ---------- the three cells ----------
I2 = eye(2)
SX = [[ZERO, ONE], [ONE, ZERO]]
SY = [[ZERO, -I_], [I_, ZERO]]
SZ = [[ONE, ZERO], [ZERO, -ONE]]
PAULI = [SX, SY, SZ]
I8 = eye(8)


def on(cell, s):
    ops = [I2, I2, I2]
    ops[cell] = s
    return kron3(*ops)


SIG = [[on(c, s) for s in PAULI] for c in range(3)]


def swap(i, j):
    acc = I8
    for k in range(3):
        acc = madd(acc, mm(SIG[i][k], SIG[j][k]))
    return scal(Fr(1, 2), acc)


S12, S23, S31 = swap(0, 1), swap(1, 2), swap(2, 0)
P = scal(Fr(1, 3), madd(madd(S12, S23), S31))
Q = madd(I8, P, -ONE)
X12, X23, X31 = madd(S12, P, -ONE), madd(S23, P, -ONE), madd(S31, P, -ONE)
CYC = mm(S12, S23)
CYCI = dag(CYC)
K = madd(CYC, CYCI, -ONE)
CHI = scal(F(0, 2), K)
DD = madd(X23, X31, -ONE)

out = {}

# ---------- the 24 Hurwitz units and their common gates ----------
half = Fr(1, 2)
UNITS = []
for s in (1, -1):
    for pos in range(4):
        q = [Fr(0)] * 4
        q[pos] = Fr(s)
        UNITS.append(tuple(q))
for signs in product((1, -1), repeat=4):
    UNITS.append(tuple(half * s for s in signs))
check(len(set(UNITS)) == 24, "24 units")


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def su2(q):
    a, b, c, d = q
    m = scal(F(a), I2)
    for coef, s in ((b, SX), (c, SY), (d, SZ)):
        m = madd(m, scal(F(0, -coef), s))
    return m


check(all(qmul(p, q) in set(UNITS) for p in UNITS for q in UNITS), "units closed under product")
SMALL = {q: su2(q) for q in UNITS}
check(all(meq(mm(SMALL[p], SMALL[q]), SMALL[qmul(p, q)]) for p in UNITS[:8] for q in UNITS), "q -> su2(q) multiplicative")
GATE = {q: kron3(SMALL[q], SMALL[q], SMALL[q]) for q in UNITS}
check(all(c.in_gaussian_rationals() for g in GATE.values() for row in g for c in row), "gates have Gaussian rational entries")


def cube_character(q):
    """The homomorphism 2T -> {1, w, w^2} with kernel Q8."""
    if any(x == 0 for x in q):
        return ONE
    sign = 1
    for x in q:
        sign *= 1 if x > 0 else -1
    return W if sign > 0 else W * W


check(all(cube_character(qmul(p, q)) == cube_character(p) * cube_character(q) for p in UNITS for q in UNITS),
      "cube character is a homomorphism")

# characters: V has 2*Re(q); V' = V (x) w; V'' = V (x) w^2
chi_total = [8 * q[0] ** 3 for q in UNITS]  # (2 Re q)^3 on the three cells
out["commutant_dimension_by_characters"] = fr(sum(c * c for c in chi_total) / 24)
check(out["commutant_dimension_by_characters"] == "6", "commutant dimension 6")


def isotypic(character):
    acc = mat(8)
    for q in UNITS:
        acc = madd(acc, GATE[q], character(q).conj())
    return scal(Fr(2, 24), acc)


PV = isotypic(lambda q: F(2 * q[0]))
PV1 = isotypic(lambda q: F(2 * q[0]) * cube_character(q))
PV2 = isotypic(lambda q: F(2 * q[0]) * cube_character(q) * cube_character(q))
check(meq(PV, Q), "V-isotypic projection equals Q")
check(meq(madd(PV1, PV2), P), "V' + V'' projections add to P")
check(meq(mm(PV1, PV1), PV1) and meq(mm(PV2, PV2), PV2) and is_zero_mat(mm(PV1, PV2)), "V', V'' projections")
check(meq([[c.galois() for c in row] for row in PV1], PV2), "Galois map r -> -r exchanges V' and V''")
out["sector_ranks"] = {"V_isotypic": fr(tr(PV)), "V_prime": fr(tr(PV1)), "V_double_prime": fr(tr(PV2))}
check(out["sector_ranks"] == {"V_isotypic": "4", "V_prime": "2", "V_double_prime": "2"}, "ranks 4, 2, 2")

# six independent operators commuting with all 24 gates
SIX = [PV1, PV2, Q, X12, X23, K]
check(all(meq(mm(A, GATE[q]), mm(GATE[q], A)) for A in SIX for q in UNITS), "six operators commute with the gates")


def rank_of(vectors):
    rows = [list(v) for v in vectors]
    rank, col, ncols = 0, 0, len(rows[0])
    while rank < len(rows) and col < ncols:
        piv = next((r for r in range(rank, len(rows)) if not rows[r][col].is_zero()), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = rows[rank][col].inv()
        for r in range(rank + 1, len(rows)):
            if not rows[r][col].is_zero():
                f = rows[r][col] * inv
                rows[r] = [x - f * y for x, y in zip(rows[r], rows[rank])]
        rank += 1
        col += 1
    return rank


out["independent_commuting_operators"] = rank_of([[c for row in A for c in row] for A in SIX])
check(out["independent_commuting_operators"] == 6, "six independent commuting operators")

# ---------- the order-six gate about the axis (1,1,1) ----------
g = (half, half, half, half)
Ug = GATE[g]
powers = [I8]
for _ in range(5):
    powers.append(mm(powers[-1], Ug))
check(meq(mm(powers[3], I8), scal(-1, I8)), "g cubed is -1")


def eigenprojection(lam):
    acc, coef, laminv = mat(8), ONE, lam.inv()
    for k in range(6):
        acc = madd(acc, powers[k], coef)
        coef = coef * laminv
    return scal(Fr(1, 6), acc)


E_plus, E_minus, E_neg = eigenprojection(ZETA), eigenprojection(ZETA.conj()), eigenprojection(F(-1))
out["order_six_gate_eigenspaces"] = {
    name: {"rank": fr(tr(E)), "in_V_isotypic": fr(tr(mm(E, PV))), "in_V_prime": fr(tr(mm(E, PV1))),
           "in_V_double_prime": fr(tr(mm(E, PV2)))}
    for name, E in (("exp(+i pi/3)", E_plus), ("exp(-i pi/3)", E_minus), ("-1", E_neg))
}
check(out["order_six_gate_eigenspaces"]["-1"] == {"rank": "2", "in_V_isotypic": "0", "in_V_prime": "1", "in_V_double_prime": "1"},
      "eigenvalue -1 lives in the spin 3/2 sector only")
for name in ("exp(+i pi/3)", "exp(-i pi/3)"):
    e = out["order_six_gate_eigenspaces"][name]
    check(e["rank"] == "3" and e["in_V_isotypic"] == "2" and {e["in_V_prime"], e["in_V_double_prime"]} == {"0", "1"},
          f"eigenvalue {name}: two dimensions in Q and one in exactly one of V', V''")

# single-cell eigenvectors along (1,1,1)
n_up = [R3 + 1, F(1, 1)]
n_dn = [F(-1, 1), R3 + 1]
ug = SMALL[g]
lam_up = inner(n_up, mv(ug, n_up)) / inner(n_up, n_up)
lam_dn = inner(n_dn, mv(ug, n_dn)) / inner(n_dn, n_dn)
check(mv(ug, n_up) == [lam_up * x for x in n_up] and mv(ug, n_dn) == [lam_dn * x for x in n_dn], "axis eigenvectors")
check({lam_up, lam_dn} == {ZETA, ZETA.conj()} and inner(n_up, n_dn).is_zero(), "axis eigenvalues exp(+-i pi/3)")


def tensor3(a, b, c):
    return [x * y * z for x in a for y in b for z in c]


def one_flipped(flipped, rest, coeffs):
    vecs = [tensor3(*[flipped if k == pos else rest for k in range(3)]) for pos in range(3)]
    return [sum((lift(coeffs[p]) * vecs[p][n] for p in range(3)), ZERO) for n in range(8)]


def seeds(c, t, cp, tp):
    """One line of each orbit.  c, cp: orthogonal vectors with zero sum; t, tp fix the weights."""
    check((lift(c[0]) + c[1] + c[2]).is_zero() and (lift(cp[0]) + cp[1] + cp[2]).is_zero(), "zero-sum coefficients")
    check(sum((lift(x).conj() * lift(y) for x, y in zip(c, cp)), ZERO).is_zero(), "orthogonal relation lines")
    n_c = sum((lift(x) * lift(x).conj() for x in c), ZERO)
    n_cp = sum((lift(x) * lift(x).conj() for x in cp), ZERO)
    check(lift(t) * lift(t).conj() * n_c == 3 and lift(tp) * lift(tp).conj() * n_cp == 3, "equal weights in both sectors")
    wa = one_flipped(n_dn, n_up, [1 + lift(t) * x for x in c])
    wb = one_flipped(n_up, n_dn, [1 + lift(tp) * x for x in cp])
    return wa, wb


COSETS = [(Fr(1), Fr(0), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(0), Fr(1))]
CELL_PERMUTATIONS = {"S12": S12, "S23": S23, "S31": S31, "C": CYC, "C^-1": CYCI}


def analyse(c, t, cp, tp):
    wa, wb = seeds(c, t, cp, tp)
    lines = [mv(GATE[q], wa) for q in COSETS] + [mv(GATE[q], wb) for q in COSETS]
    norms = [inner(v, v) for v in lines]
    res = {}
    res["orthogonal"] = all(inner(lines[i], lines[j]).is_zero() for i in range(8) for j in range(i))
    res["equal_norms"] = all(n == norms[0] for n in norms)
    perms, stab = [], [0] * 8
    permuted = True
    for q in UNITS:
        image = []
        for idx, v in enumerate(lines):
            w = mv(GATE[q], v)
            hits = [j for j in range(8) if parallel(w, lines[j])]
            if len(hits) != 1:
                permuted = False
                break
            image.append(hits[0])
            if hits[0] == idx:
                stab[idx] += 1
        if not permuted:
            break
        perms.append(tuple(image))
    res["permuted_by_all_24_gates"] = permuted
    res["stabilizer_orders"] = stab
    res["gate_orbits"] = sorted(sorted({p[i] for p in perms}) for i in (0, 4))
    res["weight_in_spin_three_halves_sector"] = sorted({fr(inner(v, mv(P, v)) / inner(v, v)) for v in lines})
    res["orbit_A_weight_in_V_prime_and_V_double_prime"] = sorted(
        {(fr(inner(v, mv(PV1, v)) / inner(v, v)), fr(inner(v, mv(PV2, v)) / inner(v, v))) for v in lines[:4]})
    res["orbit_B_weight_in_V_prime_and_V_double_prime"] = sorted(
        {(fr(inner(v, mv(PV1, v)) / inner(v, v)), fr(inner(v, mv(PV2, v)) / inner(v, v))) for v in lines[4:]})
    res["kept_by_cell_permutation"] = {
        name: all(any(parallel(mv(S, v), u) for u in lines) for v in lines) for name, S in CELL_PERMUTATIONS.items()}
    n0 = norms[0].inv()
    proj = [[lines[0][i] * lines[0][j].conj() * n0 for j in range(8)] for i in range(8)]
    check(meq(mm(proj, proj), proj) and tr(proj) == 1, "rank-one projection")
    res["first_projection_has_gaussian_rational_entries"] = all(x.in_gaussian_rationals() for row in proj for x in row)
    return res, lines


FAMILY = {
    "chirality_line": ((1, W, W * W), ONE, (1, W * W, W), ONE),
    "chirality_line_other_phases": ((1, W, W * W), I_, (1, W * W, W), F(Fr(3, 5), Fr(4, 5))),
    "pair_12_line": ((1, 1, -2), F(half, half), (1, -1, 0), R3 * F(half, half)),
}
out["bases_permuted_by_the_24_gates"] = {}
all_lines = {}
for name, params in FAMILY.items():
    res, lines = analyse(*params)
    all_lines[name] = lines
    check(res["orthogonal"] and res["equal_norms"] and res["permuted_by_all_24_gates"], f"{name}: orthogonal basis permuted by the gates")
    check(res["stabilizer_orders"] == [6] * 8 and res["gate_orbits"] == [[0, 1, 2, 3], [4, 5, 6, 7]], f"{name}: two orbits, stabilizers of order six")
    check(res["weight_in_spin_three_halves_sector"] == ["1/2"], f"{name}: weight one half in each sector")
    check(not any(res["kept_by_cell_permutation"].values()), f"{name}: no cell permutation keeps the basis")
    check(not res["first_projection_has_gaussian_rational_entries"], f"{name}: projection needs sqrt 3")
    check({res["orbit_A_weight_in_V_prime_and_V_double_prime"][0], res["orbit_B_weight_in_V_prime_and_V_double_prime"][0]}
          == {("1/2", "0"), ("0", "1/2")}, f"{name}: the two orbits use V' and V'' respectively")
    res["orbit_A_weight_in_V_prime_and_V_double_prime"] = [list(x) for x in res["orbit_A_weight_in_V_prime_and_V_double_prime"]]
    res["orbit_B_weight_in_V_prime_and_V_double_prime"] = [list(x) for x in res["orbit_B_weight_in_V_prime_and_V_double_prime"]]
    out["bases_permuted_by_the_24_gates"][name] = res


def same_set_of_lines(A, B):
    return all(any(parallel(u, v) for v in B) for u in A)


out["different_parameters_give_different_bases"] = [
    not same_set_of_lines(all_lines["chirality_line"], all_lines["chirality_line_other_phases"]),
    not same_set_of_lines(all_lines["chirality_line"], all_lines["pair_12_line"]),
]
check(all(out["different_parameters_give_different_bases"]), "different parameters give different bases")

# the computational basis
comp = [[ONE if i == j else ZERO for i in range(8)] for j in range(8)]
Q8 = [q for q in UNITS if any(x == 0 for x in q)]


def permutes_comp(qs):
    return all(any(parallel(mv(GATE[q], v), u) for u in comp) for q in qs for v in comp)


out["computational_basis"] = {"permuted_by_Q8": permutes_comp(Q8), "permuted_by_all_24_gates": permutes_comp(UNITS)}
check(out["computational_basis"] == {"permuted_by_Q8": True, "permuted_by_all_24_gates": False}, "computational basis")

# ---------- the record induced by a third cell: two multipliers ----------
I4 = eye(4)


def k2(a, b):
    return kron(a, b)


B12 = madd(madd(k2(SX, SX), k2(SY, SY)), k2(SZ, SZ))
QUADS = {
    "XY+YX": madd(k2(SX, SY), k2(SY, SX)),
    "XZ+ZX": madd(k2(SX, SZ), k2(SZ, SX)),
    "YZ+ZY": madd(k2(SY, SZ), k2(SZ, SY)),
    "XX-YY": madd(k2(SX, SX), k2(SY, SY), -ONE),
    "ZZ-B/3": madd(k2(SZ, SZ), B12, F(Fr(-1, 3))),
}


def channel(U, X):
    big = mm(mm(U, scal(half, kron(X, I2))), dag(U))
    return [[big[2 * a][2 * b] + big[2 * a + 1][2 * b + 1] for b in range(4)] for a in range(4)]


for T in QUADS.values():
    T8 = kron(T, I2)
    check(is_zero_mat(mm(mm(Q, T8), Q)), "Q T Q = 0 for a quadrupole operator of the pair")
    tt = tr(mm(T8, T8))
    check(tr(mm(mm(P, T8), mm(P, T8))) * 3 == tt and tr(mm(mm(Q, T8), mm(P, T8))) * 3 == tt, "equal thirds")

PHI = [[ZERO] * 4 for _ in range(4)]
for i_, j_ in ((0, 0), (0, 3), (3, 0), (3, 3)):
    PHI[i_][j_] = F(half)
SINGLET = scal(Fr(1, 4), madd(I4, B12, -ONE))


def gate(phase, x0, xpar, bb, bc):
    """U = phase * P + x0 Q - i (xpar X12 + bb D + bc chi/2); here x_perp^2 = 3 (bb^2 + bc^2)."""
    vec = madd(madd(scal(xpar, X12), scal(bb, DD)), scal(lift(bc) * half, CHI))
    U = madd(madd(scal(phase, P), scal(x0, Q)), scal(F(0, -1), vec))
    check(meq(mm(U, dag(U)), I8), "gate is unitary")
    z = lift(phase).conj() * (lift(x0) - I_ * lift(xpar))
    return U, z


GATES = {
    "example_1": (ONE, Fr(3, 5), Fr(1, 5), Fr(2, 5), Fr(1, 5)),
    "example_1_with_sector_phase": (F(Fr(3, 5), Fr(4, 5)), Fr(3, 5), Fr(1, 5), Fr(2, 5), Fr(1, 5)),
    "example_2": (ONE, Fr(6, 7), Fr(1, 7), Fr(2, 7), Fr(0)),
}
out["third_cell_record"] = {}
ZZ, XX, YY = k2(SZ, SZ), k2(SX, SX), k2(SY, SY)
ZX_XZ = madd(k2(SZ, SX), k2(SX, SZ), -ONE)
for name, args in GATES.items():
    U, z = gate(*args)
    zz = (z * z.conj()).rational()
    rez = (z + z.conj()).rational() / 2
    mu = (4 * zz - 1) / 3
    nu = (1 + 2 * rez) / 3
    check(meq(channel(U, B12), scal(mu, B12)), f"{name}: scalar part multiplied by mu")
    check(all(meq(channel(U, T), scal(nu, T)) for T in QUADS.values()), f"{name}: quadrupole part multiplied by nu")
    check(meq(channel(U, I4), I4), f"{name}: identity preserved")
    rho = channel(U, PHI)
    rs = channel(U, SINGLET)
    corr = {n: tr(mm(rho, O)).rational() for n, O in (("ZZ", ZZ), ("XX", XX), ("YY", YY), ("ZX-XZ", ZX_XZ))}
    lam = (mu + 2 * nu) / 3
    two_plus_z = (2 + z) * (2 + z).conj()
    one_plus_2z = (1 + 2 * z) * (1 + 2 * z).conj()
    check(corr["ZZ"] == lam and corr["XX"] == lam and corr["YY"] == (mu - 4 * nu) / 3 and corr["ZX-XZ"] == 0, f"{name}: correlations")
    check(lam == one_plus_2z.rational() / 9, f"{name}: in-plane factor |1+2z|^2/9")
    check(tr(mm(rho, PHI)).rational() == two_plus_z.rational() / 9, f"{name}: fidelity |2+z|^2/9")
    check(tr(mm(rs, SINGLET)).rational() == zz, f"{name}: singlet fidelity |z|^2")
    chsh = Fr(2 * 7, 5) * lam
    out["third_cell_record"][name] = {
        "z_real": fr(rez), "z_imag": fr(((z - z.conj()) * F(0, -half)).rational()), "z_abs_squared": fr(zz),
        "mu": fr(mu), "nu": fr(nu),
        "bell_seed_ZZ_and_XX": fr(lam), "bell_seed_YY": fr(corr["YY"]),
        "bell_seed_fidelity": fr(two_plus_z.rational() / 9), "singlet_fidelity": fr(zz),
        "chsh_with_3_4_5": fr(chsh), "chsh_above_2": chsh > 2,
    }

# ---------- the same gates with the third cell in an arbitrary state ----------
def reduced(U, rho12, tau):
    big = mm(mm(U, kron(rho12, tau)), dag(U))
    return [[big[2 * a][2 * b] + big[2 * a + 1][2 * b + 1] for b in range(4)] for a in range(4)]


def bloch(nx, ny, nz):
    m = scal(half, I2)
    for coef, sgm in ((nx, SX), (ny, SY), (nz, SZ)):
        m = madd(m, scal(Fr(coef) / 2, sgm))
    return m


THIRD_CELL = {
    "0": bloch(0, 0, 1),
    "plus_x": bloch(1, 0, 0),
    "plus_y": bloch(0, 1, 0),
    "mixed_(3,4,12)/13_times_1/2": bloch(Fr(3, 26), Fr(4, 26), Fr(12, 26)),
}
A0, A1 = k2(SZ, I2), k2(SX, I2)
B0 = scal(Fr(1, 5), madd(scal(3, k2(I2, SZ)), scal(4, k2(I2, SX))))
B1 = scal(Fr(1, 5), madd(scal(4, k2(I2, SZ)), scal(-3, k2(I2, SX))))
check(meq(mm(B0, B0), I4) and meq(mm(B1, B1), I4), "(3,4,5) measurements are involutions")
CHSH_345 = madd(mm(A0, madd(B0, B1)), mm(A1, madd(B0, B1, -ONE)))
out["third_cell_in_other_states"] = {}
for name, args in GATES.items():
    U, z = gate(*args)
    zz = (z * z.conj()).rational()
    rez = (z + z.conj()).rational() / 2
    mu, nu = (4 * zz - 1) / 3, (1 + 2 * rez) / 3
    lam = (mu + 2 * nu) / 3
    block = {}
    for tname, tau in THIRD_CELL.items():
        rho = reduced(U, PHI, tau)
        c = {n: tr(mm(rho, O)).rational() for n, O in (("ZZ", ZZ), ("XX", XX), ("YY", YY), ("ZX-XZ", ZX_XZ))}
        check(c["ZZ"] == lam and c["XX"] == lam and c["YY"] == (mu - 4 * nu) / 3,
              f"{name}, third cell {tname}: diagonal correlations do not depend on the third cell")
        block[tname] = {"ZZ": fr(c["ZZ"]), "XX": fr(c["XX"]), "YY": fr(c["YY"]), "ZX-XZ": fr(c["ZX-XZ"])}
    check(block["0"]["ZX-XZ"] == "0" and block["plus_x"]["ZX-XZ"] == "0", f"{name}: no cross term for a third cell along Z or X")
    seed_chsh = tr(mm(reduced(U, PHI, THIRD_CELL["0"]), CHSH_345)).rational()
    check(seed_chsh == Fr(14, 5) * lam, f"{name}: CHSH of the seed |000>+|110> with the (3,4,5) measurements")
    block["chsh_3_4_5_of_seed_000_plus_110"] = fr(seed_chsh)
    out["third_cell_in_other_states"][name] = block

# pinching (I +- S23)/2 written as the equal mixture of the gates 1 and S23
U_id, z_id = I8, ONE
mu_s23 = tr(mm(channel(S23, B12), B12)).rational() / tr(mm(B12, B12)).rational()
out["pair_23_record_seen_on_pair_12"] = {"mu_of_swap_23": fr(mu_s23), "mu_of_record": fr((1 + mu_s23) / 2)}
check(out["pair_23_record_seen_on_pair_12"] == {"mu_of_swap_23": "0", "mu_of_record": "1/2"}, "pair (2,3) record on pair (1,2)")

print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False))
