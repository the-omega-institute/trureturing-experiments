#!/usr/bin/env python3
"""Exact replay: background-free records on three two-level cells.

Standard library only. All arithmetic is over the Gaussian rationals Q(i);
no floating point is used. Prints a JSON summary and exits nonzero if any
identity fails.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Fr
from itertools import permutations, product


class G:
    """Gaussian rational a + b i."""

    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(self, o):
        o = as_g(o); return G(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = as_g(o); return G(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return as_g(o) - self

    def __neg__(self):
        return G(-self.re, -self.im)

    def __mul__(self, o):
        o = as_g(o)
        return G(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def conj(self):
        return G(self.re, -self.im)

    def __eq__(self, o):
        o = as_g(o); return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def is_zero(self):
        return self.re == 0 and self.im == 0

    def real(self):
        if self.im != 0:
            raise AssertionError("expected a real value")
        return self.re


def as_g(x):
    return x if isinstance(x, G) else G(x)


I_UNIT = G(0, 1)
ZERO, ONE = G(0), G(1)


def mat(n, f=lambda i, j: ZERO):
    return [[as_g(f(i, j)) for j in range(n)] for i in range(n)]


def ident(n):
    return mat(n, lambda i, j: ONE if i == j else ZERO)


def mm(a, b):
    n, m, k = len(a), len(b[0]), len(b)
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            acc = ZERO
            for t in range(k):
                x, y = a[i][t], b[t][j]
                if not (x.is_zero() or y.is_zero()):
                    acc = acc + x * y
            row.append(acc)
        out.append(row)
    return out


def mprod(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = mm(out, m)
    return out


def madd(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def msub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def msc(c, a):
    c = as_g(c); return [[c * x for x in r] for r in a]


def dag(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def tr(a):
    acc = ZERO
    for i in range(len(a)):
        acc = acc + a[i][i]
    return acc


def meq(a, b):
    return all(x == y for r, s in zip(a, b) for x, y in zip(r, s))


def kron(a, b):
    na, nb = len(a), len(b)
    return mat(na * nb, lambda i, j: a[i // nb][j // nb] * b[i % nb][j % nb])


def lin(*terms):
    """Sum of (coefficient, matrix) pairs."""
    out = msc(terms[0][0], terms[0][1])
    for c, m in terms[1:]:
        out = madd(out, msc(c, m))
    return out


def perm_op(p):
    """Move the content of cell k to cell p[k] on len(p) two-level cells."""
    n_cells = len(p); dim = 2 ** n_cells
    out = mat(dim)
    for i in range(dim):
        bits = [(i >> (n_cells - 1 - k)) & 1 for k in range(n_cells)]
        nb = [0] * n_cells
        for k in range(n_cells):
            nb[p[k]] = bits[k]
        j = sum(b << (n_cells - 1 - k) for k, b in enumerate(nb))
        out[j][i] = ONE
    return out


def rank_q(vectors):
    """Rank over Q of vectors of Gaussian rationals, as real vectors."""
    rows = [[c for z in v for c in (z.re, z.im)] for v in vectors]
    r = 0
    for c in range(len(rows[0])):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def flat(m):
    return [x for r in m for x in r]


FAILED: list[str] = []


def check(name, cond):
    if not cond:
        FAILED.append(name)
    return bool(cond)


def fs(x):
    x = as_g(x)
    return str(x.real())


# ----------------------------------------------------------------------------
# 1. The trine: three pair comparisons on the relational cell
# ----------------------------------------------------------------------------
I8 = ident(8)
Z8 = mat(8)
S12, S23, S31 = perm_op([1, 0, 2]), perm_op([0, 2, 1]), perm_op([2, 1, 0])
S = {"12": S12, "23": S23, "31": S31}
C, CINV = mm(S12, S23), mm(S23, S12)
P = msc(Fr(1, 3), madd(madd(S12, S23), S31))
Q = msub(I8, P)
X = {k: msub(v, P) for k, v in S.items()}
K = msub(C, CINV)
CHI = msc(G(0, 2), K)                    # sigma_1 . (sigma_2 x sigma_3)
B = {k: msub(msc(2, v), I8) for k, v in S.items()}  # sigma_i . sigma_j
D = msub(X["23"], X["31"])

PX, PY, PZ = ([[ZERO, ONE], [ONE, ZERO]], [[ZERO, -I_UNIT], [I_UNIT, ZERO]], [[ONE, ZERO], [ZERO, -ONE]])
I2 = ident(2)


def site(m, k):
    ops = [I2, I2, I2]; ops[k] = m
    return kron(kron(ops[0], ops[1]), ops[2])


def dot_sigma(i, j):
    return madd(madd(mm(site(PX, i), site(PX, j)), mm(site(PY, i), site(PY, j))), mm(site(PZ, i), site(PZ, j)))


eps = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
paulis = [PX, PY, PZ]
chi_direct = Z8
for (a, b, c), sgn in eps.items():
    chi_direct = madd(chi_direct, msc(sgn, mprod(site(paulis[a], 0), site(paulis[b], 1), site(paulis[c], 2))))

trine = {
    "P_is_projection_of_trace_4": check("P projection", meq(mm(P, P), P) and tr(P) == 4),
    "B12_equals_sigma1_dot_sigma2": check("B12", meq(B["12"], dot_sigma(0, 1))),
    "chi_equals_2iK": check("chi", meq(CHI, chi_direct)),
    "X_sum_is_zero": check("X sum", meq(madd(madd(X["12"], X["23"]), X["31"]), Z8)),
    "X_squares_equal_Q": check("X squares", all(meq(mm(x, x), Q) for x in X.values())),
    "anticommutators_equal_minus_Q": check(
        "anticommutators",
        all(meq(madd(mm(X[a], X[b]), mm(X[b], X[a])), msc(-1, Q)) for a, b in (("12", "23"), ("23", "31"), ("31", "12"))),
    ),
    "K_is_each_cyclic_commutator": check(
        "K commutators",
        all(meq(msub(mm(X[a], X[b]), mm(X[b], X[a])), K) for a, b in (("12", "23"), ("23", "31"), ("31", "12"))),
    ),
    "K_squared_equals_minus_3Q": check("K squared", meq(mm(K, K), msc(-3, Q))),
    "chi_squared_equals_12Q": check("chi squared", meq(mm(CHI, CHI), msc(12, Q))),
    "K_anticommutes_with_each_X": check("K anticommutes", all(meq(madd(mm(K, x), mm(x, K)), Z8) for x in X.values())),
    "D_squared_equals_3Q": check("D squared", meq(mm(D, D), msc(3, Q))),
    "permutation_algebra_dimension": rank_q([flat(perm_op(list(p))) for p in permutations(range(3))]),
    "P_Q_X12_X23_K_span_dimension": rank_q([flat(m) for m in (P, Q, X["12"], X["23"], K)]),
}
check("commutant dimension", trine["permutation_algebra_dimension"] == 5 and trine["P_Q_X12_X23_K_span_dimension"] == 5)


# ----------------------------------------------------------------------------
# 2. Pair records and their action on the commutant
# ----------------------------------------------------------------------------
def record(key):
    t = msc(Fr(1, 2), madd(I8, S[key])); a = msc(Fr(1, 2), msub(I8, S[key]))
    return lambda m: madd(mprod(t, m, t), mprod(a, m, a))


REC = {k: record(k) for k in S}
others = {"12": ("23", "31"), "23": ("31", "12"), "31": ("12", "23")}
records = {
    "fixes_P_Q_and_own_axis": check("record fixes", all(meq(REC[k](P), P) and meq(REC[k](Q), Q) and meq(REC[k](X[k]), X[k]) for k in S)),
    "sends_other_axes_to_minus_half_own_axis": check(
        "record halves", all(meq(REC[k](X[o]), msc(Fr(-1, 2), X[k])) for k in S for o in others[k])
    ),
    "sends_K_to_zero": check("record kills K", all(meq(REC[k](K), Z8) for k in S)),
    "one_round_factor_on_X12": fs(tr(mm(X["12"], REC["12"](REC["31"](REC["23"](X["12"]))))) * Fr(1, 4)),
}
check("round factor", records["one_round_factor_on_X12"] == "-1/8")


# ----------------------------------------------------------------------------
# 3. Covariance under common gates u (x) u (x) u
# ----------------------------------------------------------------------------
def su2(x0, x1, x2, x3):
    """Unit quaternion (x0, x) as x0 - i x.sigma."""
    return [[G(x0, -x3), G(-x2, -x1)], [G(x2, -x1), G(x0, x3)]]


def common(u):
    return kron(kron(u, u), u)


def pinch_computational(m):
    return mat(8, lambda i, j: m[i][j] if i == j else ZERO)


def max_defect(channel, g):
    """Number of matrix units E on which channel(g E g*) != g channel(E) g*."""
    gd = dag(g); bad = 0
    for i, j in product(range(8), repeat=2):
        e = mat(8, lambda a, b: ONE if (a, b) == (i, j) else ZERO)
        if not meq(channel(mprod(g, e, gd)), mprod(g, channel(e), gd)):
            bad += 1
    return bad


u_a = su2(Fr(1, 5), Fr(2, 5), Fr(2, 5), Fr(4, 5))
u_b = su2(Fr(3, 5), Fr(4, 5), 0, 0)
check("gates unitary", all(meq(mm(u, dag(u)), I2) for u in (u_a, u_b)))
g_a, g_b = common(u_a), common(u_b)


def monomial(m):
    return all(sum(1 for x in row if not x.is_zero()) == 1 for row in m)


hurwitz_order3 = su2(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2))
covariance = {
    "pair_record_defects": [max_defect(REC[k], g) for k in ("12", "23", "31") for g in (g_a, g_b)],
    "computational_pinching_defects": [max_defect(pinch_computational, g) for g in (g_a, g_b)],
    "quaternion_group_permutes_computational_lines": check(
        "Q8 monomial", all(monomial(common(su2(*q))) for q in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)))
    ),
    "hurwitz_order3_unit_permutes_computational_lines": monomial(common(hurwitz_order3)),
}
check("pair records covariant", covariance["pair_record_defects"] == [0] * 6)
check("computational pinching not covariant", all(d > 0 for d in covariance["computational_pinching_defects"]))
check("order-3 unit not monomial", covariance["hurwitz_order3_unit_permutes_computational_lines"] is False)


# ----------------------------------------------------------------------------
# 4. Gates: rigid rotation, conserved quantities, the observer cell
# ----------------------------------------------------------------------------
cth, sth = Fr(3, 5), Fr(4, 5)
U12 = lin((cth, I8), (G(0, -sth), S12))          # exp(-i theta S12)
U23 = lin((cth, I8), (G(0, -sth), S23))
check("partial swaps unitary", meq(mm(U12, dag(U12)), I8) and meq(mm(U23, dag(U23)), I8))
c2, s2 = cth * cth - sth * sth, 2 * cth * sth
HALF_CHI = msc(Fr(1, 2), CHI)
rot_d = mprod(dag(U12), D, U12)
rot_c = mprod(dag(U12), HALF_CHI, U12)
sign = None
for sg in (1, -1):
    if meq(rot_d, lin((c2, D), (sg * s2, HALF_CHI))) and meq(rot_c, lin((c2, HALF_CHI), (-sg * s2, D))):
        sign = sg
rotation = {
    "theta_cos_sin": [fs(cth), fs(sth)],
    "double_angle_cos_sin": [fs(c2), fs(s2)],
    "X12_fixed": check("X12 fixed", meq(mprod(dag(U12), X["12"], U12), X["12"])),
    "D_and_half_chi_rotate_by_double_angle_with_sign": sign,
}
check("rotation law", sign in (1, -1))

# A generic background-free gate with rational data in the frame (X12, D, chi/2):
# U = P + x0 Q - i (x1 X12 + y2 D + y3 chi/2), x0^2 + x1^2 + 3 y2^2 + 3 y3^2 = 1.
x0, x1, y2, y3 = Fr(3, 5), Fr(1, 5), Fr(2, 5), Fr(1, 5)
UG = lin((1, P), (x0, Q), (G(0, -x1), X["12"]), (G(0, -y2), D), (G(0, -y3), HALF_CHI))
check("generic gate unitary", meq(mm(UG, dag(UG)), I8) and x0 * x0 + x1 * x1 + 3 * y2 * y2 + 3 * y3 * y3 == 1)


def mu_of(u, ud=None):
    ud = dag(u) if ud is None else ud
    return (tr(mprod(S12, u, S12, ud)).real() - 2) / 6


mu_generic = mu_of(UG)
perp_sq = 3 * y2 * y2 + 3 * y3 * y3
# Half-turn about D: U X12 U* = D X12 D / 3 on Q.
x_half_turn = msc(Fr(1, 3), mprod(D, X["12"], D))
mu_min = (1 + 2 * tr(mm(X["12"], x_half_turn)).real() / 4) / 3


def two_cell_state(m4):
    return kron(m4, msc(Fr(1, 2), I2))


def ptrace3(m):
    return mat(4, lambda i, j: m[2 * i][2 * j] + m[2 * i + 1][2 * j + 1])


def bloch(a):
    return lin((Fr(1, 2), I2), (Fr(a[0], 2), PX), (Fr(a[1], 2), PY), (Fr(a[2], 2), PZ))


SW2 = perm_op([1, 0])
I4 = ident(4)
SINGLET = msc(Fr(1, 2), msub(I4, SW2))
B2 = msub(msc(2, SW2), I4)
test_states = {
    "singlet": SINGLET,
    "product": kron(bloch((Fr(3, 5), Fr(4, 5), 0)), bloch((Fr(2, 3), Fr(-1, 3), Fr(2, 3)))),
    "mixed": lin((Fr(1, 2), SINGLET), (Fr(1, 2), kron(bloch((0, 0, 1)), bloch((Fr(6, 7), Fr(2, 7), Fr(3, 7)))))),
}
observer = {}
for name, rho in test_states.items():
    b0 = tr(mm(B2, rho)).real()
    row = {"before": fs(b0)}
    for label, u in (("partial_swap_23", U23), ("generic", UG)):
        out = ptrace3(mprod(u, two_cell_state(rho), dag(u)))
        b1 = tr(mm(B2, out)).real()
        check(f"observer law {name} {label}", b1 == mu_of(u) * b0 and tr(out) == 1)
        row[label] = fs(b1)
    observer[name] = row
gates = {
    "mu_partial_swap_23": fs(mu_of(U23)),
    "mu_partial_swap_12": fs(mu_of(U12)),
    "mu_generic": fs(mu_generic),
    "generic_perpendicular_norm_squared": fs(perp_sq),
    "mu_generic_equals_1_minus_four_thirds_perp": check("quaternion form", mu_generic == 1 - Fr(4, 3) * perp_sq),
    "mu_half_turn_about_perpendicular_axis": fs(mu_min),
    "pair_reading_before_and_after": observer,
}
check("mu values", mu_of(U23) == cth * cth and mu_of(U12) == 1 and mu_min == Fr(-1, 3))


def readings(rho):
    m = {k: tr(mm(S[k], rho)).real() for k in S}
    s = sum(m.values()) / 3
    d = {k: v - s for k, v in m.items()}
    chi = tr(mm(CHI, rho)).real()
    return s, d, chi, 8 * sum(v * v for v in d.values()) + chi * chi


def product_state(a, b, c):
    return kron(kron(bloch(a), bloch(b)), bloch(c))


unit_vectors = [
    (1, 0, 0), (0, 1, 0), (0, 0, 1), (Fr(3, 5), Fr(4, 5), 0), (Fr(2, 3), Fr(2, 3), Fr(1, 3)),
    (Fr(6, 7), Fr(2, 7), Fr(3, 7)), (Fr(-2, 3), Fr(1, 3), Fr(2, 3)),
]
triples = [(unit_vectors[i], unit_vectors[j], unit_vectors[k]) for i, j, k in ((0, 1, 2), (3, 4, 5), (6, 2, 3), (4, 4, 6), (1, 5, 0))]
conservation = []
for a, b, c in triples:
    rho = product_state(a, b, c)
    s, d, chi, quad = readings(rho)
    check("product reading", d["12"] + s == (1 + sum(x * y for x, y in zip(a, b))) / 2)
    check("state law", quad <= 12 * (1 - s) ** 2)
    row = {"s": fs(s), "quadratic": fs(quad), "bound": fs(12 * (1 - s) ** 2)}
    for label, u in (("after_partial_swap_23", U23), ("after_generic", UG)):
        s1, d1, chi1, quad1 = readings(mprod(u, rho, dag(u)))
        check(f"conservation {label}", s1 == s and quad1 == quad)
    s2_, d2, chi2, quad2 = readings(REC["12"](rho))
    check("record on readings", s2_ == s and d2["12"] == d["12"] and d2["23"] == -d["12"] / 2 and d2["31"] == -d["12"] / 2 and chi2 == 0 and quad2 == 12 * d["12"] ** 2)
    row["quadratic_after_record_12"] = fs(quad2)
    conservation.append(row)
pure_rel = lin((Fr(1, 4), Q), (Fr(1, 4), X["12"]))
s_p, d_p, chi_p, quad_p = readings(pure_rel)
check("equality case", quad_p == 12 * (1 - s_p) ** 2 and tr(pure_rel) == 1)


# ----------------------------------------------------------------------------
# 5. The unbiased record and the separability boundary
# ----------------------------------------------------------------------------
def permutation_average(n_cells):
    b = msub(msc(2, perm_op([1, 0] + list(range(2, n_cells)))), ident(2 ** n_cells))
    norm = tr(mm(b, b)).real()
    vals = []
    for p in permutations(range(n_cells)):
        m = perm_op(list(p))
        vals.append(tr(mprod(b, m, b, dag(m))).real() / norm)
    return vals


mu3, mu4 = permutation_average(3), permutation_average(4)
avg_state = mat(4)
for p in permutations(range(3)):
    m = perm_op(list(p))
    avg_state = madd(avg_state, msc(Fr(1, 6), ptrace3(mprod(m, two_cell_state(SINGLET), dag(m)))))
werner_third = lin((Fr(1, 3), SINGLET), (Fr(1, 6), I4))


def partial_transpose(m):
    return mat(4, lambda i, j: m[(i // 2) * 2 + (j % 2)][(j // 2) * 2 + (i % 2)])


PHI_PLUS = mat(4, lambda i, j: Fr(1, 2) if i in (0, 3) and j in (0, 3) else 0)
unbiased = {
    "mu_values_three_cells": sorted(fs(v) for v in mu3),
    "mu_average_three_cells": fs(sum(mu3) / len(mu3)),
    "mu_average_four_cells": fs(sum(mu4) / len(mu4)),
    "singlet_goes_to_one_third_singlet_plus_two_thirds_white": check("werner", meq(avg_state, werner_third)),
    "partial_transpose_equals_one_third_of_I_minus_phi_plus": check(
        "ppt boundary", meq(partial_transpose(avg_state), msc(Fr(1, 3), msub(I4, PHI_PLUS)))
    ),
}
check("averages", sum(mu3) / 6 == Fr(1, 3) and sum(mu4) / 24 == Fr(1, 6))

summary = {
    "trine": trine,
    "records": records,
    "covariance": covariance,
    "rotation": rotation,
    "gates": gates,
    "conservation_and_state_law": conservation,
    "equality_case_pure_relational_state": {"s": fs(s_p), "quadratic": fs(quad_p), "bound": fs(12 * (1 - s_p) ** 2)},
    "unbiased_record": unbiased,
}
print(json.dumps(summary, indent=2, ensure_ascii=False))
if FAILED:
    print("FAILED: " + ", ".join(FAILED), file=sys.stderr)
    sys.exit(1)
