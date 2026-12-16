#!/usr/bin/env python3
"""Exact rational check: where a background-free record can be stored.

Three two-level cells: every covariant projection that commutes with the
pair record S12 is a function of S12 and the total-spin sector.
Four cells: S12 and S34 commute and are independent; a background-free
gate copies S12 into S34 when the pair (3,4) starts in the singlet.

Standard library only. Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import json
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def fs(x):
    return str(Fr(x))


# ---------- small exact matrix kit (lists of Fractions) ----------

def zeros(d):
    return [[Fr(0)] * d for _ in range(d)]


def eye(d):
    m = zeros(d)
    for i in range(d):
        m[i][i] = Fr(1)
    return m


def mul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c) if x and y) for c in bt] for r in a]


def lin(*terms):
    """lin((c1, m1), (c2, m2), ...) = c1*m1 + c2*m2 + ..."""
    d = len(terms[0][1])
    out = zeros(d)
    for c, m in terms:
        c = Fr(c)
        for i in range(d):
            row, src = out[i], m[i]
            for j in range(d):
                if src[j]:
                    row[j] += c * src[j]
    return out


def tp(a):
    return [list(r) for r in zip(*a)]


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def kron(a, b):
    da, db = len(a), len(b)
    out = zeros(da * db)
    for i in range(da):
        for j in range(da):
            if a[i][j]:
                for k in range(db):
                    for l in range(db):
                        if b[k][l]:
                            out[i * db + k][j * db + l] = a[i][j] * b[k][l]
    return out


def swap(n, i, j):
    d = 2 ** n
    m = zeros(d)
    for s in range(d):
        bits = [(s >> (n - 1 - k)) & 1 for k in range(n)]
        bits[i], bits[j] = bits[j], bits[i]
        t = sum(b << (n - 1 - k) for k, b in enumerate(bits))
        m[t][s] = Fr(1)
    return m


def rank(rows):
    rows = [list(r) for r in rows]
    r = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def flat(m):
    return [x for row in m for x in row]


# ---------- part 1: three cells ----------

I8 = eye(8)
S3 = {(i, j): swap(3, i, j) for i in range(3) for j in range(i + 1, 3)}
P3 = lin((Fr(1, 3), S3[(0, 1)]), (Fr(1, 3), S3[(1, 2)]), (Fr(1, 3), S3[(0, 2)]))
Q3 = lin((1, I8), (-1, P3))
X12 = lin((1, S3[(0, 1)]), (-1, P3))
X23 = lin((1, S3[(1, 2)]), (-1, P3))
K3 = lin((1, mul(X12, X23)), (-1, mul(X23, X12)))
basis3 = [P3, Q3, X12, X23, K3]
check("three_cells.commutant_dimension_is_5", rank([flat(m) for m in basis3]) == 5)
# covariant operators that commute with S12: kernel of  a -> [S12, sum a_k basis_k]
comms = [lin((1, mul(S3[(0, 1)], m)), (-1, mul(m, S3[(0, 1)]))) for m in basis3]
kernel_dim = 5 - rank([flat(m) for m in comms])
check("three_cells.covariant_operators_commuting_with_S12_have_dimension_3", kernel_dim == 3, kernel_dim)
# that 3-dimensional algebra is spanned by I, P, S12
span3 = [I8, P3, S3[(0, 1)]]
check("three_cells.they_are_spanned_by_I_P_S12",
      rank([flat(m) for m in span3]) == 3
      and all(mul(S3[(0, 1)], m) == mul(m, S3[(0, 1)]) for m in span3)
      and rank([flat(m) for m in span3 + basis3]) == 5)
# the two other pair records do not commute with S12
check("three_cells.S23_and_S31_do_not_commute_with_S12",
      mul(S3[(0, 1)], S3[(1, 2)]) != mul(S3[(1, 2)], S3[(0, 1)])
      and mul(S3[(0, 1)], S3[(0, 2)]) != mul(S3[(0, 2)], S3[(0, 1)]))

# ---------- part 2: four cells ----------

N = 4
I16 = eye(16)
S4 = {(i, j): swap(4, i, j) for i in range(4) for j in range(i + 1, 4)}
S12, S34, S23 = S4[(0, 1)], S4[(2, 3)], S4[(1, 2)]
check("four_cells.S12_and_S34_commute", mul(S12, S34) == mul(S34, S12))
Ep12 = lin((Fr(1, 2), I16), (Fr(1, 2), S12))
Em12 = lin((Fr(1, 2), I16), (Fr(-1, 2), S12))
Ep34 = lin((Fr(1, 2), I16), (Fr(1, 2), S34))
Em34 = lin((Fr(1, 2), I16), (Fr(-1, 2), S34))
E = {"++": mul(Ep12, Ep34), "+-": mul(Ep12, Em34), "-+": mul(Em12, Ep34), "--": mul(Em12, Em34)}
ranks = {k: fs(tr(v)) for k, v in E.items()}
check("four_cells.joint_projection_ranks_9_3_3_1", ranks == {"++": "9", "+-": "3", "-+": "3", "--": "1"}, ranks)

# total spin: J^2 = (3N/4) I + (1/2) sum_{i<j} (2 S_ij - I), eigenvalues 0, 2, 6
J2 = lin((Fr(3 * N, 4), I16), *[(1, S4[k]) for k in S4], (Fr(-len(S4), 2), I16))


def spin_projection(val, others):
    p = I16
    for o in others:
        p = mul(p, lin((Fr(1, val - o), J2), (Fr(-o, val - o), I16)))
    return p


P0, P1, P2 = spin_projection(0, [2, 6]), spin_projection(2, [0, 6]), spin_projection(6, [0, 2])
check("four_cells.spin_sector_ranks_2_9_5", [fs(tr(P0)), fs(tr(P1)), fs(tr(P2))] == ["2", "9", "5"])
E1 = E["+-"]                 # pair (1,2) triplet, pair (3,4) singlet: total spin 1
E2 = mul(E["++"], P1)        # both triplets, total spin 1
check("four_cells.sectors_of_the_joint_projections",
      mul(P1, E["+-"]) == E["+-"] and mul(P1, E["-+"]) == E["-+"] and mul(P0, E["--"]) == E["--"]
      and fs(tr(E2)) == "3")
# so a gate cannot carry (-,+) into (-,-): spin 1 (rank 3) against spin 0 (rank 1)
check("four_cells.ready_value_triplet_is_impossible",
      mul(P0, E["-+"]) == zeros(16) and mul(P1, E["--"]) == zeros(16))

# intertwiner between the two spin-1 copies; all entries rational
T = mul(mul(E2, S23), E1)
half = Fr(1, 2)
check("four_cells.intertwiner_TtT_is_half_E1", mul(tp(T), T) == lin((half, E1)))
check("four_cells.intertwiner_TTt_is_half_E2", mul(T, tp(T)) == lin((half, E2)))
commutes_all = all(mul(T, lin((1, kron(kron(kron(u, u), u), u)))) == mul(lin((1, kron(kron(kron(u, u), u), u))), T)
                   for u in ([[Fr(3, 5), Fr(-4, 5)], [Fr(4, 5), Fr(3, 5)]],
                             [[Fr(0), Fr(1)], [Fr(1), Fr(0)]],
                             [[Fr(1), Fr(0)], [Fr(0), Fr(-1)]]))
check("four_cells.intertwiner_commutes_with_common_gates", commutes_all)
# generator: sqrt2*(T - T^t) = -(1/sqrt2) (E1+E2) K234 (E1+E2), K234 = S23 S34 - S34 S23
K234 = lin((1, mul(S23, S34)), (-1, mul(S34, S23)))
E12 = lin((1, E1), (1, E2))
check("four_cells.generator_is_restricted_chirality_of_cells_234",
      lin((2, T), (-2, tp(T))) == lin((-1, mul(mul(E12, K234), E12))))

# The gate  W = I + (cos-1)(E1+E2) + sqrt2 sin (T - T^t).  Its action on states that
# start in  rho12 (x) singlet34  needs only cos, cos^2, sin^2 and 2 T . T^t:
#   W R W^t = A R A^t + sqrt2 sin (T R A^t + A R T^t) + 2 sin^2 T R T^t,  A = E-- + cos E1.
singlet = [[Fr(0)] * 4 for _ in range(4)]
singlet[1][1] = singlet[2][2] = half
singlet[1][2] = singlet[2][1] = -half


def ptrace34(m):
    out = [[Fr(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            out[i][j] = sum(m[i * 4 + k][j * 4 + k] for k in range(4))
    return out


def evolve_parts(rho, c):
    """Returns (rational part of W R W^t, the coefficient matrix of sqrt2*sin)."""
    s2 = 1 - c * c
    R = kron(rho, singlet)
    A = lin((1, E["--"]), (c, E1))
    part = lin((1, mul(mul(A, R), tp(A))), (2 * s2, mul(mul(T, R), tp(T))))
    cross = lin((1, mul(mul(T, R), tp(A))), (1, mul(mul(A, R), tp(T))))
    return part, cross


I2 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
X = [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]
Z = [[Fr(1), Fr(0)], [Fr(0), Fr(-1)]]
W_ = [[Fr(0), Fr(-1)], [Fr(1), Fr(0)]]          # Y = i * W_
PAULI = {"I": (I2, 0), "X": (X, 0), "Y": (W_, 1), "Z": (Z, 0)}   # (real matrix, power of i)


def two_cell(a, b):
    """sigma^a (x) sigma^b = i^k * real matrix; returns (real matrix with sign, k mod 2)."""
    (ma, ka), (mb, kb) = PAULI[a], PAULI[b]
    k = ka + kb
    m = kron(ma, mb)
    if k == 2:
        m = lin((-1, m))
        k = 0
    return m, k


def expected_image(a, b, c):
    """Predicted image of sigma^a (x) sigma^b under the induced record (real representative)."""
    s2 = 1 - c * c
    vec_t = 1 - s2 / 2            # (sigma1 + sigma2): acts inside the triplet
    ten = 1 - Fr(3, 2) * s2       # symmetric traceless correlations
    if a == "I" and b == "I":
        return two_cell("I", "I")[0]
    if b == "I" or a == "I":
        ax = a if b == "I" else b
        m1, m2 = two_cell(ax, "I")[0], two_cell("I", ax)[0]
        plus, minus = lin((1, m1), (1, m2)), lin((1, m1), (-1, m2))
        sign = 1 if b == "I" else -1
        return lin((vec_t / 2, plus), (sign * c / 2, minus))
    mab, mba = two_cell(a, b)[0], two_cell(b, a)[0]
    sym = lin((half, mab), (half, mba))
    anti = lin((half, mab), (-half, mba))
    if a == b:
        B = lin(*[(1, two_cell(x, x)[0]) for x in "XYZ"])
        return lin((Fr(1, 3), B), (ten, lin((1, sym), (Fr(-1, 3), B))))
    return lin((c, anti), (ten, sym))


channel_ok, cross_ok, preserved = True, True, True
ANGLES = {"cos_3_5": Fr(3, 5), "cos_12_13": Fr(12, 13), "cos_0_full_copy": Fr(0), "cos_1_no_gate": Fr(1)}
for label, c in ANGLES.items():
    for a in "IXYZ":
        for b in "IXYZ":
            rho, _ = two_cell(a, b)
            part, cross = evolve_parts(rho, c)
            if ptrace34(part) != expected_image(a, b, c):
                channel_ok = False
            if ptrace34(cross) != [[Fr(0)] * 4 for _ in range(4)]:
                cross_ok = False
check("four_cells.induced_record_matches_the_closed_form_on_all_16_products", channel_ok)
check("four_cells.cross_terms_vanish_after_tracing_out_pair_34", cross_ok)

# joint statistics of (S12, S34) after the gate, for four input states on pair (1,2)
PHI = lin((Fr(1, 4), two_cell("I", "I")[0]), (Fr(1, 4), two_cell("X", "X")[0]),
          (Fr(-1, 4), two_cell("Y", "Y")[0]), (Fr(1, 4), two_cell("Z", "Z")[0]))
SING = singlet
UP_UP = kron([[Fr(1), Fr(0)], [Fr(0), Fr(0)]], [[Fr(1), Fr(0)], [Fr(0), Fr(0)]])
UP_DN = kron([[Fr(1), Fr(0)], [Fr(0), Fr(0)]], [[Fr(0), Fr(0)], [Fr(0), Fr(1)]])
STATES = {"Phi_plus": PHI, "singlet": SING, "up_up": UP_UP, "up_down": UP_DN}
joint = {}
joint_ok = True
for label, c in ANGLES.items():
    s2 = 1 - c * c
    joint[label] = {}
    for name, rho in STATES.items():
        part, cross = evolve_parts(rho, c)
        probs = {k: tr(mul(E[k], part)) for k in E}
        cross_probs = [tr(mul(E[k], cross)) for k in E]
        wt = tr(mul(lin((half, eye(4)), (half, swap(2, 0, 1))), rho))   # triplet weight of rho
        want = {"++": s2 * wt, "+-": (1 - s2) * wt, "-+": Fr(0), "--": 1 - wt}
        if probs != want or any(cross_probs):
            joint_ok = False
        joint[label][name] = {k: fs(v) for k, v in probs.items()}
check("four_cells.joint_statistics_P(S34=+|S12=+)=sin^2_and_P(S34=+|S12=-)=0", joint_ok, joint)

# reading of the fixed experiment of section 39.12.2 on the seed Phi+ (3,4,5 setting)
a_, b_, c_ = 3, 4, 5
B0 = lin((Fr(a_, c_), Z), (Fr(b_, c_), X))
B1 = lin((Fr(b_, c_), Z), (Fr(-a_, c_), X))
CHSH = lin((1, kron(Z, B0)), (1, kron(Z, B1)), (1, kron(X, B0)), (-1, kron(X, B1)))
readings = {}
reading_ok = True
for label, c in ANGLES.items():
    part, _ = evolve_parts(PHI, c)
    out = ptrace34(part)
    val = tr(mul(out, CHSH))
    readings[label] = fs(val)
    if val != Fr(2 * (a_ + b_), c_) * c * c:
        reading_ok = False
    zz, xx, yy = (tr(mul(out, two_cell(x, x)[0])) for x in "ZXY")
    if not (zz == xx == c * c and yy == Fr(3, 2) * (1 - c * c) * Fr(4, 3) - 1):
        reading_ok = False
check("four_cells.seed_reading_is_2(a+b)cos^2/c", reading_ok, readings)
check("four_cells.reading_exceeds_2_iff_cos^2_above_5_7",
      Fr(14, 5) * Fr(144, 169) > 2 and Fr(14, 5) * Fr(9, 25) < 2 and Fr(14, 5) * Fr(5, 7) == 2)

print(json.dumps(RESULT, ensure_ascii=False, indent=2, sort_keys=True))
if FAILED:
    print("FAILED: " + ", ".join(FAILED), file=sys.stderr)
    sys.exit(1)
