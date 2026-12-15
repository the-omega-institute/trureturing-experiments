#!/usr/bin/env python3
"""Exact rational check: the gate that copies a pair record is built from chiralities.

Four two-level cells.  S12 is the record on pair (1,2); pair (3,4) starts in the
singlet.  E1 = (S12=+, S34=-), E2 = (S12=+, S34=+, total spin 1), T = E2 S23 E1.
The copy gate of four_cells.py is  W = I + (cos-1)(E1+E2) + sqrt2 sin (T - T^t).

Checked here, all in exact rational arithmetic:
  1. its generator is the sum of two triple chiralities, K234 + K134;
  2. with real coefficients nothing else preserves S12 (a one-dimensional space);
  3. a gate that touches only one cell of the recorded pair writes no record;
  4. one gate of the mother model on cells (1,2,3) copies with probability at most 8/9;
  5. four rational chirality gates multiply to an exact copy gate, and a gate with
     real rational entries never copies completely;
  6. without the real-coefficient condition a gate that preserves S12 still induces
     the same record on pair (1,2), followed by a partial exchange of that pair.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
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


def perm_op(n, p):
    """Cell k's content moves to cell p[k]."""
    d = 2 ** n
    m = zeros(d)
    for s in range(d):
        bits = [(s >> (n - 1 - k)) & 1 for k in range(n)]
        new = [0] * n
        for k in range(n):
            new[p[k]] = bits[k]
        t = sum(b << (n - 1 - k) for k, b in enumerate(new))
        m[t][s] = Fr(1)
    return m


def swap(n, i, j):
    p = list(range(n))
    p[i], p[j] = p[j], p[i]
    return perm_op(n, p)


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


def independent(mats):
    out = []
    for m in mats:
        if rank([flat(x) for x in out + [m]]) > len(out):
            out.append(m)
    return out


def kernel_dim(basis, *maps):
    """Dimension of {x in span(basis): f(x) = 0 for every f in maps}."""
    rows = [sum((flat(f(m)) for f in maps), []) for m in basis]
    return len(basis) - rank(rows)


def comm(a, b):
    return lin((1, mul(a, b)), (-1, mul(b, a)))


def sym_part(m):
    return lin((1, m), (1, tp(m)))


def lie_dim(gens):
    basis = independent(gens)
    grew = True
    while grew:
        grew = False
        for a in list(basis):
            for b in list(basis):
                c = comm(a, b)
                if rank([flat(x) for x in basis + [c]]) > len(basis):
                    basis.append(c)
                    grew = True
    return len(basis)


# ---------- part 1: real combinations of relabellings ----------

S3_12 = swap(3, 0, 1)
perms3 = independent([perm_op(3, p) for p in itertools.permutations(range(3))])
three = {
    "span": len(perms3),
    "antisymmetric": kernel_dim(perms3, sym_part),
    "antisymmetric_commuting_with_S12": kernel_dim(perms3, sym_part, lambda m: comm(m, S3_12)),
}
check("three_cells.real_antisymmetric_generators_1_none_commutes_with_S12",
      three == {"span": 5, "antisymmetric": 1, "antisymmetric_commuting_with_S12": 0}, three)

N = 4
I16 = eye(16)
S = {(i, j): swap(4, i, j) for i in range(4) for j in range(i + 1, 4)}
S12, S13, S14, S23, S24, S34 = S[(0, 1)], S[(0, 2)], S[(0, 3)], S[(1, 2)], S[(1, 3)], S[(2, 3)]
ALL4 = {p: perm_op(4, p) for p in itertools.permutations(range(4))}
perms4 = independent(list(ALL4.values()))
K234 = comm(S23, S34)                       # C - C^{-1}, C the cyclic relabelling of cells 2,3,4
K134 = mul(mul(S12, K234), S12)             # the same for cells 1,3,4
A = lin((1, K234), (1, K134))
four = {
    "span": len(perms4),
    "antisymmetric": kernel_dim(perms4, sym_part),
    "antisymmetric_commuting_with_S12": kernel_dim(perms4, sym_part, lambda m: comm(m, S12)),
    "commuting_with_S12": kernel_dim(perms4, lambda m: comm(m, S12)),
}
check("four_cells.real_antisymmetric_generators_4_one_commutes_with_S12",
      four == {"span": 14, "antisymmetric": 4, "antisymmetric_commuting_with_S12": 1, "commuting_with_S12": 8},
      four)
check("four_cells.that_one_is_K234_plus_K134",
      sym_part(A) == zeros(16) and comm(A, S12) == zeros(16) and A != zeros(16)
      and rank([flat(m) for m in perms4 + [A]]) == 14)
check("four_cells.it_changes_sign_under_S34", mul(mul(S34, A), S34) == lin((-1, A)))
check("four_cells.two_chiralities_generate_all_4_real_generators", lie_dim([K234, K134]) == 4, lie_dim([K234, K134]))

# ---------- part 2: the generator of the copy gate ----------

Ep12 = lin((Fr(1, 2), I16), (Fr(1, 2), S12))
Em12 = lin((Fr(1, 2), I16), (Fr(-1, 2), S12))
Ep34 = lin((Fr(1, 2), I16), (Fr(1, 2), S34))
Em34 = lin((Fr(1, 2), I16), (Fr(-1, 2), S34))
E = {"++": mul(Ep12, Ep34), "+-": mul(Ep12, Em34), "-+": mul(Em12, Ep34), "--": mul(Em12, Em34)}
J2 = lin((Fr(3 * N, 4), I16), *[(1, S[k]) for k in S], (Fr(-len(S), 2), I16))
P1 = mul(lin((Fr(1, 2), J2)), lin((Fr(-1, 4), J2), (Fr(6, 4), I16)))      # total spin 1: J2 = 2
check("four_cells.spin_1_projection", mul(P1, P1) == P1 and fs(tr(P1)) == "9")
E1 = E["+-"]
E2 = mul(E["++"], P1)
E12 = lin((1, E1), (1, E2))
T = mul(mul(E2, S23), E1)
half = Fr(1, 2)
check("four_cells.TtT_is_half_E1", mul(tp(T), T) == lin((half, E1)))
check("copy.restricted_chirality_is_half_the_sum", mul(mul(E12, K234), E12) == lin((half, A)))
check("copy.generator_T_minus_Tt_is_minus_quarter_of_the_sum", lin((1, T), (-1, tp(T))) == lin((Fr(-1, 4), A)))
check("copy.sum_squared_is_minus_8_times_E1_plus_E2", mul(A, A) == lin((-8, E12)))
check("copy.each_chirality_cubed_is_minus_3_times_itself",
      mul(mul(K234, K234), K234) == lin((-3, K234)) and mul(mul(K134, K134), K134) == lin((-3, K134)))


def W(x, y):
    """I + (x-1)(E1+E2) - y (K234+K134):  x = cos(theta), y = sin(theta)/(2 sqrt2)."""
    return lin((1, I16), (x - 1, E12), (-y, A))


# ---------- part 3: one cell of the recorded pair is not enough ----------

singlet = [[Fr(0)] * 4 for _ in range(4)]
singlet[1][1] = singlet[2][2] = half
singlet[1][2] = singlet[2][1] = -half
I4 = eye(4)


def ptrace34(m):
    out = [[Fr(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            out[i][j] = sum(m[i * 4 + k][j * 4 + k] for k in range(4))
    return out


def scalar(m):
    return m == lin((m[0][0], I4))


R0 = kron(I4, singlet)
blind = {p: scalar(ptrace34(mul(R0, m))) for p, m in ALL4.items()}
fixes_cell_1 = [p for p in ALL4 if p[0] == 0]
check("blind.readings_on_cells_234_do_not_depend_on_the_state_of_pair_12",
      all(blind[p] for p in fixes_cell_1) and len(fixes_cell_1) == 6)
check("blind.relabellings_that_move_cell_1_can_depend_on_it",
      sum(1 for p in ALL4 if not blind[p]) > 0, sum(1 for p in ALL4 if not blind[p]))

# ---------- part 4: one gate of the mother model on cells (1,2,3) ----------
# g = P + x0 Q + r K - i (p X + q Y),  x0^2 + p^2 + 3 q^2 + 3 r^2 = 1,
# X = S12 - P (X^2 = Q), Y = S23 - S13 (Y^2 = 3Q), K = S12 S23 - S23 S12 (K^2 = -3Q).
# z = x0 - i p is the complex number of the induced record on pair (1,2).

P123 = lin((Fr(1, 3), S12), (Fr(1, 3), S23), (Fr(1, 3), S13))
Q123 = lin((1, I16), (-1, P123))
X = lin((1, S12), (-1, P123))
Y = lin((1, S23), (-1, S13))
K123 = comm(S12, S23)
check("triple.frame", mul(X, X) == Q123 and mul(Y, Y) == lin((3, Q123)) and mul(K123, K123) == lin((-3, Q123))
      and mul(X, Y) == lin((-1, mul(Y, X))) and mul(X, K123) == lin((-1, mul(K123, X))))


def gate_parts(x0, p, q, r):
    return lin((1, P123), (x0, Q123), (r, K123)), lin((-p, X), (-q, Y))


unitary_ok = True
for x0, p, q, r in [(Fr(3, 10), Fr(4, 10), Fr(3, 10), Fr(4, 10)), (Fr(0), Fr(1, 2), Fr(3, 10), Fr(4, 10)),
                    (Fr(-1), Fr(0), Fr(0), Fr(0)), (Fr(1, 2), Fr(0), Fr(3, 10), Fr(4, 10))]:
    assert x0 * x0 + p * p + 3 * q * q + 3 * r * r == 1
    a, b = gate_parts(x0, p, q, r)
    if lin((1, mul(a, tp(a))), (1, mul(b, tp(b)))) != I16 or mul(b, tp(a)) != mul(a, tp(b)):
        unitary_ok = False
check("triple.sample_gates_are_unitary", unitary_ok)


def vec(*amps):
    v = [Fr(0)] * 16
    for idx, a in amps:
        v[idx] = Fr(a)
    return v


def apply(m, v):
    return [sum(x * y for x, y in zip(row, v) if x and y) for row in m]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def idx(b1, b2, b3, b4):
    return (b1 << 3) | (b2 << 2) | (b3 << 1) | b4


STARTS = {
    # (vector, squared norm)
    "triplet_up_up": (vec((idx(0, 0, 0, 1), 1), (idx(0, 0, 1, 0), -1)), 2),
    "triplet_zero": (vec((idx(0, 1, 0, 1), 1), (idx(0, 1, 1, 0), -1), (idx(1, 0, 0, 1), 1), (idx(1, 0, 1, 0), -1)), 4),
    "singlet": (vec((idx(0, 1, 0, 1), 1), (idx(0, 1, 1, 0), -1), (idx(1, 0, 0, 1), -1), (idx(1, 0, 1, 0), 1)), 4),
}


def grams(start):
    """Probability of outcome k after the gate = [1,x0,r] G_re [1,x0,r]^t + [p,q] G_im [p,q]^t."""
    v, n2 = STARTS[start]
    out = {}
    for k, proj in E.items():
        re = [apply(proj, apply(m, v)) for m in (P123, Q123, K123)]
        im = [apply(proj, apply(m, v)) for m in (X, Y)]
        out[k] = ([[dot(a, b) / n2 for b in re] for a in re], [[dot(a, b) / n2 for b in im] for a in im])
    return out


def F(rows):
    return [[Fr(x) for x in row] for row in rows]


Z3, Z2 = F([[0, 0, 0]] * 3), F([[0, 0]] * 2)
n9 = Fr(1, 9)
WANT_TRIPLET = {
    "++": (F([[2 * n9, -2 * n9, 0], [-2 * n9, 2 * n9, 0], [0, 0, 0]]), F([[2 * n9, 0], [0, 0]])),  # (2/9)|1-z|^2
    "+-": (F([[4 * n9, 2 * n9, 0], [2 * n9, n9, 0], [0, 0, 0]]), F([[n9, 0], [0, 0]])),            # (1/9)|2+z|^2
    "-+": (F([[0, 0, 0], [0, 0, 0], [0, 0, 1]]), F([[0, 0], [0, 1]])),                          # q^2+r^2=(1-|z|^2)/3
    "--": (Z3, Z2),
}
WANT_SINGLET = {
    "++": (F([[0, 0, 0], [0, 0, 0], [0, 0, 3]]), F([[0, 0], [0, 3]])),                          # 1-|z|^2
    "+-": (Z3, Z2),
    "-+": (Z3, Z2),
    "--": (F([[0, 0, 0], [0, 1, 0], [0, 0, 0]]), F([[1, 0], [0, 0]])),                          # |z|^2
}
check("triple.outcome_probabilities_from_a_triplet_pair", grams("triplet_up_up") == WANT_TRIPLET
      and grams("triplet_zero") == WANT_TRIPLET)
check("triple.outcome_probabilities_from_a_singlet_pair", grams("singlet") == WANT_SINGLET)

# the 24 Hurwitz gates, in the frame of hurwitz_gates.py:  p^2 = (x1-x2)^2 / 2
units = []
for sgn in (1, -1):
    for k in range(4):
        u = [Fr(0)] * 4
        u[k] = Fr(sgn)
        units.append(tuple(u))
for signs in itertools.product((1, -1), repeat=4):
    units.append(tuple(Fr(s, 2) for s in signs))
table = {}
best = Fr(0)
for x0, x1, x2, x3 in units:
    p2 = (x1 - x2) ** 2 / 2
    rest = 1 - x0 * x0 - p2                       # = 3(q^2+r^2) = 1-|z|^2
    copy = Fr(2, 9) * ((1 - x0) ** 2 + p2)        # outcome (+,+) from a triplet pair
    s34_trip = copy + rest / 3                    # P(S34=+ | pair (1,2) was triplet)
    s34_sing = rest                               # P(S34=+ | pair (1,2) was singlet)
    lam = ((1 + 2 * x0) ** 2 + 4 * p2) / 9        # seed correlation of hurwitz_gates.py
    assert lam + copy == (3 - 2 * rest) / 3       # lambda + copy = (1+2|z|^2)/3
    best = max(best, copy)
    key = "S34+|triplet=%s S34+|singlet=%s S12_flips=%s" % (fs(s34_trip), fs(s34_sing), fs(rest / 3))
    table[key] = table.get(key, 0) + 1
check("triple.hurwitz_gates_record_table", sum(table.values()) == 24 and best == Fr(8, 9), table)

U8 = lin((2, P123), (-1, I16))                    # the Hurwitz gate x = -1
c8 = mul(mul(E2, U8), E1)
check("triple.gate_x_minus_1_commutes_with_S12_and_copies_with_probability_8_9",
      comm(U8, S12) == zeros(16) and c8 == lin((Fr(4, 3), T)) and Fr(4, 3) ** 2 / 2 == Fr(8, 9))

# ---------- part 5: words of rational chirality gates; rational gates never copy fully ----------


def chir_gate(K, t):
    """exp(a K) with tan(sqrt3 a / 2) = sqrt3 t: a rational orthogonal matrix."""
    t = Fr(t)
    return lin((1, I16), (2 * t / (1 + 3 * t * t), K), (2 * t * t / (1 + 3 * t * t), mul(K, K)))


C234 = mul(S23, S34)
P234 = lin((Fr(1, 3), S23), (Fr(1, 3), S34), (Fr(1, 3), S24))
check("word.rational_chirality_gates_are_orthogonal_and_contain_the_hurwitz_ones",
      all(mul(chir_gate(K234, t), tp(chir_gate(K234, t))) == I16 for t in (1, Fr(-1, 3), 7, Fr(7, 9)))
      and chir_gate(K234, 1) == C234 and chir_gate(K234, Fr(-1, 3)) == lin((2, P234), (-1, C234)))


def word(t, u):
    return mul(mul(chir_gate(K234, t), chir_gate(K134, u)), mul(chir_gate(K234, u), chir_gate(K134, t)))


words = {}
words_ok = True
for t, u in [(Fr(1), Fr(-1, 3)), (Fr(7), Fr(7, 9)), (Fr(1, 7), Fr(-1, 17)), (Fr(41), Fr(41, 57))]:
    if 2 * t * u - 2 * t * t * u * u + t * t - u * u != 0:
        words_ok = False
    m = word(t, u)
    x = 1 + tr(mul(lin((1, m), (-1, I16)), E12)) / 6
    y = tr(mul(lin((1, m), (-1, I16)), A)) / 48           # tr(A A^t) = 48
    if m != W(x, y) or x * x + 8 * y * y != 1:
        words_ok = False
    words["t=%s u=%s" % (fs(t), fs(u))] = {"cos": fs(x), "copy_probability": fs(1 - x * x)}
check("word.four_chirality_gates_give_an_exact_copy_gate", words_ok, words)
check("word.the_hurwitz_word_has_cos_minus_7_9", words["t=1 u=-1/3"] == {"cos": "-7/9", "copy_probability": "32/81"})
off = word(Fr(1), Fr(1, 2))
check("word.a_pair_off_the_curve_does_not_preserve_S12", comm(off, S12) != zeros(16))

# powers of the Hurwitz word never return to the identity: 2cos(n theta) has denominator 9^n
c_prev, c_cur = Fr(2), Fr(-14, 9)
dens = [c_cur.denominator]
for n in range(2, 9):
    c_prev, c_cur = c_cur, Fr(-14, 9) * c_cur - c_prev
    dens.append(c_cur.denominator)
check("word.powers_of_the_hurwitz_word_have_denominators_9^n", dens == [9 ** n for n in range(1, 9)], dens)

# every relabelling sends the (+,-) block into the (+,+) block through a rational multiple of T
cs = set()
schur_ok = True
for m in ALL4.values():
    blk = mul(mul(E2, m), E1)
    c = tr(mul(tp(T), blk)) / tr(mul(tp(T), T))
    if blk != lin((c, T)):
        schur_ok = False
    cs.add(c)
check("rational.block_from_E1_to_E2_is_a_rational_multiple_of_T", schur_ok, sorted(fs(c) for c in cs))
# so a gate with real rational entries has copy probability c^2/2, c rational: never 1.
pell = {}
pell_ok = True
for x, y in [(Fr(1, 3), Fr(1, 3)), (Fr(1, 17), Fr(6, 17)), (Fr(1, 99), Fr(35, 99))]:
    m = W(x, y)
    c = tr(mul(tp(T), mul(mul(E2, m), E1))) / tr(mul(tp(T), T))
    if mul(m, tp(m)) != I16 or comm(m, S12) != zeros(16) or c * c / 2 != 1 - x * x:
        pell_ok = False
    pell["cos=%s" % fs(x)] = fs(c * c / 2)
check("rational.copy_gates_with_probability_8_9_288_289_9800_9801", pell_ok
      and list(pell.values()) == ["8/9", "288/289", "9800/9801"], pell)
# with Gaussian rational entries a complete copy exists: U = I - E1 - E2 + (1+i) T + (1-i) T^t
Ure = lin((1, I16), (-1, E12), (1, T), (1, tp(T)))
Uim = lin((1, T), (-1, tp(T)))
check("rational.gaussian_rational_gate_copies_completely",
      lin((1, mul(Ure, tp(Ure))), (1, mul(Uim, tp(Uim)))) == I16 and mul(Uim, tp(Ure)) == mul(Ure, tp(Uim))
      and comm(Ure, S12) == zeros(16) and comm(Uim, S12) == zeros(16)
      and mul(mul(E2, Ure), E1) == T and mul(mul(E2, Uim), E1) == T and mul(E1, mul(Ure, E1)) == zeros(16))

# ---------- part 6: complex gates that preserve S12 ----------
# A background-free gate that commutes with S12 acts by a phase on each of the blocks
# spin 2, (-,+), (-,-), (+,+) spin 0, and by a 2x2 unitary on the two spin-1 copies E1, E2.
P0 = mul(lin((1, J2), (-2, I16)), lin((Fr(1, 12), J2), (Fr(-6, 12), I16)))      # total spin 0: J2 = 0
P2 = mul(lin((Fr(1, 6), J2)), lin((Fr(1, 4), J2), (Fr(-2, 4), I16)))              # total spin 2: J2 = 6
E00 = mul(E["++"], P0)                                                          # both pairs triplet, total spin 0
blocks = [P2, E["-+"], E["--"], E00, E1, E2]
check("complex.block_decomposition", lin(*[(1, b) for b in blocks]) == I16
      and [fs(tr(b)) for b in blocks] == ["5", "3", "1", "1", "3", "3"]
      and all(mul(b, b) == b and comm(b, S12) == zeros(16) for b in blocks))
# phases on four blocks and a 2x2 unitary: 4 + 4 = 8 real parameters, the 8 of part 1


def cmul(a, b):
    return (lin((1, mul(a[0], b[0])), (-1, mul(a[1], b[1]))), lin((1, mul(a[0], b[1])), (1, mul(a[1], b[0]))))


def cdag(a):
    return (tp(a[0]), lin((-1, tp(a[1]))))


def phase_gate(proj, c, s_):
    """I + (c + i s - 1) proj."""
    return (lin((1, I16), (c - 1, proj)), lin((s_, proj)))


def ptrace34c(m):
    return (ptrace34(m[0]), ptrace34(m[1]))


I2 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
PX = [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]
PZ = [[Fr(1), Fr(0)], [Fr(0), Fr(-1)]]
PW = [[Fr(0), Fr(-1)], [Fr(1), Fr(0)]]            # Y = i * PW
SW2 = swap(2, 0, 1)
TRIP = lin((half, I4), (half, SW2))
complex_ok = True
x_, y_ = Fr(1, 3), Fr(1, 3)                       # W with cos = 1/3
c1, s1 = Fr(3, 5), Fr(4, 5)                       # phase on the E1 block
c0, s0 = Fr(5, 13), Fr(12, 13)                    # phase on the (-,-) block
c2, s2_ = Fr(-7, 25), Fr(24, 25)                  # phase on the (+,+) spin-0 block: must not matter
U = cmul((W(x_, y_), zeros(16)), cmul(phase_gate(E1, c1, s1), cmul(phase_gate(E["--"], c0, s0), phase_gate(E00, c2, s2_))))
Ud = cdag(U)
unit = cmul(U, Ud)
if unit[0] != I16 or unit[1] != zeros(16) or comm(U[0], S12) != zeros(16) or comm(U[1], S12) != zeros(16):
    complex_ok = False
# relative phase of the triplet against the singlet of pair (1,2): (c1 + i s1) * conj(c0 + i s0)
cp, sp = c1 * c0 + s1 * s0, s1 * c0 - c1 * s0
V = (lin((1, I4), (cp - 1, TRIP)), lin((sp, TRIP)))
Vd = (V[0], lin((-1, V[1])))


Wr = W(x_, y_)
for a in (I2, PX, PZ, PW):
    for b in (I2, PX, PZ, PW):
        rho = kron(a, b)
        R = kron(rho, singlet)
        out = ptrace34c(cmul(cmul(U, (R, zeros(16))), Ud))
        ref0 = ptrace34(mul(mul(Wr, R), tp(Wr)))
        ref = cmul(cmul(V, (ref0, [[Fr(0)] * 4 for _ in range(4)])), Vd)
        if out != ref:
            complex_ok = False
check("complex.S12_preserving_gate_induces_the_real_record_followed_by_a_partial_exchange", complex_ok,
      {"cos": fs(x_), "relative_phase": "%s + %s i" % (fs(cp), fs(sp))})

print(json.dumps(RESULT, ensure_ascii=False, indent=2, sort_keys=True))
if FAILED:
    print("FAILED: " + ", ".join(FAILED), file=sys.stderr)
    sys.exit(1)
