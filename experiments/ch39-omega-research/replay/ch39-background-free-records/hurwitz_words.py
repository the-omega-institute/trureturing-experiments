#!/usr/bin/env python3
"""Exact check: no finite word of Hurwitz gates copies a pair record completely.

Four two-level cells.  S12 is the record on pair (1,2); pair (3,4) starts in the
singlet.  A gate copies completely when a reading of S34 afterwards always
agrees with S12.  For a gate that preserves S12 this is  w = 1, where w is the
probability that a triplet pair (1,2) turns the singlet pair (3,4) into a triplet.

The gates are words in the 24 Hurwitz gates of the mother model on each of the
four triples of cells (frame of hurwitz_gates.py).  With r = sqrt(-2):

    g(x) = P + x0 Q - (x1+x2+x3)/3 (C - C^-1)
             - r/3 ((x1-x2) S_ab + (x2-x3) S_bc + (x3-x1) S_ca)

This is the gate of hurwitz_gates.py with -i s_k written out: it is multiplicative
on quaternions, the cyclic relabelling of a triple is one of its 24 gates, and the
set is invariant under relabelling the cells (all three re-checked below).

Checked here, all in exact arithmetic in Z[sqrt(-2)][1/3]:
  1. on the basis "one cell down, three up" every Hurwitz gate has entries
     (m + n r)/3 with integers m, n, and is unitary;
  2. modulo r it is the identity or a cyclic relabelling of its triple, so every
     word reduces to an even relabelling of the four cells;
  3. hence a word of L gates has  w = |c|^2/2  with  3^L c  in Z[r],  w is never 1,
     and for a word that preserves S12  1 - w >= 9^-L  and  w  lies in 8 Z[1/3];
  4. the exact table of w for all words of at most 4 gates that preserve S12,
     and explicit words reaching 6272/6561 (4 gates) and 6536/6561 (5 gates).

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


# ---------- Z[r], r*r = -2: numbers are pairs (m, n) = m + n r ----------

def zmul(u, v):
    return (u[0] * v[0] - 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def norm(u):
    return u[0] * u[0] + 2 * u[1] * u[1]


# A matrix is (k, rows): the entries are rows[i][j] / 3^k, rows[i][j] in Z[r].

def mmul(a, b):
    ka, ra = a
    kb, rb = b
    d = len(ra)
    cols = list(zip(*rb))
    out = []
    for row in ra:
        new = []
        for col in cols:
            m = n = 0
            for u, v in zip(row, col):
                if (u[0] or u[1]) and (v[0] or v[1]):
                    m += u[0] * v[0] - 2 * u[1] * v[1]
                    n += u[0] * v[1] + u[1] * v[0]
            new.append((m, n))
        out.append(tuple(new))
    return reduce3(ka + kb, tuple(out))


def reduce3(k, rows):
    while k > 0 and all(u[0] % 3 == 0 and u[1] % 3 == 0 for row in rows for u in row):
        rows = tuple(tuple((u[0] // 3, u[1] // 3) for u in row) for row in rows)
        k -= 1
    return (k, rows)


def dagger(a):
    k, rows = a
    return (k, tuple(tuple((rows[j][i][0], -rows[j][i][1]) for j in range(len(rows))) for i in range(len(rows))))


def ident(d):
    return (0, tuple(tuple((1, 0) if i == j else (0, 0) for j in range(d)) for i in range(d)))


def perm_matrix(images):
    """Basis vector j goes to basis vector images[j]."""
    d = len(images)
    return (0, tuple(tuple((1, 0) if images[j] == i else (0, 0) for j in range(d)) for i in range(d)))


# ---------- the two modules ----------
# "One cell down": basis e_1..e_4, a relabelling permutes them.  It carries total spin 2
# (the sum of the e_j) and the three-dimensional multiplicity space of total spin 1.
# "Pairings": the three ways to split the cells into two pairs; it carries the
# two-dimensional multiplicity space of total spin 0.

PAIRINGS = [frozenset({frozenset({0, 1}), frozenset({2, 3})}),
            frozenset({frozenset({0, 2}), frozenset({1, 3})}),
            frozenset({frozenset({0, 3}), frozenset({1, 2})})]


def relabel(perm):
    """perm[j] = new place of cell j; returns the pair (4x4, 3x3)."""
    pairs = []
    for p in PAIRINGS:
        q = frozenset(frozenset(perm[c] for c in pair) for pair in p)
        pairs.append(PAIRINGS.index(q))
    return (perm_matrix(perm), perm_matrix(pairs))


def transposition(i, j):
    p = list(range(4))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def compose(p, q):
    """First q, then p."""
    return tuple(p[q[j]] for j in range(4))


def combo(terms, d):
    """Sum of Fraction-pair coefficients times permutation matrices, as a (k, rows) matrix."""
    acc = [[[Fr(0), Fr(0)] for _ in range(d)] for _ in range(d)]
    for (cm, cn), (_, rows) in terms:
        for i in range(d):
            for j in range(d):
                if rows[i][j][0]:
                    acc[i][j][0] += cm
                    acc[i][j][1] += cn
    k = 0
    while any((x * 3 ** k).denominator != 1 for row in acc for u in row for x in u):
        k += 1
        if k > 3:
            raise ValueError("denominator is not a power of 3")
    rows = tuple(tuple((int(u[0] * 3 ** k), int(u[1] * 3 ** k)) for u in row) for row in acc)
    return reduce3(k, rows)


UNITS = []
for kk in range(4):
    for sg in (1, -1):
        v = [Fr(0)] * 4
        v[kk] = Fr(sg)
        UNITS.append(tuple(v))
for signs in itertools.product((Fr(1, 2), Fr(-1, 2)), repeat=4):
    UNITS.append(tuple(signs))

TRIPLES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
IDP = tuple(range(4))


def gate(triple, x):
    a, b, c = triple
    tab, tbc, tca = transposition(a, b), transposition(b, c), transposition(c, a)
    cyc = compose(tab, tbc)
    cinv = compose(tbc, tab)
    x0, x1, x2, x3 = x
    sig = x1 + x2 + x3
    third = Fr(1, 3)
    coeff = {
        IDP: (x0, Fr(0)),
        tab: ((1 - x0) * third, -(x1 - x2) * third),
        tbc: ((1 - x0) * third, -(x2 - x3) * third),
        tca: ((1 - x0) * third, -(x3 - x1) * third),
        cyc: (-sig * third, Fr(0)),
        cinv: (sig * third, Fr(0)),
    }
    out = []
    for which, d in ((0, 4), (1, 3)):
        out.append(combo([(cf, relabel(p)[which]) for p, cf in coeff.items()], d))
    return tuple(out)


GENS = {}
for t in TRIPLES:
    for x in UNITS:
        GENS[(t, x)] = gate(t, x)
ONE = (ident(4), ident(3))
distinct = set(GENS.values())
check("gates.count", len(GENS) == 96 and len(distinct) == 93 and ONE in distinct,
      {"triples": 4, "gates_per_triple": 24, "distinct_non_identity_gates": len(distinct) - 1})
check("gates.entries_are_(m+n*sqrt(-2))/3", all(m[0] <= 1 and m3[0] <= 1 for m, m3 in distinct))


def pmul(u, v):
    return (mmul(u[0], v[0]), mmul(u[1], v[1]))


def pdag(u):
    return (dagger(u[0]), dagger(u[1]))


check("gates.unitary", all(pmul(u, pdag(u)) == ONE for u in distinct))


def qmul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


T012 = (0, 1, 2)
check("frame.gates_multiply_like_quaternions",
      all(pmul(GENS[(t, x)], GENS[(t, y)]) == GENS[(t, qmul(x, y))] for t in TRIPLES for x in UNITS for y in UNITS))
mh = Fr(-1, 2)
check("frame.cyclic_relabelling_is_a_hurwitz_gate",
      all(GENS[((a, b, c), (mh, mh, mh, mh))] == relabel(compose(transposition(a, b), transposition(b, c)))
          for a, b, c in TRIPLES))
S12_PAIR = relabel(transposition(0, 1))
check("frame.gate_set_invariant_under_swapping_cells_1_2",
      all(pmul(pmul(S12_PAIR, GENS[(T012, x)]), S12_PAIR) == GENS[(T012, (x[0], -x[2], -x[1], -x[3]))] for x in UNITS))
TWO_P_MINUS_1 = tuple(combo([((Fr(2, 3), Fr(0)), relabel(transposition(i, j))[w]) for i, j in ((0, 1), (1, 2), (0, 2))]
                            + [((Fr(-1), Fr(0)), relabel(IDP)[w])], d) for w, d in ((0, 4), (1, 3)))
check("frame.gate_x_minus_1_is_2P_minus_1", GENS[(T012, (Fr(-1), Fr(0), Fr(0), Fr(0)))] == TWO_P_MINUS_1)

# ---------- reduction modulo sqrt(-2) ----------


def reduce_mod_r(m):
    """Entries are (m + n r)/3^k; 1/3 = 1 and r = 0 modulo r, so only m mod 2 survives."""
    return tuple(tuple(u[0] % 2 for u in row) for row in m[1])


EVEN = {}
for p in itertools.permutations(range(4)):
    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
    if inv % 2 == 0:
        EVEN[reduce_mod_r(relabel(p)[0])] = p

by_triple = {}
red_ok = True
for (t, x), u in GENS.items():
    r = reduce_mod_r(u[0])
    if r not in EVEN:
        red_ok = False
        continue
    a, b, c = t
    cyc = compose(transposition(a, b), transposition(b, c))
    cinv = compose(transposition(b, c), transposition(a, b))
    kind = {IDP: "identity", cyc: "cycle", cinv: "inverse_cycle"}.get(EVEN[r])
    if kind is None:
        red_ok = False
        continue
    by_triple.setdefault(t, {}).setdefault(kind, 0)
    by_triple[t][kind] += 1
check("mod.each_gate_reduces_to_identity_or_cycle_of_its_triple",
      red_ok and all(v == {"identity": 8, "cycle": 8, "inverse_cycle": 8} for v in by_triple.values()))

# ---------- words ----------

GEN_LIST = sorted(distinct - {ONE})
L1 = set(GEN_LIST)
L2 = set()
for u in GEN_LIST:
    for v in GEN_LIST:
        L2.add(pmul(u, v))
check("words.at_most_2_gates", ONE in L2 and L1 <= L2, {"distinct": len(L2)})
check("mod.every_word_of_at_most_2_gates_reduces_to_an_even_relabelling",
      all(reduce_mod_r(u[0]) in EVEN for u in L2)
      and len({reduce_mod_r(u[0]) for u in L2}) == 12)

S12 = relabel(transposition(0, 1))


def commutes_with_s12(u):
    return pmul(u, S12) == pmul(S12, u)


def copy_data(u):
    """U(e3 - e4) = a (e3 - e4) + b (e1 + e2 - e3 - e4) + d (e1 - e2); returns (k, 2a, 2b, 2d) scaled by 3^k."""
    k, rows = u[0]
    v = [(rows[i][2][0] - rows[i][3][0], rows[i][2][1] - rows[i][3][1]) for i in range(4)]
    two_b = (v[0][0] + v[1][0], v[0][1] + v[1][1])
    two_d = (v[0][0] - v[1][0], v[0][1] - v[1][1])
    two_a = (v[2][0] - v[3][0], v[2][1] - v[3][1])
    assert (v[2][0] + v[3][0], v[2][1] + v[3][1]) == (-two_b[0], -two_b[1])
    return k, two_a, two_b, two_d


def write_probability(u):
    k, _, two_b, _ = copy_data(u)
    return Fr(norm(two_b), 2 * 9 ** k)            # w = 2 |b|^2 = |c|^2 / 2,  c = 2b


def is_power_of_3(n):
    while n % 3 == 0:
        n //= 3
    return n == 1


# every word of at most 2 gates, preserving S12 or not: 4 (1 - w) 9^L is a positive integer
gen_bound_ok = True
best_any = Fr(0)
for u in L2:
    w = write_probability(u)
    k, two_a, two_b, two_d = copy_data(u)
    if 2 * norm(two_a) + 4 * norm(two_b) + 2 * norm(two_d) != 8 * 9 ** k:      # 2|a|^2+4|b|^2+2|d|^2 = 2
        gen_bound_ok = False
    x = 4 * (1 - w) * 81
    if not (w < 1 and x.denominator == 1 and x >= 1 and k <= 2):
        gen_bound_ok = False
    best_any = max(best_any, w)
check("copy.every_word_of_at_most_2_gates_is_incomplete", gen_bound_ok, {"largest_w": str(best_any)})

# words of at most 4 gates that preserve S12: U = A B with A, B in L2 and A^-1 S12 A = B S12 B^-1
L2_list = sorted(L2)
right = {}
for v in L2_list:
    right.setdefault(pmul(pmul(v, S12), pdag(v)), []).append(v)
H4 = set()
for u in L2_list:
    for v in right.get(pmul(pmul(pdag(u), S12), u), ()):
        H4.add(pmul(u, v))
H2 = {u for u in L2 if commutes_with_s12(u)}
H1 = {u for u in L1 if commutes_with_s12(u)}
table = {}
h_ok = True
for u in H4:
    if not commutes_with_s12(u):
        h_ok = False
    w = write_probability(u)
    k, two_a, two_b, two_d = copy_data(u)
    a_num = norm(two_a)                        # |2a|^2 9^k
    if two_d != (0, 0) or two_a[0] % 2 or two_a[1] % 2 or two_b[0] % 2 or two_b[1] % 2:
        h_ok = False
    one_minus = 1 - w
    if one_minus != Fr(a_num, 4 * 9 ** k) or k > 4:
        h_ok = False
    if not (is_power_of_3(one_minus.denominator) and one_minus.numerator % 2 == 1 and one_minus >= Fr(1, 9 ** 4)):
        h_ok = False
    if w.numerator % 8 != 0:
        h_ok = False
    if reduce_mod_r(u[0]) not in (reduce_mod_r(ident(4)), reduce_mod_r(relabel((1, 0, 3, 2))[0])):
        h_ok = False
    table[str(w)] = table.get(str(w), 0) + 1
check("copy.words_preserving_S12.one_gate", {str(write_probability(u)) for u in H1} == {"8/9"} and len(H1) == 2)
check("copy.words_preserving_S12.two_gates", len(H2) == 20
      and {str(write_probability(u)) for u in H2} == {"0", "32/81", "8/9"})
check("copy.words_preserving_S12.at_most_4_gates", h_ok and max(Fr(s) for s in table) == Fr(6272, 6561),
      {"distinct_gates": len(H4), "write_probability_counts": dict(sorted(table.items(), key=lambda kv: Fr(kv[0])))})

# explicit words
HALF_TURN = (Fr(-1), Fr(0), Fr(0), Fr(0))             # g(-1) = 2P - 1
K_PLUS = (Fr(0), Fr(0), Fr(0), Fr(1))
K_MINUS = (Fr(0), Fr(0), Fr(0), Fr(-1))
A = GENS[((0, 1, 2), HALF_TURN)]
B = GENS[((0, 1, 3), HALF_TURN)]
w4 = pmul(pmul(A, B), pmul(A, B))
w5 = pmul(pmul(pmul(A, GENS[((0, 2, 3), K_MINUS)]), B), pmul(GENS[((0, 2, 3), K_PLUS)], A))
check("copy.word_of_4_gates", commutes_with_s12(w4) and write_probability(w4) == Fr(6272, 6561))
check("copy.word_of_5_gates", commutes_with_s12(w5) and write_probability(w5) == Fr(6536, 6561)
      and 1 - write_probability(w5) == Fr(25, 6561) and Fr(25, 6561) >= Fr(1, 9 ** 5))

# A gate with entries in Q(sqrt(-2)) that copies completely:  U = I - E1 - E2 + r (T + T^*).
# On the basis e_1..e_4:  E1 = |u1><u1|/2,  E2 = |u2><u2|/4,  T = |u2><u1|/4,
# u1 = e3 - e4,  u2 = e1 + e2 - e3 - e4.  Entries are Fraction pairs (m, n) = m + n r.
u1 = [0, 0, 1, -1]
u2 = [1, 1, -1, -1]
Uc = [[[Fr(int(i == j)) - Fr(u1[i] * u1[j], 2) - Fr(u2[i] * u2[j], 4), Fr(u2[i] * u1[j] + u1[i] * u2[j], 4)]
       for j in range(4)] for i in range(4)]


def fmul(x, y):
    return [x[0] * y[0] - 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]]


def fmat_mul(a, b):
    out = []
    for i in range(4):
        row = []
        for j in range(4):
            acc = [Fr(0), Fr(0)]
            for k in range(4):
                t = fmul(a[i][k], b[k][j])
                acc = [acc[0] + t[0], acc[1] + t[1]]
            row.append(acc)
        out.append(row)
    return out


Uc_dag = [[[Uc[j][i][0], -Uc[j][i][1]] for j in range(4)] for i in range(4)]
image = [[sum(Uc[i][j][0] * u1[j] for j in range(4)), sum(Uc[i][j][1] * u1[j] for j in range(4))] for i in range(4)]
check("copy.a_complete_copy_over_Q(sqrt(-2))_has_denominator_4",
      fmat_mul(Uc, Uc_dag) == [[[Fr(int(i == j)), Fr(0)] for j in range(4)] for i in range(4)]
      and image == [[Fr(0), Fr(u2[i], 2)] for i in range(4)]            # U u1 = (r/2) u2 : b = r/2, |b|^2 = 1/2
      and max(x.denominator for row in Uc for e in row for x in e) == 4)

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
