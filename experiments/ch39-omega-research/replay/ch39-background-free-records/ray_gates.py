#!/usr/bin/env python3
"""Exact check: gates on rays through integer quaternions are integral at 2, so they never copy completely.

Four two-level cells, as in hurwitz_words.py.  A gate of the mother model on a triple
of cells is g(x), x a unit quaternion.  Here x = q/|q| for a nonzero integer
quaternion q (a rational ray), N = |q|^2.  On the basis "one cell down, three up",
with r = sqrt(-2) and C the cyclic relabelling of the triple,

    3 g(x) = (1 + 2 x0) + (1 - x0 - s) C + (1 - x0 + s) C^-1
             - r ((x1-x2) S_ab + (x2-x3) S_bc + (x3-x1) S_ca),      s = x1 + x2 + x3.

Checked here:
  1. for every primitive q with |q_i| <= 4:  N = 2^e N' with N' odd and e in {0,1,2},
     and the parities that make  2 q0/sqrt N,  (q0 +- (q1+q2+q3))/sqrt N  and
     sqrt(-2) (q_i - q_j)/sqrt N  integral at 2;
  2. the 48 gates of the binary octahedral group on each triple (N = 1, 2, 4), exactly in
     Z[i, sqrt2][1/3]: entries (a + b i + c sqrt2 + d i sqrt2)/3, unitary, closed under
     multiplication, and modulo the prime above 2 each is a relabelling of its triple;
  3. all words of at most 2 of these gates: none copies completely; the write
     probabilities of the words that preserve S12, for at most 2 and at most 3 gates.

A complete copy needs U(e3 - e4) = b (e1 + e2 - e3 - e4) with |b|^2 = 1/2, and such a b is
not integral at 2.  That step is a hand argument; it is not something a program can check.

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


# ---------- part 1: parities for integer quaternions ----------

parity_ok = True
counts = {0: 0, 1: 0, 2: 0}
for q in itertools.product(range(-4, 5), repeat=4):
    if not any(q) or math.gcd(*q) != 1:
        continue
    n = sum(v * v for v in q)
    e = 0
    while n % 2 == 0:
        n //= 2
        e += 1
    if e > 2:
        parity_ok = False
        continue
    counts[e] += 1
    q0, q1, q2, q3 = q
    plus, minus = q0 + q1 + q2 + q3, q0 - q1 - q2 - q3
    diffs = (q1 - q2, q2 - q3, q3 - q1)
    if e == 1 and (plus % 2 or minus % 2):
        # 2/sqrt N = sqrt N / N' is integral at 2; so is (even)/sqrt N; (sqrt(-2)/sqrt N)^2 = -1/N'
        parity_ok = False
    if e == 2 and (plus % 2 or minus % 2 or any(d % 2 for d in diffs) or any(v % 2 == 0 for v in q)):
        # sqrt N = 2 sqrt N'; q0/sqrt N' ; (even)/(2 sqrt N')
        parity_ok = False
check("rays.parities_make_every_integer_ray_gate_integral_at_2", parity_ok,
      {"primitive_q_with_entries_up_to_4": sum(counts.values()),
       "N_odd": counts[0], "N_twice_odd": counts[1], "N_four_times_odd": counts[2]})

# ---------- Z[i, s], s = sqrt2: numbers are (a, b, c, d) = a + b i + c s + d i s ----------


def zmul(u, v):
    a1, b1, c1, d1 = u
    a2, b2, c2, d2 = v
    return (a1 * a2 - b1 * b2 + 2 * c1 * c2 - 2 * d1 * d2,
            a1 * b2 + b1 * a2 + 2 * c1 * d2 + 2 * d1 * c2,
            a1 * c2 + c1 * a2 - b1 * d2 - d1 * b2,
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2)


ZERO = (0, 0, 0, 0)
ONE_ = (1, 0, 0, 0)


def mmul(a, b):
    ka, ra = a
    kb, rb = b
    cols = list(zip(*rb))
    out = []
    for row in ra:
        new = []
        for col in cols:
            acc = [0, 0, 0, 0]
            for u, v in zip(row, col):
                if u != ZERO and v != ZERO:
                    p = zmul(u, v)
                    acc[0] += p[0]
                    acc[1] += p[1]
                    acc[2] += p[2]
                    acc[3] += p[3]
            new.append(tuple(acc))
        out.append(tuple(new))
    return reduce3(ka + kb, tuple(out))


def reduce3(k, rows):
    while k > 0 and all(x % 3 == 0 for row in rows for u in row for x in u):
        rows = tuple(tuple(tuple(x // 3 for x in u) for u in row) for row in rows)
        k -= 1
    return (k, rows)


def dagger(a):
    k, rows = a
    d = len(rows)
    return (k, tuple(tuple((rows[j][i][0], -rows[j][i][1], rows[j][i][2], -rows[j][i][3]) for j in range(d))
                     for i in range(d)))


def ident(d):
    return (0, tuple(tuple(ONE_ if i == j else ZERO for j in range(d)) for i in range(d)))


def perm_matrix(images):
    d = len(images)
    return (0, tuple(tuple(ONE_ if images[j] == i else ZERO for j in range(d)) for i in range(d)))


PAIRINGS = [frozenset({frozenset({0, 1}), frozenset({2, 3})}),
            frozenset({frozenset({0, 2}), frozenset({1, 3})}),
            frozenset({frozenset({0, 3}), frozenset({1, 2})})]


def relabel(perm):
    pairs = [PAIRINGS.index(frozenset(frozenset(perm[c] for c in pair) for pair in p)) for p in PAIRINGS]
    return (perm_matrix(perm), perm_matrix(pairs))


def transposition(i, j):
    p = list(range(4))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def compose(p, q):
    return tuple(p[q[j]] for j in range(4))


IDP = tuple(range(4))
TRIPLES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]

# A component of x is (u, v) = u + v sqrt2 with Fractions u, v.
R0 = (Fr(0), Fr(0))


def radd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def rneg(x):
    return (-x[0], -x[1])


def rscale(x, c):
    return (x[0] * c, x[1] * c)


def combo(terms, d):
    """terms: (coefficient, matrix); coefficient = (a, b, c, d) Fractions for a + b i + c s + d i s."""
    acc = [[[Fr(0)] * 4 for _ in range(d)] for _ in range(d)]
    for cf, (_, rows) in terms:
        for i in range(d):
            for j in range(d):
                if rows[i][j][0]:
                    for t in range(4):
                        acc[i][j][t] += cf[t]
    k = 0
    while any((x * 3 ** k).denominator != 1 for row in acc for u in row for x in u):
        k += 1
        if k > 3:
            raise ValueError("an entry has a denominator that is not a power of 3")
    rows = tuple(tuple(tuple(int(x * 3 ** k) for x in u) for u in row) for row in acc)
    return reduce3(k, rows)


def gate(triple, x):
    """x: four components (u, v) = u + v sqrt2.  sqrt(-2) = i sqrt2, and sqrt(-2) * sqrt2 = 2 i."""
    a, b, c = triple
    tab, tbc, tca = transposition(a, b), transposition(b, c), transposition(c, a)
    cyc, cinv = compose(tab, tbc), compose(tbc, tab)
    x0, x1, x2, x3 = x
    sig = radd(radd(x1, x2), x3)
    third = Fr(1, 3)

    def real(y):                       # (u + v s) -> a + c s
        return (y[0], Fr(0), y[1], Fr(0))

    def times_r(y):                    # (u + v s) * i s = 2 v i + u i s
        return (Fr(0), 2 * y[1], Fr(0), y[0])

    one_minus_x0 = (1 - x0[0], -x0[1])
    coeff = {IDP: real(x0), cyc: real(rscale(sig, -third)), cinv: real(rscale(sig, third))}
    for t, diff in ((tab, radd(x1, rneg(x2))), (tbc, radd(x2, rneg(x3))), (tca, radd(x3, rneg(x1)))):
        re = real(rscale(one_minus_x0, third))
        im = times_r(rscale(diff, -third))
        coeff[t] = tuple(re[k] + im[k] for k in range(4))
    return tuple(combo([(cf, relabel(p)[which]) for p, cf in coeff.items()], d) for which, d in ((0, 4), (1, 3)))


UNITS = []
for kk in range(4):
    for sg in (1, -1):
        v = [R0] * 4
        v[kk] = (Fr(sg), Fr(0))
        UNITS.append(tuple(v))
for signs in itertools.product((Fr(1, 2), Fr(-1, 2)), repeat=4):
    UNITS.append(tuple((s, Fr(0)) for s in signs))
for i, j in itertools.combinations(range(4), 2):
    for si, sj in itertools.product((1, -1), repeat=2):
        v = [R0] * 4
        v[i] = (Fr(0), Fr(si, 2))          # +-1/sqrt2 = +- sqrt2/2
        v[j] = (Fr(0), Fr(sj, 2))
        UNITS.append(tuple(v))

GENS = {(t, x): gate(t, x) for t in TRIPLES for x in UNITS}
ONE = (ident(4), ident(3))


def pmul(u, v):
    return (mmul(u[0], v[0]), mmul(u[1], v[1]))


def pdag(u):
    return (dagger(u[0]), dagger(u[1]))


distinct = set(GENS.values())
check("octahedral.count", len(UNITS) == 48 and len(distinct) == 4 * 47 + 1 and ONE in distinct,
      {"gates_per_triple": 48, "distinct_non_identity_gates": len(distinct) - 1})
check("octahedral.entries_are_(a+bi+c*sqrt2+d*i*sqrt2)/3", all(m[0] <= 1 and m3[0] <= 1 for m, m3 in distinct))
check("octahedral.unitary", all(pmul(u, pdag(u)) == ONE for u in distinct))
closed = True
for t in TRIPLES:
    group = {GENS[(t, x)] for x in UNITS}
    if len(group) != 48 or any(pmul(u, v) not in group for u in group for v in group):
        closed = False
check("octahedral.the_48_gates_of_a_triple_are_closed_under_multiplication", closed)


def reduce_mod_2(m):
    """i -> 1, sqrt2 -> 0, 1/3 -> 1: a ring map onto the field with two elements."""
    return tuple(tuple((u[0] + u[1]) % 2 for u in row) for row in m[1])


PERMS = {reduce_mod_2(relabel(p)[0]): p for p in itertools.permutations(range(4))}
red_ok = True
for t in TRIPLES:
    kinds = {}
    for x in UNITS:
        r = reduce_mod_2(GENS[(t, x)][0])
        if r not in PERMS or any(PERMS[r][c] != c for c in range(4) if c not in t):
            red_ok = False
            continue
        kinds[PERMS[r]] = kinds.get(PERMS[r], 0) + 1
    if sorted(kinds.values()) != [8] * 6:
        red_ok = False
check("octahedral.each_gate_reduces_to_a_relabelling_of_its_triple", red_ok)

# ---------- words ----------

S12 = relabel(transposition(0, 1))


def commutes_with_s12(u):
    return pmul(u, S12) == pmul(S12, u)


def write_probability(u):
    """w = 2 |b|^2, 2b = first + second coordinate of U(e3 - e4); returned as (p, r) with w = p + r sqrt2."""
    k, rows = u[0]
    v0 = tuple(rows[0][2][t] - rows[0][3][t] for t in range(4))
    v1 = tuple(rows[1][2][t] - rows[1][3][t] for t in range(4))
    two_b = tuple(v0[t] + v1[t] for t in range(4))
    n = zmul(two_b, (two_b[0], -two_b[1], two_b[2], -two_b[3]))
    assert n[1] == 0 and n[3] == 0
    return (Fr(n[0], 2 * 9 ** k), Fr(n[2], 2 * 9 ** k))


def show(w):
    return str(w[0]) if w[1] == 0 else "%s + %s*sqrt2" % (w[0], w[1])


GEN_LIST = sorted(distinct - {ONE})
L2 = set()
for u in GEN_LIST:
    for v in GEN_LIST:
        L2.add(pmul(u, v))
check("words.at_most_2_gates", ONE in L2 and set(GEN_LIST) <= L2, {"distinct": len(L2)})
all_w = {write_probability(u) for u in L2}
check("copy.no_word_of_at_most_2_gates_copies_completely", (Fr(1), Fr(0)) not in all_w,
      {"distinct_write_probabilities": len(all_w)})
H1 = [u for u in GEN_LIST if commutes_with_s12(u)]
H2 = [u for u in L2 if commutes_with_s12(u)]
check("copy.words_preserving_S12.one_gate", sorted({show(write_probability(u)) for u in H1}) == ["4/9", "8/9"],
      {"gates": len(H1)})
w2 = {write_probability(u) for u in H2}
check("copy.words_preserving_S12.at_most_2_gates",
      all(w[1] == 0 for w in w2)
      and sorted(w[0] for w in w2) == [Fr(0), Fr(8, 81), Fr(32, 81), Fr(4, 9), Fr(52, 81), Fr(8, 9), Fr(80, 81)],
      {"gates": len(H2), "write_probabilities": [str(w[0]) for w in sorted(w2)]})

# at most 3 gates, preserving S12:  U = A B,  A in L2,  B one gate,  A^-1 S12 A = B S12 B^-1
right = {}
for v in GEN_LIST + [ONE]:
    right.setdefault(pmul(pmul(v, S12), pdag(v)), []).append(v)
H3 = set()
for u in L2:
    for v in right.get(pmul(pmul(pdag(u), S12), u), ()):
        H3.add(pmul(u, v))
w3 = {write_probability(u) for u in H3}
def sqrt2_sign(a, b):
    """exact sign of a + b sqrt2 for rational a, b"""
    if a >= 0 and b >= 0:
        return 1 if (a > 0 or b > 0) else 0
    if a <= 0 and b <= 0:
        return -1 if (a < 0 or b < 0) else 0
    d = a * a - 2 * b * b                      # a, b of opposite signs: compare a^2 with 2 b^2
    return 0 if d == 0 else (1 if (d > 0) == (a > 0) else -1)


best3 = None
for w in sorted(w3):
    if best3 is None or sqrt2_sign(w[0] - best3[0], w[1] - best3[1]) > 0:
        best3 = w
check("copy.words_preserving_S12.at_most_3_gates", (Fr(1), Fr(0)) not in w3 and all(commutes_with_s12(u) for u in H3),
      {"gates": len(H3), "distinct_write_probabilities": len(w3), "largest": show(best3)})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
