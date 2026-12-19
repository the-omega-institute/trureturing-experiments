#!/usr/bin/env python3
"""Integrality at the prime 2: rational rotations, the model's gates and record amplitudes.

A state is "integral at 2" when every Pauli-string expectation is integral at 2; for
rational expectations this means an odd denominator.  Gates g(x) with rational x that is
not a Hurwitz unit give expectations a + b sqrt2 in Q(sqrt2), so integrality is measured at
the prime sqrt2: the valuation of a + b sqrt2 is min(2 v2(a), 2 v2(b) + 1) in units of
sqrt2, and nu is minus the smallest valuation over the expectations (0 if none is
negative).  Hand claims, checked here on finite sets:

 1. rotation.two_part_box_9: for a primitive integer quaternion q of norm N, the 2-part of
    N is 1, 2 or 4, and it divides the nine numerators of N R(q), where R(q) is the
    rotation matrix of q.  Exhaustive over all 121280 primitive q with |q_i| <= 9.  So
    rational rotation matrices, and common gates u(q) on every cell, are integral at 2.

 2. states.random_words: four cells, six stabilizer initial states.  Random words (fixed
    seed) of four kinds of operations, applied to the exact vector of all 256 Pauli
    expectations:
      - a common gate u(q) on all cells, q primitive with |q_i| <= 5 (any N);
      - a gate g(x) of the mother model on an ordered triple of cells, x a Hurwitz unit
        or a rational unit quaternion with odd denominator <= 9;
      - a relabelling of the cells;
      - a Pauli pinching rho -> (rho + P rho P)/2, P a Pauli string; and
      - an unread pair comparison rho -> (rho + S_ab rho S_ab)/2.
    Checked after every step: gates and relabellings leave nu unchanged, a pinching does
    not raise it, a comparison raises it by at most 2 units of sqrt2 (one factor 2).
    This covers rays with rational x only; for rays with irrational x = q/sqrt(N) the
    Heisenberg-picture statement is in register_pairs.py, part 1.

 3. amplitude.stabilizer_blanks: the record amplitude for blank registers other than
    products of singlets.  Cells 1, 2 are the recorded pair, cells 3..6 the register in
    one of six stabilizer states R0.  A word has L_D gates g(-1) on (1, 2, a) and L_H
    Hurwitz gates on register triples.  With t = up-up on cells 1, 2 and H the product of
    the word's register gates,
        T = (-1)^L_D <t, H R0 | U | t, R0> / <R0|R0>.
    Claim: 3^L_D 9^L_H T = m + n sqrt(-2) with integers m, n and m odd; in particular
    T != 0.  Checked on 720 random words (fixed seed), 120 per initial state, exactly.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import random
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def v2(n):
    n = abs(n)
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c


def rotation_numerators(q):
    a, b, c, d = q
    return [[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
            [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
            [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]]


# ---------- part 1: rational rotation matrices ----------
ok = True
count = 0
two_parts = {}
for q in itertools.product(range(-9, 10), repeat=4):
    if q == (0, 0, 0, 0) or math.gcd(math.gcd(q[0], q[1]), math.gcd(q[2], q[3])) != 1:
        continue
    N = sum(t * t for t in q)
    two = N & -N
    two_parts[two] = two_parts.get(two, 0) + 1
    ok &= all(x % two == 0 for row in rotation_numerators(q) for x in row)
    count += 1
ok &= count == 121280 and set(two_parts) == {1, 2, 4}
check("rotation.two_part_box_9", ok,
      {"primitive_quaternions": count, "two_part_of_N": {str(k): v for k, v in sorted(two_parts.items())}})

# ---------- field Q(i, sqrt2): (a, b, c, d) = a + b i + c sqrt2 + d i sqrt2 ----------


def f_mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f + 2 * c * g - 2 * d * h,
            a * f + b * e + 2 * c * h + 2 * d * g,
            a * g + c * e - b * h - d * f,
            a * h + d * e + b * g + c * f)


def f_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])


def f_conj(x):
    return (x[0], -x[1], x[2], -x[3])


ZERO = (0, 0, 0, 0)
PAULI = [[[(1, 0, 0, 0), ZERO], [ZERO, (1, 0, 0, 0)]],
         [[ZERO, (1, 0, 0, 0)], [(1, 0, 0, 0), ZERO]],
         [[ZERO, (0, -1, 0, 0)], [(0, 1, 0, 0), ZERO]],
         [[(1, 0, 0, 0), ZERO], [ZERO, (-1, 0, 0, 0)]]]


def kron_pauli(s):
    """8 x 8 (or 2^k) Pauli string matrix as {(row, col): value}"""
    k = len(s)
    out = {}
    for r in range(2 ** k):
        for c in range(2 ** k):
            v = (1, 0, 0, 0)
            for pos, p in enumerate(s):
                rb, cb = (r >> (k - 1 - pos)) & 1, (c >> (k - 1 - pos)) & 1
                v = f_mul(v, PAULI[p][rb][cb])
                if v == ZERO:
                    break
            if v != ZERO:
                out[(r, c)] = v
    return out


STR3 = list(itertools.product(range(4), repeat=3))
IDX3 = {s: i for i, s in enumerate(STR3)}
PSTR3 = [kron_pauli(s) for s in STR3]


def cell_perm3(m):
    """8 x 8 permutation of the three cells (0, 1, 2) -> m[.] as index map"""
    out = []
    for s in range(8):
        t = 0
        for c in range(3):
            if (s >> (2 - c)) & 1:
                t |= 1 << (2 - m[c])
        out.append(t)
    return out


def gate_matrix(x):
    """3 den g(x) on cells (0, 1, 2) as an 8 x 8 integer matrix over Z[i, sqrt2], and den"""
    x0, x1, x2, x3 = x
    s = x1 + x2 + x3
    co = [1 + 2 * x0, 1 - x0 - s, 1 - x0 + s, -(x1 - x2), -(x2 - x3), -(x3 - x1)]
    den = 1
    for t in co:
        den = den * Fr(t).denominator // math.gcd(den, Fr(t).denominator)
    co = [int(Fr(t) * den) for t in co]
    Sab, Sbc, Sca = cell_perm3({0: 1, 1: 0, 2: 2}), cell_perm3({0: 0, 1: 2, 2: 1}), cell_perm3({0: 2, 1: 1, 2: 0})
    C = [Sab[Sbc[i]] for i in range(8)]
    Ci = [Sbc[Sab[i]] for i in range(8)]
    G = [[ZERO] * 8 for _ in range(8)]
    terms = [((co[0], 0, 0, 0), list(range(8))), ((co[1], 0, 0, 0), C), ((co[2], 0, 0, 0), Ci),
             ((0, 0, 0, co[3]), Sab), ((0, 0, 0, co[4]), Sbc), ((0, 0, 0, co[5]), Sca)]
    for c, p in terms:
        for i in range(8):
            G[p[i]][i] = f_add(G[p[i]][i], c)
    return G, 3 * den


def heisenberg(x):
    """T[P][Q] = Tr(P g Q g^dagger)/8 in Q(sqrt2): entries (a, b) = a + b sqrt2 over a common denominator"""
    G, d = gate_matrix(x)
    Gd = [[f_conj(G[j][i]) for j in range(8)] for i in range(8)]
    T = []
    for Q in PSTR3:
        X = [[ZERO] * 8 for _ in range(8)]                       # G Q
        for (r, c), v in Q.items():
            for i in range(8):
                if G[i][r] != ZERO:
                    X[i][c] = f_add(X[i][c], f_mul(G[i][r], v))
        Y = [[ZERO] * 8 for _ in range(8)]                       # G Q G^dagger
        for i in range(8):
            for k in range(8):
                if X[i][k] != ZERO:
                    for j in range(8):
                        if Gd[k][j] != ZERO:
                            Y[i][j] = f_add(Y[i][j], f_mul(X[i][k], Gd[k][j]))
        col = []
        for P in PSTR3:
            tr = ZERO
            for (r, c), v in P.items():
                if Y[c][r] != ZERO:
                    tr = f_add(tr, f_mul(v, Y[c][r]))
            assert tr[1] == tr[3] == 0, "not real"
            col.append((tr[0], tr[2]))
        T.append(col)
    # T was built column by column (index Q); transpose to rows P
    rows = [[T[q][p] for q in range(64)] for p in range(64)]
    return rows, 8 * d * d


# ---------- part 2: expectation vectors on four cells ----------
n = 4
STR = list(itertools.product(range(4), repeat=n))
IDX = {s: i for i, s in enumerate(STR)}


def expectations(vec):
    """exact Pauli expectations of a Gaussian-integer state vector on n cells"""
    norm = sum(a * a + b * b for a, b in vec)
    out = []
    for s in STR:
        tot = ZERO
        for r in range(2 ** n):
            for c in range(2 ** n):
                if vec[r] == (0, 0) or vec[c] == (0, 0):
                    continue
                v = (1, 0, 0, 0)
                for pos, p in enumerate(s):
                    rb, cb = (r >> (n - 1 - pos)) & 1, (c >> (n - 1 - pos)) & 1
                    v = f_mul(v, PAULI[p][rb][cb])
                    if v == ZERO:
                        break
                if v != ZERO:
                    a = (vec[r][0], -vec[r][1], 0, 0)
                    b = (vec[c][0], vec[c][1], 0, 0)
                    tot = f_add(tot, f_mul(f_mul(a, v), b))
        assert tot[1] == tot[2] == tot[3] == 0
        out.append((Fr(tot[0], norm), Fr(0)))
    return out


def ket(bits, amp=(1, 0)):
    v = [(0, 0)] * 2 ** n
    v[int("".join(map(str, bits)), 2)] = amp
    return v


def vsum(*vs):
    return [(sum(v[i][0] for v in vs), sum(v[i][1] for v in vs)) for i in range(2 ** n)]


def vneg(v):
    return [(-a, -b) for a, b in v]


STATES = {
    "0101": ket([0, 1, 0, 1]),
    "singlet x singlet": vsum(ket([0, 1, 0, 1]), vneg(ket([0, 1, 1, 0])), vneg(ket([1, 0, 0, 1])), ket([1, 0, 1, 0])),
    "GHZ": vsum(ket([0, 0, 0, 0]), ket([1, 1, 1, 1])),
    "+ +i 0 1": vsum(*[ket([a, b, 0, 1], (1, 0) if b == 0 else (0, 1)) for a in (0, 1) for b in (0, 1)]),
    "graph 4-cycle": vsum(*[ket(bits, ((-1) ** (bits[0] * bits[1] + bits[1] * bits[2] + bits[2] * bits[3]
                                                  + bits[3] * bits[0]), 0)) for bits in itertools.product((0, 1), repeat=4)]),
    "singlet x +-": vsum(*[ket([a, 1 - a, b, c], ((-1) ** (a + c), 0)) for a in (0, 1) for b in (0, 1) for c in (0, 1)]),
}


def val2(x):
    """valuation of a nonzero rational at 2"""
    return v2(x.numerator) - v2(x.denominator)


def nu(e):
    """-min of the valuation at sqrt2 over the expectations (a + b sqrt2), or 0; in units of sqrt2"""
    worst = 0
    for a, b in e:
        w = []
        if a:
            w.append(2 * val2(a))
        if b:
            w.append(2 * val2(b) + 1)
        if w:
            worst = max(worst, -min(w))
    return worst


def irrational(e):
    return any(b for a, b in e)


def apply_rotation(e, q):
    N = sum(t * t for t in q)
    R = rotation_numerators(q)
    M = [[N, 0, 0, 0]] + [[0] + R[i] for i in range(3)]          # 4 x 4 on (I, X, Y, Z), times N
    for cell in range(n):
        new = []
        for s in STR:
            a = b = Fr(0)
            for k in range(4):
                if M[s[cell]][k]:
                    t = s[:cell] + (k,) + s[cell + 1:]
                    c = Fr(M[s[cell]][k], N)
                    a += c * e[IDX[t]][0]
                    b += c * e[IDX[t]][1]
            new.append((a, b))
        e = new
    return e


def apply_three(e, T, d, cells):
    new = [None] * len(STR)
    for s in STR:
        P = IDX3[(s[cells[0]], s[cells[1]], s[cells[2]])]
        a = b = Fr(0)
        for Q, (ca, cb) in enumerate(T[P]):
            if ca or cb:
                t = list(s)
                for c, k in zip(cells, STR3[Q]):
                    t[c] = k
                ea, eb = e[IDX[tuple(t)]]
                a += ca * ea + 2 * cb * eb
                b += ca * eb + cb * ea
        new[IDX[s]] = (a / d, b / d)
    return new


def relabel(e, perm):
    new = [None] * len(STR)
    for s in STR:
        t = [0] * n
        for c in range(n):
            t[perm[c]] = s[c]
        new[IDX[tuple(t)]] = e[IDX[s]]
    return new


def commutes(s, t):
    anti = sum(1 for a, b in zip(s, t) if a and b and a != b)
    return anti % 2 == 0


def pinch(e, p):
    return [x if commutes(s, p) else (Fr(0), Fr(0)) for s, x in zip(STR, e)]


def compare(e, a, b):
    new = []
    for s in STR:
        t = list(s)
        t[a], t[b] = t[b], t[a]
        x, y = e[IDX[s]], e[IDX[tuple(t)]]
        new.append(((x[0] + y[0]) / 2, (x[1] + y[1]) / 2))
    return new


half = Fr(1, 2)
HURWITZ = [tuple(Fr(s) * half for s in sg) for sg in itertools.product((1, -1), repeat=4)]
HURWITZ += [tuple(Fr(s) * (i == j) for j in range(4)) for i in range(4) for s in (1, -1) if (i, s) != (0, 1)]
RATIONAL = []
for den in (3, 5, 7, 9):
    for q in itertools.product(range(-den, den + 1), repeat=4):
        if sum(t * t for t in q) == den * den and math.gcd(math.gcd(math.gcd(q[0], q[1]), math.gcd(q[2], q[3])), den) == 1:
            RATIONAL.append(tuple(Fr(t, den) for t in q))
rnd = random.Random(36)
library = rnd.sample(HURWITZ, 8) + rnd.sample(RATIONAL, 12)
TABLES = [heisenberg(x) for x in library]
ROTS = [q for q in itertools.product(range(-5, 6), repeat=4)
        if q != (0, 0, 0, 0) and math.gcd(math.gcd(q[0], q[1]), math.gcd(q[2], q[3])) == 1]

ok = True
counts = {"rotation": 0, "gate": 0, "relabel": 0, "pinch": 0, "compare": 0}
largest_nu = 0
with_sqrt2 = 0
rises = {0: 0, 1: 0, 2: 0}
words = 0
for name, vec in STATES.items():
    e0 = expectations(vec)
    ok &= nu(e0) == 0 and e0[0] == (1, 0)
    for _ in range(20):
        e = e0
        words += 1
        for _ in range(rnd.randint(4, 10)):
            before = nu(e)
            kind = rnd.choice(["rotation", "gate", "gate", "relabel", "pinch", "compare"])
            if kind == "rotation":
                e = apply_rotation(e, rnd.choice(ROTS))
                ok &= nu(e) == before
            elif kind == "gate":
                T, d = rnd.choice(TABLES)
                e = apply_three(e, T, d, rnd.sample(range(n), 3))
                ok &= nu(e) == before
            elif kind == "relabel":
                p = list(range(n))
                rnd.shuffle(p)
                e = relabel(e, p)
                ok &= nu(e) == before
            elif kind == "pinch":
                e = pinch(e, tuple(rnd.randrange(4) for _ in range(n)))
                ok &= nu(e) <= before
            else:
                a, b = rnd.sample(range(n), 2)
                e = compare(e, a, b)
                ok &= nu(e) <= before + 2
                rises[nu(e) - before] = rises.get(nu(e) - before, 0) + 1
            ok &= e[0] == (1, 0)
            with_sqrt2 += irrational(e)
            counts[kind] += 1
            largest_nu = max(largest_nu, nu(e))
check("states.random_words", ok,
      {"cells": n, "initial_states": sorted(STATES), "words": words, "operations": counts,
       "gate_rays": len(library), "steps_with_a_sqrt2_part": with_sqrt2,
       "comparisons_by_rise_in_sqrt2_units": {str(k): v for k, v in sorted(rises.items())},
       "largest_nu_in_sqrt2_units": largest_nu})

# ---------- part 3: the record amplitude for stabilizer blanks ----------
n6 = 6
D6 = 2 ** n6


def perm6(m):
    out = []
    for s in range(D6):
        t = 0
        for c in range(n6):
            if (s >> (n6 - 1 - c)) & 1:
                t |= 1 << (n6 - 1 - m.get(c, c))
        out.append(t)
    return out


def r_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def r_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gate6(a, b, c, x):
    """3 g(x) on cells a, b, c (0-based) for a Hurwitz unit x: integer coefficients"""
    x0, x1, x2, x3 = x
    s = x1 + x2 + x3
    co = [1 + 2 * x0, 1 - x0 - s, 1 - x0 + s, -(x1 - x2), -(x2 - x3), -(x3 - x1)]
    assert all(Fr(t).denominator == 1 for t in co)
    co = [int(t) for t in co]
    Sab, Sbc, Sca = perm6({a: b, b: a}), perm6({b: c, c: b}), perm6({c: a, a: c})
    C = [Sab[Sbc[i]] for i in range(D6)]
    Ci = [Sbc[Sab[i]] for i in range(D6)]
    return [((co[0], 0), list(range(D6))), ((co[1], 0), C), ((co[2], 0), Ci),
            ((0, co[3]), Sab), ((0, co[4]), Sbc), ((0, co[5]), Sca)]


def apply6(g, v):
    y = [(0, 0)] * D6
    for c, p in g:
        if c != (0, 0):
            for i in range(D6):
                if v[i] != (0, 0):
                    y[p[i]] = r_add(y[p[i]], r_mul(c, v[i]))
    return y


def ket6(bits):
    v = [(0, 0)] * D6
    v[int("".join(map(str, bits)), 2)] = (1, 0)
    return v


def comb6(terms):
    v = [(0, 0)] * D6
    for c, bits in terms:
        i = int("".join(map(str, bits)), 2)
        v[i] = r_add(v[i], (c, 0))
    return v


def register(terms):
    """t = up-up (0, 0) on cells 1, 2 times a register combination"""
    return comb6([(c, [0, 0] + list(b)) for c, b in terms])


BLANKS = {
    "0101": register([(1, (0, 1, 0, 1))]),
    "0011": register([(1, (0, 0, 1, 1))]),
    "0000": register([(1, (0, 0, 0, 0))]),
    "singlet x 01": register([(1, (0, 1, 0, 1)), (-1, (1, 0, 0, 1))]),
    "GHZ": register([(1, (0, 0, 0, 0)), (1, (1, 1, 1, 1))]),
    "singlet x singlet": register([(1, (0, 1, 0, 1)), (-1, (0, 1, 1, 0)), (-1, (1, 0, 0, 1)), (1, (1, 0, 1, 0))]),
}
MINUS = (Fr(-1), Fr(0), Fr(0), Fr(0))
D_GATES = {a: gate6(0, 1, a, MINUS) for a in range(2, 6)}
rnd = random.Random(37)
ok = True
total = 0
smallest = None
for name, v0 in BLANKS.items():
    norm = sum(a * a + 2 * b * b for a, b in v0)
    for _ in range(120):
        u, w = v0, v0
        LD = LH = 0
        for _ in range(rnd.randint(1, 5)):
            if rnd.random() < 0.5:
                u = apply6(D_GATES[rnd.randint(2, 5)], u)
                LD += 1
            else:
                g = gate6(*rnd.sample(range(2, 6), 3), rnd.choice(HURWITZ))
                u, w = apply6(g, u), apply6(g, w)
                LH += 1
        s = (0, 0)
        for a, b in zip(w, u):
            s = r_add(s, r_mul((a[0], -a[1]), b))
        s = ((-1) ** LD * s[0], (-1) ** LD * s[1])               # = 3^L_D 9^L_H T <R0|R0>
        integral = s[0] % norm == 0 and s[1] % norm == 0
        ok &= integral and (s[0] // norm) % 2 == 1
        total += 1
        val = Fr(s[0] * s[0] + 2 * s[1] * s[1], norm * norm * 9 ** LD * 81 ** LH)
        if smallest is None or val < smallest:
            smallest = val
check("amplitude.stabilizer_blanks", ok,
      {"initial_states": sorted(BLANKS), "words": total, "smallest_abs_T_squared": str(smallest)})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
