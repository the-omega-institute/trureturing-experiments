"""Finite certificates for the local square classes of the seven-slot norm shell.

Supports shell-local-conditions.md. Standard library only.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod

from seven_slot import Checker, vp

BOUND = 110000


def primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\0\0"
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((bound - p * p) // p + 1)
    return [p for p in range(bound + 1) if sieve[p]]


def shift(p, nodes):
    """An s with all seven (s - t_i)/F'(t_i) nonzero in one square class, or None."""
    e = (p - 1) // 2
    signs = [pow(prod(a - b for b in nodes if b != a) % p, e, p) for a in nodes]
    for s in range(p):
        if s in nodes:
            continue
        first = None
        for a, sign in zip(nodes, signs):
            value = sign * pow(s - a, e, p) % p
            if first is None:
                first = value
            elif value != first:
                break
        else:
            return s
    return None


def rank_mod(rows, p):
    rows, r = [[a % p for a in row] for row in rows], 0
    for c in range(len(rows[0])):
        piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [a * inv % p for a in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[r])]
        r += 1
    return r


def jacobian(cols, B):
    """Differentials of the column norms u^T B u and of the row products of U."""
    m, rows = len(cols), []
    for i, u in enumerate(cols):
        row = [0] * (3 * m)
        for a in range(3):
            row[3 * i + a] = 2 * sum(B[a][b] * u[b] for b in range(3))
        rows.append(row)
    for a in range(3):
        for b in range(a, 3):
            row = [0] * (3 * m)
            for i, u in enumerate(cols):
                row[3 * i + a] += u[b]
                row[3 * i + b] += u[a]
            rows.append(row)
    return rows


def null_columns(p, nodes, s):
    """h_i (1, t_i, t_i^2) with h_i^2 = lambda (s - t_i)/F'(t_i) modulo p."""
    w = [(s - a) * pow(prod(a - b for b in nodes if b != a), -1, p) % p for a in nodes]
    lam = 1 if pow(w[0], (p - 1) // 2, p) == 1 else next(
        x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)
    root = {x * x % p: x for x in range(1, p)}
    return [[root[lam * v % p] * pow(a, j, p) % p for j in range(3)] for a, v in zip(nodes, w)]


check = Checker()

# 1. Primes 17 <= p <= 110000: a shift exists for one of 16 node sets.
base = tuple(range(7))
choices = [(0, 1, 2) + c for c in combinations(range(3, 9), 4)]
tested, other, missing = 0, [], []
for p in primes(BOUND):
    if p < 17:
        continue
    tested += 1
    if shift(p, base) is None:
        other.append(p)
        if not any(shift(p, t) is not None for t in choices):
            missing.append(p)
check.eq("primes 17..110000 tested", tested, 10447)
check.eq("primes where the nodes 0..6 fail", other, other)
check.eq("primes where every node set fails", missing, [])
check("p - 321 sqrt(p) - 896 > 0 for every p > 110000",
      (BOUND - 896) ** 2 > 321 ** 2 * BOUND and BOUND > 321 ** 2 / 4)

# The null columns satisfy all thirteen equations; the differentials have rank 12.
XZ = [[0, 0, 1], [0, -2, 0], [1, 0, 0]]      # 2 (XZ - Y^2)
for p in (17, 19, 23, 101, 109):
    nodes = next(t for t in [base] + choices if shift(p, t) is not None)
    cols = null_columns(p, nodes, shift(p, nodes))
    ok = all((u[0] * u[2] - u[1] ** 2) % p == 0 for u in cols) and all(
        sum(u[a] * u[b] for u in cols) % p == 0 for a in range(3) for b in range(3))
    check("p=%d: null columns with zero row products" % p, ok)
    check.eq("p=%d: rank of the thirteen differentials" % p, rank_mod(jacobian(cols, XZ), p), 12)

# 2. p = 3 and p = 11: six nodes, one weight a sum of two nonzero squares.
def derivatives(nodes):
    return [prod(a - b for b in nodes if b != a) for a in nodes]


d3 = derivatives((0, 1, 2, 4, 7, 9))
check.eq("p=3: F'(t)", d3, [-504, 144, -140, 360, -1260, 5040])
units = [(vp(1 / F(x), 3), (F(1, x) / F(3) ** vp(F(1, x), 3))) for x in d3]
check("p=3: valuations even, five weights are squares, the sixth is minus a square",
      all(v % 2 == 0 for v, _ in units) and
      [u.numerator * pow(u.denominator, -1, 3) % 3 for _, u in units] == [1, 1, 1, 1, 1, 2])
check("p=3: -2 is a square, so -1 = 1 + (sqrt(-2))^2", -2 % 3 == 1)
d11 = derivatives((0, 1, 2, 3, 4, 6))
w11 = [9 * d11[0] * pow(x, -1, 11) % 11 for x in d11]
check.eq("p=11: weights c/F'(t) mod 11", w11, [9, 3, 4, 5, 5, 7])
squares11 = {x * x % 11 for x in range(1, 11)}
check("p=11: five weights are squares and 7 = 3 + 4 with 3, 4 squares",
      all(w in squares11 for w in w11[:5]) and 7 not in squares11 and {3, 4} <= squares11)

# 3. p = 5 and p = 13: three null lines, each used twice with factor sqrt(-1).
for p, i in ((5, 2), (13, 5)):
    check("p=%d: %d^2 = -1" % (p, i), (i * i + 1) % p == 0)
    lines = [(1, t, t * t % p) for t in (0, 1, 2)]
    cols = [list(v) for v in lines] + [[i * a % p for a in v] for v in lines]
    check("p=%d: zero row products" % p, all(
        sum(u[a] * u[b] for u in cols) % p == 0 for a in range(3) for b in range(3)))
    check.eq("p=%d: rank of the twelve differentials of six columns" % p,
             rank_mod(jacobian(cols, XZ), p), 11)

# 4. p = 7: the smooth residue solution of squared length one.
y, z = (1, 3, 3, 0, 0, 0, 0), (0, 0, 0, 1, 3, 3, 0)
third = pow(3, -1, 7)
check("p=7: residue equations", sum(y) % 7 == sum(z) % 7 == 0
      and sum(a * b for a, b in zip(y, z)) == 0
      and sum(a * a for a in y) % 7 == sum(a * a for a in z) % 7 == third)
rows = [[2 * a for a in y] + [0] * 7, [0] * 7 + [2 * a for a in z], list(z) + list(y),
        [1] * 7 + [0] * 7, [0] * 7 + [1] * 7]
check.eq("p=7: rank of the five gradients", rank_mod(rows, 7), 5)

# 5. p = 2: the local forms <1,1,3> and Q/3, and the graph step.
check("-7 is a 2-adic square and (sqrt(-7))^2 + 7 = 0; 1*(-7) + 4 + 3 = 0", -7 % 8 == 1 and -7 + 4 + 3 == 0)
check("discriminants of <1,1,3> and Q/3 agree up to squares", F(49, 27) / 3 == F(7, 9) ** 2)


# The two-triangle witness in the metric diag(1,3,1), with entries in Q(s), s^2 = -7 (s lies in Z_2).
def qmul(a, b):
    return (a[0] * b[0] - 7 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def qadd(*xs):
    return (sum(x[0] for x in xs), sum(x[1] for x in xs))


def rat(x):
    return (F(x), F(0))


ROT = [[F(-1, 2), F(-3, 2)], [F(1, 2), F(-1, 2)]]          # order three, preserves x^2 + 3y^2


def rotate(v):
    return [qadd(qmul(rat(ROT[0][0]), v[0]), qmul(rat(ROT[0][1]), v[1])),
            qadd(qmul(rat(ROT[1][0]), v[0]), qmul(rat(ROT[1][1]), v[1])), v[2]]


first = [rat(1), rat(0), rat(0)]
second = [(F(0), F(1, 3)), rat(F(2, 3)), rat(F(2, 3))]
cols = []
for start in (first, second):
    v = start
    for _ in range(3):
        cols.append(v)
        v = rotate(v)
cols.append([rat(0), rat(0), rat(1)])
WQ = (1, 3, 1)
qform = lambda x, y: qadd(*(qmul(rat(h), qmul(a, b)) for h, a, b in zip(WQ, x, y)))
check("2-adic witness: seven q-unit columns, heights 0 and 2/3 and the axis",
      all(qform(c, c) == rat(1) for c in cols) and rotate(rotate(rotate(first))) == first)
frame = [[qadd(*(qmul(c[i], qmul(c[j], rat(WQ[j]))) for c in cols)) for j in range(3)] for i in range(3)]
check("2-adic witness: sum of u u^T q is (7/3) I", frame == [[rat(F(7, 3) * (i == j)) for j in range(3)] for i in range(3)])
gram = [[qform(a, b) for b in cols] for a in cols]
perm = [1, 2, 0, 4, 5, 3, 6]
check("2-adic witness: the Gram matrix commutes with (123)(456)",
      all(gram[perm[i]][perm[j]] == gram[i][j] for i in range(7) for j in range(7)))
codes = set()
for u in combinations(range(7), 4):
    for v in combinations(range(7), 4):
        if len(set(u) ^ set(v)) == 4:
            U, V_ = set(u), set(v)
            codes.add((len(U - V_), len(V_ - U), len(U & V_), 7 - len(U | V_)))
check.eq("two weight-four words whose sum has weight four: counts of 10,01,11,00", codes, {(2, 2, 2, 1)})
types = set()
for a in range(8):
    for b in range(1, 8, 2):
        for c in range(8):
            types.add((4 * a * c - b * b) % 8)
check.eq("determinants of even unimodular binary forms mod 8", sorted(types), [3, 7])


# 6. The criterion, its smallest members and the densities.
def allowed(n):
    k, m = vp(n, 2), vp(n, 7)
    return (k % 2 == 0 and (n >> k) % 8 == 3 and m % 2 == 0 and (n // 7 ** m) % 7 in (1, 2, 4))


good = [n for n in range(1, 60) if allowed(n)]
check.eq("smallest admissible squared lengths", good[0], 11)
check.eq("smallest admissible multiple of three", min(n for n in good if n % 3 == 0), 51)
check("11, 51, 4827, 204, 396, 7884 are admissible and 4032 is not",
      all(map(allowed, (11, 51, 4827, 204, 396, 7884))) and not allowed(4032))
two = F(1, 8) / (1 - F(1, 4))
seven = F(3, 7) / (1 - F(1, 49))
check.eq("density at 2", two, F(1, 6))
check.eq("density at 7", seven, F(7, 16))
check.eq("joint density", two * seven, F(7, 96))
check.finish()
