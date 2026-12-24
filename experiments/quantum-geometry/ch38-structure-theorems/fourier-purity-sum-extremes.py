#!/usr/bin/env python3
"""Finite checks for the note on extremes of the purity sum in two Fourier-dual
bases (section 38.19 of Geometric Intuition for Quantum Computing).

For a nonzero vector psi on a finite abelian group G of order N put
    P(psi)  = sum_x |psi(x)|^4 / |psi|^4,      Ph(psi) = P(Fourier transform of psi),
    f(psi)  = P(psi) + Ph(psi).
The note fourier-purity-sum-extremes.md proves f <= 1 + 1/N with all equality
cases, f >= 2/N, the exact minimum (9 - 3 sqrt2)/14 of f over real vectors on
Z_2^3 with all minimisers, and two-sided bounds for real vectors on Z_2^n, n odd.

The program works with integers, exact fractions and numbers a + b sqrt2 with
rational a, b.  The only floating point computation is the descent for n = 5 at
the end; its output line says so.  Random samples have fixed seeds.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/fourier-purity-sum-extremes.py
"""
import math
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement, product

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


# ---------------------------------------------------------------------------
# Numbers a + b sqrt2 with rational a, b
# ---------------------------------------------------------------------------

class R2:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, R2) else R2(x)

    def __add__(self, o):
        o = R2.of(o)
        return R2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return R2(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-R2.of(o))

    def __rsub__(self, o):
        return R2.of(o) - self

    def __mul__(self, o):
        o = R2.of(o)
        return R2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = R2.of(o)
        n = o.a * o.a - 2 * o.b * o.b
        return self * R2(o.a / n, -o.b / n)

    def __rtruediv__(self, o):
        return R2.of(o) / self

    def __eq__(self, o):
        o = R2.of(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def sign(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        big = a * a - 2 * b * b
        return (1 if big > 0 else -1) * (1 if a > 0 else -1)

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    def __float__(self):
        return float(self.a) + float(self.b) * math.sqrt(2)

    def __repr__(self):
        return "(%s + %s sqrt2)" % (self.a, self.b)


ROOT2 = R2(0, 1)


def dot(u, v):
    return bin(u & v).count("1") & 1


def walsh(v):
    """Unnormalised Walsh-Hadamard transform: W(u) = sum_x (-1)^(u.x) v(x)."""
    a, h = list(v), 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            for j in range(i, i + h):
                a[j], a[j + h] = a[j] + a[j + h], a[j] - a[j + h]
        h *= 2
    return a


def fourth(v):
    return sum((t * t) * (t * t) for t in v)


def d_times_f(v):
    """2^n f(v) for a real vector v on Z_2^n, exact for integer, rational or R2 entries."""
    d = len(v)
    s = sum(t * t for t in v)
    top = fourth(v) * d * d + fourth(walsh(v))
    if isinstance(top, R2):
        return top / (s * s * d)
    return Fr(top) / (s * s * d)


# ---------------------------------------------------------------------------
# Theorem 1: all finite abelian groups
# ---------------------------------------------------------------------------

def group(orders):
    elements = list(product(*[range(m) for m in orders]))
    index = {x: i for i, x in enumerate(elements)}
    add = [[index[tuple((a + b) % m for a, b, m in zip(x, y, orders))] for y in elements]
           for x in elements]
    return elements, add


def cyclotomic(n):
    def quotient(a, b):
        a, q = list(a), [0] * (len(a) - len(b) + 1)
        for k in range(len(q) - 1, -1, -1):
            q[k] = a[k + len(b) - 1]
            for i, x in enumerate(b):
                a[k + i] -= q[k] * x
        return q
    p = [-1] + [0] * (n - 1) + [1]
    for m in range(1, n):
        if n % m == 0:
            p = quotient(p, cyclotomic(m))
    return p


def is_zero(coefficients, phi):
    """Is sum_k c_k zeta^k = 0 for a primitive root of unity with minimal polynomial phi?"""
    a = list(coefficients)
    for k in range(len(a) - len(phi), -1, -1):
        c = a[k + len(phi) - 1]
        if c:
            for i, x in enumerate(phi):
                a[k + i] -= c * x
    return not any(a)


def cyclic_product(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[(i + j) % n] += x * y
    return out


def conjugate(a):
    return [a[-k % len(a)] for k in range(len(a))]


def random_hermitian(rng, N, size):
    rho = [[(0, 0)] * N for _ in range(N)]
    for x in range(N):
        rho[x][x] = (rng.randint(-size, size), 0)
        for y in range(x):
            a, b = rng.randint(-size, size), rng.randint(-size, size)
            rho[x][y], rho[y][x] = (a, b), (a, -b)
    return rho


def shift_sums(rho, add):
    """|A(t)|^2 for all t, where A(t) = sum_x rho[x+t][x]."""
    N, out = len(rho), []
    for t in range(N):
        re = sum(rho[add[x][t]][x][0] for x in range(N))
        im = sum(rho[add[x][t]][x][1] for x in range(N))
        out.append(re * re + im * im)
    return out


def autocorrelation_checks():
    rng = random.Random(1)
    cases, bad = 0, []
    for orders in ((2,), (3,), (4,), (5,), (6,), (7,), (8,), (2, 2), (2, 4), (3, 3), (2, 6), (2, 2, 2)):
        elements, add = group(orders)
        N, order = len(elements), math.lcm(4, *orders)
        phi = cyclotomic(order)
        for _ in range(3):
            rho = random_hermitian(rng, N, 3)
            left = [0] * order            # sum over chi of |sum_{x,y} conj(chi(x)) rho[x][y] chi(y)|^2
            for k in elements:
                angle = [sum(a * b * (order // m) for a, b, m in zip(k, x, orders)) for x in elements]
                w = [0] * order
                for x, y in product(range(N), repeat=2):
                    e = (angle[y] - angle[x]) % order
                    w[e] += rho[x][y][0]
                    w[(e + order // 4) % order] += rho[x][y][1]
                left = [a + b for a, b in zip(left, cyclic_product(w, conjugate(w)))]
            left[0] -= N * sum(shift_sums(rho, add))
            cases += 1
            if not is_zero(left, phi):
                bad.append(orders)
    check("Lemma 1: the squared diagonal of the transformed matrix sums to the mean of |A(t)|^2, "
          "%d Hermitian matrices on 12 groups" % cases, bad, [])


def matrix_bound_checks():
    """sum_{t != 0} |A(t)|^2 <= N sum_{x != y} |rho[x][y]|^2; the diagonal cancels from Theorem 1."""
    box = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    cross = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]
    # rho[x][y] = g(x - y) needs g(-t) = conj(g(t)): 9 choices on Z_3, 5 * 3 on Z_4, 3^3 on Z_2^2.
    for orders, alphabet, name, invariants in (((3,), box, "Z_3", 9), ((4,), cross, "Z_4", 15),
                                               ((2, 2), cross, "Z_2^2", 27)):
        _, add = group(orders)
        N = len(add)
        places = list(combinations(range(N), 2))
        difference = {(add[x][t], x): t for x in range(N) for t in range(N)}
        wrong = equal = 0
        for entries in product(alphabet, repeat=len(places)):
            rho = [[(0, 0)] * N for _ in range(N)]
            for (x, y), (a, b) in zip(places, entries):
                rho[x][y], rho[y][x] = (a, b), (a, -b)
            left = sum(shift_sums(rho, add))
            right = 2 * N * sum(a * a + b * b for a, b in entries)
            values = {}
            for x, y in product(range(N), repeat=2):
                values.setdefault(difference[x, y], set()).add(rho[x][y])
            invariant = all(len(v) == 1 for v in values.values())
            equal += invariant
            wrong += left > right or (left == right) != invariant
        check("Theorem 1 for %d Hermitian matrices on %s: equality exactly for the %d whose entries depend on x - y"
              % (len(alphabet) ** len(places), name, invariants), (wrong, equal), (0, invariants))


def upper_bound_checks():
    """N sum|psi|^4 + sum_t |A(t)|^2 <= (N+1)|psi|^4 for all Gaussian integer vectors in a box,
    with equality exactly for multiples of deltas and characters."""
    box = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    signs = [(0, 0), (1, 0), (-1, 0)]
    for orders, alphabet, name in (((3,), box, "Z_3"), ((4,), box, "Z_4"), ((2, 2), box, "Z_2^2"),
                                   ((5,), box, "Z_5"), ((6,), signs, "Z_6"), ((2, 2, 2), signs, "Z_2^3"),
                                   ((2, 4), signs, "Z_2 x Z_4")):
        elements, add = group(orders)
        N = len(elements)
        nonzero = [z for z in alphabet if z != (0, 0)]
        # characters with values in the unit group {1, i, -1, -i} or {1, -1} of the alphabet
        units = 4 if alphabet is box else 2
        dual = [k for k in elements if all(units * a % m == 0 for a, m in zip(k, orders))]
        extremal = set()
        for z in nonzero:
            for x in range(N):
                extremal.add(tuple(z if y == x else (0, 0) for y in range(N)))
            for k in dual:
                v = []
                for x in elements:
                    e = sum(Fr(a * b, m) for a, b, m in zip(k, x, orders)) % 1
                    re, im = {Fr(0): (1, 0), Fr(1, 4): (0, 1), Fr(1, 2): (-1, 0), Fr(3, 4): (0, -1)}[e]
                    v.append((re * z[0] - im * z[1], re * z[1] + im * z[0]))
                extremal.add(tuple(v))
        shifts = [[add[x][t] for x in range(N)] for t in range(1, N)]
        above, equal, total = 0, set(), 0
        for psi in product(alphabet, repeat=N):
            norms = [a * a + b * b for a, b in psi]
            s = sum(norms)
            if not s:
                continue
            total += 1
            value = N * sum(t * t for t in norms) + s * s
            for shift in shifts:
                re = im = 0
                for x, y in enumerate(shift):
                    (a, b), (c, e) = psi[y], psi[x]
                    re += a * c + b * e
                    im += b * c - a * e
                value += re * re + im * im
            if value > (N + 1) * s * s:
                above += 1
            elif value == (N + 1) * s * s:
                equal.add(psi)
        check("Theorem 1: f <= 1 + 1/N on %s for %d vectors, equality exactly for the %d multiples "
              "of deltas and characters" % (name, total, len(extremal)), (above, equal == extremal), (0, True))
    wrong = 0
    big = [(a, b) for a in range(-3, 4) for b in range(-3, 4)]
    for p, q in product(big, repeat=2):
        s, r = p[0] ** 2 + p[1] ** 2, q[0] ** 2 + q[1] ** 2
        if s + r:
            re = p[0] * q[0] + p[1] * q[1]
            im = p[0] * q[1] - p[1] * q[0]
            value = 2 * (s * s + r * r) + (s + r) ** 2 + (2 * re) ** 2
            wrong += value > 3 * (s + r) ** 2 or (value == 3 * (s + r) ** 2) != (im == 0)
    check("Theorem 1 on Z_2: equality exactly for multiples of real vectors, 2400 Gaussian integer vectors",
          wrong, 0)


# ---------------------------------------------------------------------------
# Theorem 2: lower bound 2/N and bent functions; Lemma 3
# ---------------------------------------------------------------------------

def bent_checks():
    # Both sides of the formula are forms of degree 4 in two variables, so 5 points on different
    # lines through 0 already decide it.
    points = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if (a, b) != (0, 0)]
    check("Theorem 2: f = 3/2 for real vectors on Z_2, 24 integer points on 8 lines",
          {d_times_f([a, b]) for a, b in points}, {Fr(3)})
    for k in (1, 2, 3, 4):
        bent = [(-1) ** dot(z >> k, z & (2 ** k - 1)) for z in range(4 ** k)]
        check("Theorem 2: the sign vector (-1)^(x.y) on Z_2^%d has 2^n f = 2" % (2 * k), d_times_f(bent), Fr(2))
    for n, bent_count, least in ((2, 8, Fr(2)), (3, 0, Fr(3)), (4, 896, Fr(2))):
        d = 2 ** n
        residues_agree, values = True, {}
        for code in range(2 ** d):
            w = walsh([1 - 2 * (code >> z & 1) for z in range(d)])
            residues_agree &= len({t % 4 for t in w}) == 1
            total = sum(t ** 4 for t in w)
            values[total] = values.get(total, 0) + 1
        low = min(values)
        best = 1 + Fr(low, d ** 3)
        check("Lemma 3: all Walsh values of each of the %d sign vectors on Z_2^%d agree modulo 4" % (2 ** d, n),
              residues_agree, True)
        check("Theorem 2: the least value of 2^n f on these sign vectors is %s" % least, best, least)
        if bent_count:
            check("Theorem 2: %d of them are bent" % bent_count, values[low], bent_count)


# ---------------------------------------------------------------------------
# Theorem 3: eight cells
# ---------------------------------------------------------------------------

LINES = [l for l in combinations(range(1, 8), 3) if l[0] ^ l[1] ^ l[2] == 0]
PLANES = [p for p in combinations(range(8), 4) if p[0] ^ p[1] ^ p[2] ^ p[3] == 0]
M = (9 - 3 * ROOT2) / 14
ALPHA = Fr(9, 8) - M
BETA = Fr(3, 4) - 2 * M
W1, W2 = ALPHA, (2 * ROOT2 - 1) / 2
K1, K2, LAM = (8 * ROOT2 - 11) / 7, (18 - 8 * ROOT2) / 7, ROOT2 - 1
R = 2 * ROOT2 - 1


def monomial(*indices):
    e = [0] * 8
    for i in indices:
        e[i] += 1
    return {tuple(e): R2(1)}


def combine(*terms):
    """Linear combination of polynomials, given as pairs (coefficient, polynomial)."""
    out = {}
    for c, p in terms:
        for k, v in p.items():
            out[k] = out.get(k, R2(0)) + c * v
    return {k: v for k, v in out.items() if v.a or v.b}


def multiply(p, q):
    out = {}
    for k, v in p.items():
        for l, w in q.items():
            e = tuple(map(int.__add__, k, l))
            out[e] = out.get(e, R2(0)) + v * w
    return {k: v for k, v in out.items() if v.a or v.b}


def derivative(p, i):
    out = {}
    for k, v in p.items():
        if k[i]:
            out[k[:i] + (k[i] - 1,) + k[i + 1:]] = v * k[i]
    return out


def eight_cell_identity():
    check("Section 5: 7 lines through 0 and 14 affine planes in F_2^3", (len(LINES), len(PLANES)), (7, 14))
    quartic = combine(*[(1, monomial(x, x, x, x)) for x in range(8)])
    for u in range(8):
        linear = combine(*[((-1) ** dot(u, x), monomial(x)) for x in range(8)])
        square = multiply(linear, linear)
        quartic = combine((1, quartic), (Fr(1, 64), multiply(square, square)))
    expansion = combine(*[(Fr(9, 8), monomial(x, x, x, x)) for x in range(8)],
                        *[(Fr(3, 4), monomial(x, x, y, y)) for x, y in combinations(range(8), 2)],
                        *[(3, monomial(*p)) for p in PLANES])
    check("Lemma 2: 9/8 sum x^4 + 3/4 sum x^2 y^2 + 3 sum over planes, from the Hadamard matrix",
          combine((1, quartic), (-1, expansion)), {})
    norm = combine(*[(1, monomial(x, x)) for x in range(8)])
    F = combine((1, quartic), (-M, multiply(norm, norm)))
    left = multiply(norm, F)

    def e_form(c, z):
        s = combine(*[(1, monomial(z, *[x for x in p if x not in (c, z)])) for p in PLANES if c in p and z in p])
        return combine((1, monomial(c, z, z)), (LAM, s))
    squares = []
    for c in range(8):
        squares.append((1 / (16 * ALPHA), derivative(F, c)))
        forms = {z: e_form(c, z) for z in range(8) if z != c}
        mean = combine(*[(Fr(1, 7), p) for p in forms.values()])
        squares += [(W2, combine((1, p), (-1, mean))) for p in forms.values()]
    right = combine(*[(w, multiply(p, p)) for w, p in squares])
    check("Theorem 3(a): |psi|^2 F = |grad F|^2/(16 alpha) + (2 sqrt2 - 1)/2 sum of 56 squares, "
          "all 1716 coefficients", combine((1, left), (-1, right)), {})
    check("Theorem 3(a): alpha = (27 + 12 sqrt2)/56, beta = (12 sqrt2 - 15)/28 and both weights are positive",
          (ALPHA, BETA, ALPHA > 0, W2 > 0), ((27 + 12 * ROOT2) / 56, (12 * ROOT2 - 15) / 28, True, True))
    q_ok = True
    for c in range(8):
        q = combine((1, monomial(c, c, c)), *[(K1, monomial(c, z, z)) for z in range(8) if z != c],
                    *[(K2, monomial(*[x for x in p if x != c])) for p in PLANES if c in p])
        q_ok &= not combine((1 / (4 * ALPHA), derivative(F, c)), (-1, q))
    check("Section 5: dF/dpsi_c = 4 alpha q_c for every c", q_ok, True)
    return left


def gram_checks(left):
    vectors = [[R2(1)] + [K1] * 7 + [K2] * 7]
    weights = [W1]
    for y in range(1, 8):
        vectors.append([R2(0)] + [R2(Fr(int(z == y)) - Fr(1, 7)) for z in range(1, 8)]
                       + [LAM * (Fr(int(y in l)) - Fr(3, 7)) for l in LINES])
        weights.append(W2)
    table = {1: (27 + 12 * ROOT2) / 56, 2: (12 * ROOT2 - 15) / 56, 3: R2(Fr(3, 4)),
             4: (27 + 12 * ROOT2) / 56, 5: (55 - 44 * ROOT2) / 56, 6: (12 * ROOT2 - 15) / 2,
             7: (7 - 4 * ROOT2) / 2, 8: R2(Fr(1, 4)), 9: (6 * ROOT2 - 9) / 4}

    def kind(i, j):
        i, j = min(i, j), max(i, j)
        if i == 0:
            return 1 if j == 0 else 2 if j < 8 else 3
        if j < 8:
            return 4 if i == j else 5
        if i >= 8:
            return 6 if i == j else 7
        return 8 if i in LINES[j - 8] else 9
    wrong = [(i, j) for i in range(15) for j in range(15)
             if sum((w * v[i] * v[j] for w, v in zip(weights, vectors)), R2(0)) != table[kind(i, j)]]
    check("Section 5: the 15 x 15 Gram matrix has the nine entries A1, ..., A9 of the table", wrong, [])
    collected = {}
    for c in range(8):
        cubics = [(c, c, c)] + [(c ^ y, c ^ y, c) for y in range(1, 8)] + [tuple(c ^ x for x in l) for l in LINES]
        for i, j in product(range(15), repeat=2):
            e = [0] * 8
            for x in cubics[i] + cubics[j]:
                e[x] += 1
            entry = collected.setdefault(tuple(e), {})
            entry[kind(i, j)] = entry.get(kind(i, j), 0) + 1
    want = {(6,): ({1: 1}, ALPHA), (4, 2): ({2: 2, 4: 1}, ALPHA + BETA), (2, 2, 2): ({5: 6, 6: 1}, 3 * BETA),
            (3, 1, 1, 1): ({3: 2, 8: 6}, R2(3)), (2, 1, 1, 1, 1): ({7: 6, 9: 8}, R2(3))}
    planes = {frozenset(p) for p in PLANES} | {frozenset()}
    wrong, number = [], 0
    for idx in combinations_with_replacement(range(8), 6):
        e = tuple(idx.count(x) for x in range(8))
        number += 1
        shape = tuple(sorted((t for t in e if t), reverse=True))
        odd = frozenset(x for x in range(8) if e[x] % 2)
        entries, value = want[shape] if shape in want and odd in planes else ({}, R2(0))
        if collected.get(e, {}) != entries or left.get(e, R2(0)) != value:
            wrong.append(e)
    check("Section 5: each of the %d sextic monomials collects the Gram entries listed in cases 1 to 5" % number,
          (number, wrong), (1716, []))
    check("Section 5: the five equations between the Gram entries and alpha, beta",
          [sum((n * table[k] for k, n in entries.items()), R2(0)) == value for entries, value in want.values()],
          [True] * 5)


def minimiser_checks():
    star = [-R] + [R2(1)] * 7
    a2, b2 = (4 + ROOT2) / 56, (4 - ROOT2) / 8
    check("Theorem 3(b): 7a^2 + b^2 = 1 and b^2 = (2 sqrt2 - 1)^2 a^2", (7 * a2 + b2, b2 / a2), (R2(1), R * R))
    check("Theorem 3(b): the Hadamard matrix sends psi* to -sqrt8 psi*", walsh(star), [-2 * ROOT2 * t for t in star])
    orbit, wrong = set(), 0
    for c, u in product(range(8), repeat=2):
        v = [(-1) ** dot(u, x ^ c) * star[x ^ c] for x in range(8)]
        wrong += d_times_f(v) != 8 * M
        orbit |= {tuple(v), tuple(-t for t in v)}
    check("Theorem 3(b): f = m at all vectors X^c Z^u psi*, and there are 128 of them with the signs",
          (wrong, len(orbit)), (0, 128))
    lead, linear = 4 * ALPHA - 2 * BETA + ROOT2 + 1, 2 * BETA - ROOT2 - 1
    sigma = -linear / lead
    check("Section 6, step 2: the quadratic has leading coefficient 4 + sqrt2 and root sum (16 - 3 sqrt2)/28",
          (lead, sigma), (4 + ROOT2, (16 - 3 * ROOT2) / 28))
    values = {}
    for j in (1, 2, 3, 5, 6, 7):
        small = (1 - j * sigma) / (8 - 2 * j)
        large = sigma - small
        if small >= 0 and large > small:
            values[j] = (large, small, j * large * large + (8 - j) * small * small)
    check("Section 6, step 3: only multiplicities 1 and 2 are possible, with the stated roots and purities",
          (values, 4 * sigma == 1),
          ({1: (b2, a2, M / 2), 2: ((34 - 9 * ROOT2) / 56, (3 * ROOT2 - 2) / 56, (173 - 81 * ROOT2) / 196)}, False))
    purities = [R2(Fr(1, 8)), M / 2, (173 - 81 * ROOT2) / 196]
    check("Section 6, step 4: among sums of two purities from {1/8, m/2, (173 - 81 sqrt2)/196} only m/2 + m/2 is m",
          [(i, j) for i, j in product(range(3), repeat=2) if purities[i] + purities[j] == M], [(1, 1)])
    survivors = []
    for signs in product((1, -1), repeat=8):
        w = walsh([signs[0] * R] + [R2(s) for s in signs[1:]])
        if w[0] * w[0] == 8 * R * R and all(t * t == 8 for t in w[1:]):
            survivors.append(signs)
    check("Section 6, step 5: of the 256 sign choices only psi* and -psi* have the required transform",
          sorted(survivors), sorted([(1,) + (-1,) * 7, (-1,) + (1,) * 7]))


def quadratic_checks():
    star = [-R] + [R2(1)] * 7
    values = {}
    for t, s in product(range(8), repeat=2):
        pairing = sum((star[x] * star[x ^ t] * (-1) ** dot(s, x) for x in range(8)), R2(0))
        key = "antisymmetric" if dot(s, t) else (t != 0, s != 0)
        values.setdefault(key, set()).add(pairing)
    check("Theorem 3(d): the pairings of psi* with X^t Z^s psi* are nonzero for all 36 pairs with s.t = 0",
          values, {"antisymmetric": {R2(0)}, (False, False): {16 - 4 * ROOT2}, (False, True): {8 - 4 * ROOT2},
                   (True, False): {8 - 4 * ROOT2}, (True, True): {-4 * ROOT2}})
    p = 10007                                    # a prime congruent to 7 modulo 8, so 2 is a square
    root = pow(2, (p + 1) // 4, p)
    rows = []
    for c, u in product(range(8), repeat=2):
        v = [(-1) ** dot(u, x ^ c) * (1 - 2 * root if x == c else 1) for x in range(8)]
        rows.append([v[i] * v[j] % p for i, j in combinations_with_replacement(range(8), 2)])
    rank = 0
    for col in range(36):
        pivot = next((r for r in range(rank, 64) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][col], -1, p)
        for r in range(rank + 1, 64):
            if rows[r][col]:
                c = rows[r][col] * inverse % p
                rows[r] = [(a - c * b) % p for a, b in zip(rows[r], rows[rank])]
        rank += 1
    check("Theorem 3(d): the 36 quadratic monomials are independent on the 64 minimising lines, rank modulo 10007 "
          "with sqrt2 = %d" % root, (rank, root * root % p), (36, 2))


def direct_values():
    """Evaluate both sides at integer points through the transform, without the polynomial code."""
    rng = random.Random(3)
    wrong = below = 0
    for _ in range(300):
        v = [rng.randint(-9, 9) for _ in range(8)]
        s = sum(t * t for t in v)
        if not s:
            continue
        w = walsh(v)
        cubes = walsh([t ** 3 for t in w])
        gradient = [4 * v[c] ** 3 + Fr(cubes[c], 16) - 4 * s * v[c] * M for c in range(8)]
        value = fourth(v) + Fr(fourth(w), 64) - M * s * s
        rest = R2(0)
        for c in range(8):
            e = []
            for z in range(8):
                if z != c:
                    others = [x for x in range(1, 8) if x != c ^ z]
                    ordered = sum(v[c ^ x] * v[z ^ x] for x in others)      # each plane twice
                    e.append(v[c] * v[z] ** 2 + LAM * v[z] * Fr(ordered, 2))
            mean = sum(e, R2(0)) / 7
            rest = rest + sum(((t - mean) * (t - mean) for t in e), R2(0))
        square = sum((g * g for g in gradient), R2(0)) / (16 * ALPHA)
        wrong += s * value != square + W2 * rest
        below += s * value < square
    check("Theorem 3(a), (c): the identity and the gradient inequality at 300 random integer points", (wrong, below),
          (0, 0))


# ---------------------------------------------------------------------------
# Corollary 4: the reading of two observers
# ---------------------------------------------------------------------------

def observer_checks():
    rng = random.Random(4)
    wrong = 0
    for _ in range(50):
        v = [rng.randint(-5, 5) for _ in range(8)]
        s = sum(t * t for t in v)
        if s:
            eta = Fr(rng.randint(0, 12), 6)
            for w, size in ((v, s), (walsh(v), 8 * s)):
                purity = sum((Fr(w[i] * w[j], size) * (1 if i == j else 1 - eta)) ** 2
                             for i, j in product(range(8), repeat=2))
                wrong += 1 - purity != eta * (2 - eta) * (1 - Fr(fourth(w), size * size))
    check("Section 1: S = eta(2 - eta)(1 - P) in both bases, 50 random integer states and strengths", wrong, 0)
    check("Corollary 4: 2 - m = (19 + 3 sqrt2)/14, between 1.660188 and 1.660189",
          (2 - M, Fr(1660188, 10 ** 6) < 2 - M, 2 - M < Fr(1660189, 10 ** 6)),
          ((19 + 3 * ROOT2) / 14, True, True))
    p, q = 1, 1                                  # convergents p/q of sqrt2
    gaps = []
    for _ in range(12):
        value = d_times_f([q - 2 * p] + [q] * 7) / 8
        gaps.append(value - M)
        p, q = p + 2 * q, p + q
    check("Corollary 4: the integer states [q - 2p : q : ... : q], p/q a convergent of sqrt2, come within 10^-15 "
          "of the maximum and stay below it",
          (all(g > 0 for g in gaps), gaps[-1] < Fr(1, 10 ** 15)), (True, True))
    state = [(1, 0)]
    for _ in range(3):
        state = [z for a, b in state for z in ((a, b), (-b, a))]
    transform = list(zip(walsh([a for a, _ in state]), walsh([b for _, b in state])))
    check("Corollary 4: (1, i) tensor (1, i) tensor (1, i) has equal weights in both bases",
          ({a * a + b * b for a, b in state}, {a * a + b * b for a, b in transform}), ({1}, {8}))


# ---------------------------------------------------------------------------
# Theorem 5: odd n
# ---------------------------------------------------------------------------

def lower_terms(n):
    """The two numbers whose minimum is delta_n, exact in Q(sqrt2)."""
    d = 2 ** n
    s = R2(0, 2 ** ((n - 1) // 2))
    out = []
    for rho in (0, 2):
        low = math.isqrt(d)
        low -= (low - rho) % 4
        out.append((low, (s - low) * (low + 4 - s) / (s * (2 * low + 4))))
    return out


def lower_bound_checks():
    chord = general = shape = True
    for n in range(3, 202, 2):
        d, s = 2 ** n, R2(0, 2 ** ((n - 1) // 2))
        for low, term in lower_terms(n):
            shape &= 0 <= low and low * low < d < (low + 4) ** 2
            x0, x1 = low / s, (low + 4) / s
            value = x0 + (1 - x0 * x0) / (x1 * x1 - x0 * x0) * (x1 - x0)
            chord &= 1 - value == term
            general &= term >= 2 / (d * (s + 2))
    check("Section 7: the neighbours W- >= 0 and W+ = W- + 4 enclose sqrt(d) for all odd 3 <= n <= 201", shape, True)
    check("Section 7: each term of delta_n is one minus the chord at 1, for the same n", chord, True)
    check("Theorem 5(a): delta_n >= 2/(d(sqrt d + 2)) for the same n", general, True)
    for n, text in ((3, "0.116116"), (5, "0.027728"), (7, "0.010050"), (9, "0.001948"), (11, "0.000609")):
        delta = min((t for _, t in lower_terms(n)), key=float)
        check("Theorem 5(a): delta_%d lies between %s and the next multiple of 10^-6" % (n, text),
              (all(delta <= t for _, t in lower_terms(n)), Fr(text) < delta, delta < Fr(text) + Fr(1, 10 ** 6)),
              (True, True, True))


def fibre_vector(q, k, g, label):
    """psi(y, t) = g(y) (-1)^(label(y).t) on Z_2^q x Z_2^k, index 2^k y + t, not normalised."""
    return [g[y] * (-1) ** dot(label[y], t) for y in range(2 ** q) for t in range(2 ** k)]


def bent_fibres(k):
    """2^k fibres in Z_2^(k+1): floor(2^k/3) planes with signs (1,1,1,-1), the others single points
    with amplitude sqrt2 times larger."""
    planes = 2 ** k // 3
    g, label = [R2(0)] * 2 ** (k + 1), [0] * 2 ** (k + 1)
    for i in range(planes):
        for x in range(4):
            g[4 * i + x], label[4 * i + x] = R2(-1 if x == 3 else 1), i
    for i in range(planes, 2 ** k):
        g[4 * planes + i - planes], label[4 * planes + i - planes] = ROOT2, i
    return fibre_vector(k + 1, k, g, label)


def certificate(text):
    return [int(t) for t in text.split(",")]


def upper_bound_checks_odd():
    rng = random.Random(5)
    wrong = 0
    for _ in range(40):
        v = [rng.randint(-4, 4) for _ in range(8)]
        if any(v):
            wrong += d_times_f([a * b for a in v for b in (1, 1, 1, -1)]) != d_times_f(v)
    check("Lemma 4: tensoring with the bent vector (1,1,1,-1) keeps 2^n f, 40 random integer vectors", wrong, 0)
    wrong = 0
    for q, k in ((1, 2), (2, 1), (2, 2), (3, 2), (2, 3)):
        for _ in range(8):
            g = [rng.randint(-3, 3) for _ in range(2 ** q)]
            label = [rng.randrange(2 ** k) for _ in range(2 ** q)]
            w = walsh(fibre_vector(q, k, g, label))
            for value in range(2 ** k):
                part = walsh([a if b == value else 0 for a, b in zip(g, label)])
                wrong += [w[2 ** k * u + value] for u in range(2 ** q)] != [2 ** k * t for t in part]
    check("Lemma 5: the transform of a fibre vector is the list of transforms of its fibres, 40 random cases", wrong, 0)
    for k in range(6):
        value = Fr(3 * 2 ** k, 2 ** k + 2 ** k // 3)
        check("Theorem 5(b): the bent-fibre vector for n = %d has 2^n f = %s" % (2 * k + 1, value),
              d_times_f(bent_fibres(k)), R2(value))
    v = bent_fibres(2)
    w = walsh(v)
    s = sum(t * t for t in v)
    check("Section 8: for n = 5 the weights 32|psi|^2 are 0, 4/5, 8/5 and those of the transform 4/5, 8/5",
          ({(32 * t * t / s).a for t in v}, {(t * t / s).a for t in w}),
          ({Fr(0), Fr(4, 5), Fr(8, 5)}, {Fr(4, 5), Fr(8, 5)}))
    for n, text, bound in ((7, CERT7, Fr(222989, 10 ** 5)), (9, CERT9, Fr(222092, 10 ** 5))):
        v = certificate(text)
        check("Theorem 5(b): the integer vector for n = %d has 2^n f <= %s" % (n, float(bound)),
              (len(v), d_times_f(v) <= bound), (2 ** n, True))


def descent_check():
    """Floating point gradient descent for n = 5.  Evidence only."""
    rng = random.Random(6)
    d, best, starts = 32, 9.0, 30
    for _ in range(starts):
        v = [rng.gauss(0, 1) for _ in range(d)]
        step, value = 0.1, None
        for _ in range(1500):
            s = sum(t * t for t in v)
            r = math.sqrt(s)
            v = [t / r for t in v]
            w = walsh(v)
            now = d * (sum(t ** 4 for t in v) + sum(t ** 4 for t in w) / (d * d))
            if value is not None and now > value:
                v, w, now, step = old_v, old_w, value, step / 2
                if step < 1e-9:
                    break
            else:
                if value is not None and value - now < 1e-13:
                    value = now
                    break
                step *= 1.1
            value, old_v, old_w = now, v, w
            back = walsh([t ** 3 for t in w])
            g = [d * (4 * a ** 3 + 4 * b / (d * d)) for a, b in zip(v, back)]
            radial = sum(a * b for a, b in zip(g, v))
            v = [a - step * (b - radial * a) for a, b in zip(v, g)]
        best = min(best, value)
    check("floating point: %d descents for n = 5 end at 32 f >= 12/5, the best within 10^-6 of it" % starts,
          (best > 2.4 - 1e-9, best < 2.4 + 1e-6), (True, True))


# Integer vectors for Theorem 5(b): numerical minimisers, rounded.
CERT7 = (
    "1013,-871,-925,722,-635,-1013,-635,-635,925,925,-1013,871,-871,-871,-871,-1095,722,722,"
    "635,1013,-961,-1013,871,-1013,-635,-1013,925,-722,635,961,1013,-1095,871,-1013,925,-722,"
    "1013,635,635,635,722,722,-871,1013,871,871,-961,871,925,925,-1013,-635,1013,-1095,1013,"
    "-871,1013,635,-925,722,1095,-635,-961,-1013,925,-722,871,-961,1013,-1095,-871,1013,-871,"
    "961,722,722,-635,-961,1095,-1013,-961,-635,-722,-722,635,1013,-871,-871,722,-925,-1095,"
    "635,-635,-635,871,-961,-925,722,-1095,-871,-961,-1013,-1013,871,1095,871,925,925,-1095,"
    "635,1013,961,635,-1095,-925,-925,-1013,-635,871,871,-722,925,-635,-961,635,635,-1095,"
    "-871"
)
CERT9 = (
    "486,-350,483,-512,297,-221,-404,585,-447,443,-453,481,-427,-427,-416,330,-461,-423,-491,"
    "423,473,478,-111,-354,461,511,-526,-496,-298,464,292,-300,443,430,-453,393,366,413,-235,"
    "476,-377,-471,-471,-363,518,428,256,329,-523,380,420,-66,493,-425,-478,-510,-424,546,"
    "431,-411,-298,-392,440,-509,-467,487,-550,439,422,278,351,485,-416,389,-385,-462,-478,"
    "358,395,-512,332,-223,372,-286,-351,-470,-521,502,412,-508,-311,408,-432,576,471,-470,"
    "-554,-542,259,124,-449,-450,-421,474,516,466,512,-230,503,430,362,506,385,383,-468,-298,"
    "502,509,-390,-472,-489,-432,-520,538,16,-466,474,-524,272,495,436,-390,-218,-346,515,"
    "369,-495,424,-348,468,457,-441,511,463,-525,-487,-68,483,416,-199,-470,489,547,-345,388,"
    "-485,420,-465,479,-487,428,-448,-475,464,481,-415,443,375,-401,125,559,-506,456,-479,"
    "429,495,475,-483,-518,-370,-504,-497,-409,333,376,-520,155,-410,-327,-519,401,-431,-441,"
    "429,-434,-413,395,-353,-445,476,458,486,-457,-263,-562,527,-456,518,-381,477,413,-508,"
    "467,475,398,-417,501,386,508,-466,530,382,-556,448,-475,328,453,-517,-417,448,528,-186,"
    "-481,-482,534,-574,-464,-428,368,462,-444,458,467,455,-402,-285,-506,436,481,-464,-500,"
    "-550,-554,-411,370,505,412,506,525,-497,347,-425,421,466,-569,-332,-449,-461,436,137,"
    "508,515,-550,-458,-470,-563,467,468,496,-291,-219,-519,478,453,447,363,-475,-429,492,"
    "495,-398,457,-298,-496,-310,481,470,545,319,382,-319,-435,375,400,447,456,-457,-531,409,"
    "-532,401,-508,446,371,446,506,-387,464,507,533,-518,-537,425,532,-534,322,345,-398,-378,"
    "513,-268,496,-399,305,-443,-466,-490,485,-449,409,249,-531,528,-488,561,440,248,494,"
    "-510,479,527,-411,512,-472,491,523,-485,-442,-452,-377,406,-478,501,-229,468,-509,-433,"
    "425,-491,-535,-402,-383,-420,-550,-526,-448,-368,-446,527,-440,510,-480,-441,-498,545,"
    "520,387,388,268,-403,-104,-198,-441,-463,444,-396,523,288,424,-470,380,342,324,521,-338,"
    "528,504,-463,-504,-365,-419,-471,468,-335,375,534,-310,-398,492,-430,487,-511,436,-460,"
    "498,496,-514,-481,392,531,-435,-339,-489,512,489,493,-477,-363,450,464,-494,423,307,"
    "-383,-249,503,460,504,-340,-418,285,464,-469,-340,564,464,-356,-402,448,-245,432,564,"
    "537,-462,-469,380,488,-473,-235,464,445,-454,484,406,-438,541,500,-465,449,-438,-507,"
    "-508,-370,453,362,419,-411,428,399,-322,-387,-478,-447,442,512,372,-464,437,427,487,410,"
    "-490,417,-379,475,474,551,-430,-432,-195,427,426"
)


def main():
    autocorrelation_checks()
    matrix_bound_checks()
    upper_bound_checks()
    bent_checks()
    gram_checks(eight_cell_identity())
    minimiser_checks()
    quadratic_checks()
    direct_values()
    observer_checks()
    lower_bound_checks()
    upper_bound_checks_odd()
    descent_check()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
