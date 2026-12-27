"""Finite replay for feedback-tree-copies.md.

One step sends a frame P to D_c(P P^T), where D_c multiplies the off-diagonal entries by c.
P_j is the unnormalised frame after j steps and s_j = |P_j|^2 its squared Frobenius norm.

Exact rational arithmetic and polynomials with rational coefficients, except for the sampled growth
inequality in part 5, which uses floating-point numbers with a fixed seed.  Standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/feedback-tree-copies.py
"""

import random
import sys
from fractions import Fraction as F
from itertools import product
from math import comb, exp, sqrt


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


def step(M, c):
    n, m = len(M), len(M[0])
    return [[sum(M[i][k] * M[j][k] for k in range(m)) * (1 if i == j else c) for j in range(n)] for i in range(n)]


def frames(B, strengths):
    out = [B]
    for c in strengths:
        out.append(step(out[-1], c))
    return out


def norm2(M):
    return sum(v * v for row in M for v in row)


# Part 1: the minimal batch -----------------------------------------------------------


def minimal_batch(m):
    """n_min for the numbers m[1], ..., m[k] of effective lists of retention rates."""
    k = len(m)
    return sum(2 ** (j + 1) * v for j, v in enumerate(m[:-1])) + 2 ** (k + 1) * m[-1]


check("fixed strengths: n_min = 3*2^k - 2 for k < 12", all(minimal_batch([1] * k) == 3 * 2 ** k - 2 for k in range(1, 12)))
check("two steps: 10 copies for fixed strengths, 18 with two second strengths",
      minimal_batch([1, 1]) == 10 and minimal_batch([1, 2]) == 18)

# Part 2: the z^2 coefficient H_j(t) of the squared norm on two active rows --------------


class Series:
    """x0 + x1 z + x2 z^2 with polynomial coefficients in t, modulo z^3."""

    def __init__(self, parts):
        self.parts = (list(parts) + [[]] * 3)[:3]

    def __add__(self, o):
        return Series([padd(p, q) for p, q in zip(self.parts, o.parts)])

    def __mul__(self, o):
        out = [[], [], []]
        for i in range(3):
            for j in range(3 - i):
                out[i + j] = padd(out[i + j], pmul(self.parts[i], o.parts[j]))
        return Series(out)

    def scale(self, k):
        return Series([[k * v for v in p] for p in self.parts])


def padd(p, q):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def pmul(p, q):
    out = [F(0)] * max(len(p) + len(q) - 1, 0)
    for i, s in enumerate(p):
        for j, t in enumerate(q):
            out[i + j] += s * t
    return trim(out)


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def second_coefficient(strengths):
    """z^2 coefficient of the squared norm of P_j when the active Gram matrix is [[1, z], [z, t]]."""
    x, y, e = Series([[F(1)]]), Series([[F(0), F(1)]]), Series([[], [F(1)]])
    e = e.scale(strengths[0])
    for c in strengths[1:]:
        x, y, e = x * x + e * e, y * y + e * e, (e * (x + y)).scale(c)
    return (x * x + y * y + (e * e).scale(2)).parts[2]


def predicted(strengths):
    j, total, w = len(strengths), [], F(1)
    for i, c in enumerate(strengths, 1):
        w *= F(c) ** 2
        s = [F(1)] * 2 ** (i - 1)                          # (1 - t^b)/(1 - t) with b = 2^(i-1)
        term = [w * v for v in pmul(s, s)]
        gap = 2 ** j - 2 ** i
        factor = [F(2)] if i == j else [F(2 ** (j - i))] + [F(0)] * (gap - 1) + [F(2 ** (j - i))]
        total = padd(total, pmul(term, factor))
    return total


def recover(coefficient, j):
    """The products w_i read off from H_j, as in the proof."""
    p = pmul(coefficient, [F(1), F(-2), F(1)])
    p += [F(0)] * (2 ** j + 1 - len(p))
    w = []
    for i in range(1, j):
        previous = 2 ** (j - i + 1) * w[-1] if w else 0
        w.append((p[2 ** (i - 1)] - previous) / (-(2 ** (j - i + 1))))
    w.append((p[0] - sum(2 ** (j - i) * v for i, v in enumerate(w, 1))) / 2)
    return w


RATES = (F(0), F(1, 3), F(1, 2), F(1))
good = back = True
seen = {}
for j in range(1, 5):
    for strengths in product(RATES, repeat=j):
        got = second_coefficient(strengths)
        good &= got == predicted(strengths)
        w, value = [], F(1)
        for c in strengths:
            value *= c * c
            w.append(value)
        back &= recover(got, j) == w
        effective = strengths[:strengths.index(0) + 1] if 0 in strengths else strengths
        seen.setdefault((j, tuple(got)), set()).add(effective)
check("the formula for H_j holds for all 340 lists of up to 4 rates from {0, 1/3, 1/2, 1}", good)
check("the coefficients at t^0, t^1, t^2, t^4 return the products c_1^2...c_i^2", back)
check("two lists of equal length give the same H_j exactly when they agree up to the first zero",
      all(len(v) == 1 for v in seen.values()))

# Part 3: coprime norms.  Two active rows and one further row with the single entry u -------

random.seed(7)


def norm_in_u(rows, strengths):
    """Squared norm as a polynomial in u: u^(2^(j+1)) + A with a number A."""
    M = [[F(v) for v in row] for row in rows]
    return norm2(frames(M, strengths)[-1])


def with_u(rows, u):
    return [row + [F(0)] for row in rows] + [[F(0)] * len(rows[0]) + [F(u)]]


good = True
rows = [[F(2), F(1)], [F(1), F(3)]]
for strengths in product(RATES, repeat=3):
    for j in (1, 2, 3):
        base = norm_in_u(rows, strengths[:j])
        good &= base > 0 and all(norm_in_u(with_u(rows, u), strengths[:j]) == base + F(u) ** 2 ** (j + 1) for u in (1, 2, 3))
check("on the restricted inputs the squared norm is u^(2^(j+1)) + A with A > 0", good)

# Part 4: success on a minimal batch, and the lower bound for repeated trials ----------------

one = [[F(i == j == 0) for j in range(8)] for i in range(8)]
flat_square = [[F(i == j, 8) for j in range(8)] for i in range(8)]      # B B^T for B = 1/sqrt(8)
s = [norm2(M) for M in frames(one, (F(1, 2), F(1, 3)))]
check("the one-slot input has s_1 = s_2 = 1", s[1] == s[2] == 1)
s1 = norm2(flat_square)
s2 = norm2(step(flat_square, F(1, 3)))
check("the flat input has s_1 = 1/8 and s_2 = 1/8^3", (s1, s2) == (F(1, 8), F(1, 8 ** 3)))
check("so s_1 s_2^2 = 1/8^7, and this product has degree 2*(2 + 2*4) = 20 = 2*10", s1 * s2 ** 2 == F(1, 8 ** 7) and 2 * (2 + 2 * 4) == 20)

good = True
for h in ((1, -1, 0, 0, 0, 0, 0, 0), (3, -1, -1, -1, 2, -2, 0, 0), (7, -1, -1, -1, -1, -1, -1, -1)):
    size = sum(v * v for v in h)
    for j in range(1, 6):
        d = 2 ** j
        # p_i = B_ii^(2d)/sum; at the flat input p_i = 1/8 and p_i' = 2 d h_i/sqrt(8 size).
        information = sum(F(4 * d * d * v * v, 8 * size) / F(1, 8) for v in h)
        good &= sum(h) == 0 and information == 4 * 4 ** j
check("one diagonal reading at step j has Fisher information 4*4^j at the flat input", good)
check("sum_j 4^j + 4^k = (7*4^k - 4)/3 for k < 12",
      all(3 * (sum(4 ** j for j in range(1, k + 1)) + 4 ** k) == 7 * 4 ** k - 4 for k in range(1, 12)))


def tensor_second_norm(n):
    """Squared norm of the second derivative at 0 of (cos t e_0 + sin t e_1)^(x n)."""
    total = 0
    for word in product((0, 1), repeat=n):
        ones = sum(word)
        # Taylor coefficient of cos^(n-ones) sin^ones at order 2, times 2.
        total += {0: n * n, 1: 0, 2: 4}.get(ones, 0)
    return total


check("the second derivative of the n-fold product has squared norm 3n^2 - 2n for n < 12",
      all(tensor_second_norm(n) == 3 * n * n - 2 * n for n in range(1, 12)))

# Part 5: upper bounds --------------------------------------------------------------------------


def random_unit(rng, n=8):
    M = [[rng.gauss(0, 1) for _ in range(n)] for _ in range(n)]
    size = sqrt(norm2(M))
    return [[v / size for v in row] for row in M]


good = True
for _ in range(20):
    B = [[F(random.randint(-3, 3)) for _ in range(4)] for _ in range(4)]
    strengths = [F(random.randint(0, 4), 4) for _ in range(3)]
    P = frames(B, strengths)
    good &= all(sum(P[i][x][x] for x in range(4)) == norm2(P[i - 1]) for i in range(1, 4))
check("tr P_i = |P_(i-1)|^2 on 20 random integer inputs", good)

M8 = (1 + sqrt(8)) / 2
check("4M = 2 + 4 sqrt(2) for M = (1 + sqrt(8))/2, by squaring: (4M - 2)^2 = 32", abs((4 * M8 - 2) ** 2 - 32) < 1e-12)


def growth(rng, j, strengths, constant, frame_map):
    v = random_unit(rng)
    z = random_unit(rng)
    radius = rng.choice((0.01, 0.1, 1.0)) / constant
    w = random_unit(rng)
    moved = [[x + radius * complex(y, u) / sqrt(2) for x, y, u in zip(r1, r2, r3)] for r1, r2, r3 in zip(v, z, w)]
    left = sqrt(sum(abs(x) ** 2 for row in frame_map(moved, strengths) for x in row))
    right = sqrt(8) * sqrt(sum(abs(x) ** 2 for row in frame_map(v, strengths) for x in row)) * exp(constant * radius)
    return left <= right * (1 + 1e-9)


def last(M, strengths):
    return frames(M, strengths)[-1]


HADAMARD = [[(-1) ** (i & j).bit_count() / sqrt(8) for j in range(8)] for i in range(8)]


def walsh(Z, strengths):
    """The polynomial values p_(i,h) used for translation-invariant row marginals."""
    T = [[sum(HADAMARD[k][h] * Z[k][l] for k in range(8)) for l in range(8)] for h in range(8)]
    p = [sum(x * x for x in row) for row in T]
    for i, c in enumerate(strengths):
        if i:
            p = [x * x for x in p]
        mean = sum(p) / 8
        p = [c * x + (1 - c) * mean for x in p]
    return [p]


rng = random.Random(11)
general = binary = invariant = True
for _ in range(60):
    for j in (1, 2, 3):
        strengths = [rng.random() for _ in range(j)]
        general &= growth(rng, j, strengths, 2 ** j * sqrt(8 * M8 ** (j - 1)), last)
        binary &= growth(rng, j, [rng.choice((0.0, 1.0)) for _ in range(j)], 8 * 2 ** j, last)
        invariant &= growth(rng, j, strengths, sqrt(8) * 2 ** j, walsh)
check("growth bound for arbitrary rates on 180 random complex perturbations (sampled)", general)
check("growth bound for rates 0 and 1 on 180 random complex perturbations (sampled)", binary)
check("growth bound for the Walsh polynomials on 180 random complex perturbations (sampled)", invariant)

good = True
for _ in range(10):
    strengths = [F(random.randint(0, 4), 4) for _ in range(3)]
    weights = [F(random.randint(1, 9)) for _ in range(8)]
    # Row marginal W diag(weights) W^T with the Walsh matrix W: invariant under the eight translations.
    G = [[sum(weights[h] * (-1) ** ((i ^ j) & h).bit_count() for h in range(8)) / 8 for j in range(8)] for i in range(8)]
    P, p = [[G[i][j] * (1 if i == j else strengths[0]) for j in range(8)] for i in range(8)], weights
    p = [strengths[0] * x + (1 - strengths[0]) * sum(p) / 8 for x in p]
    for c in strengths[1:]:
        P = step(P, c)
        p = [x * x for x in p]
        p = [c * x + (1 - c) * sum(p) / 8 for x in p]
    good &= P == [[sum(p[h] * (-1) ** ((i ^ j) & h).bit_count() for h in range(8)) / 8 for j in range(8)] for i in range(8)]
check("for translation-invariant row marginals P_j has the Walsh eigenvalues p_(j,h), exactly, 10 cases", good)

check("binomial(n, l) >= (n/l)^l for 1 <= l <= n <= 40",
      all(comb(n, l) * l ** l >= n ** l for n in range(1, 41) for l in range(1, n + 1)))
check("(1 - 1/(2n))^(2n) >= 1/4 for n < 200", all(F(2 * n - 1, 2 * n) ** (2 * n) >= F(1, 4) for n in range(1, 200)))

print("PASS %d checks" % CHECKS)
