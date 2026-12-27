"""Finite replay for compatible-table-purity.md.

A compatible table is a real symmetric positive semidefinite 8 x 8 matrix A of trace one,
indexed by three-bit words, for which A[x][y] does not change under any permutation of the
triple (x, y, x ^ y).  Exact arithmetic with rational numbers and numbers p + q sqrt(2).
Standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/compatible-table-purity.py
"""

import sys
from fractions import Fraction as F
from itertools import product


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


# ---------------------------------------------------------------------------
# Numbers p + q sqrt(2) with rational p, q
# ---------------------------------------------------------------------------

class R2:
    def __init__(self, p, q=0):
        self.p, self.q = F(p), F(q)

    def __add__(self, o):
        o = o if isinstance(o, R2) else R2(o)
        return R2(self.p + o.p, self.q + o.q)

    __radd__ = __add__

    def __neg__(self):
        return R2(-self.p, -self.q)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, R2) else R2(o)))

    def __mul__(self, o):
        o = o if isinstance(o, R2) else R2(o)
        return R2(self.p * o.p + 2 * self.q * o.q, self.p * o.q + self.q * o.p)

    __rmul__ = __mul__

    def inv(self):
        n = self.p ** 2 - 2 * self.q ** 2
        return R2(self.p / n, -self.q / n)

    def __eq__(self, o):
        o = o if isinstance(o, R2) else R2(o)
        return self.p == o.p and self.q == o.q

    def sign(self):
        p, q = self.p, self.q
        if q == 0:
            return (p > 0) - (p < 0)
        if p >= 0 and q > 0:
            return 1
        if p <= 0 and q < 0:
            return -1
        d = p * p - 2 * q * q
        return (1 if d > 0 else -1) * (1 if p > 0 else -1)


def compatible(A):
    return all(A[x][y] == A[y][x] and A[x][y] == A[x][x ^ y] for x in range(8) for y in range(8))


def purity(A):
    total = 0
    for row in A:
        for v in row:
            total = total + v * v
    return total


# Part 1: tables made from integer amplitudes ---------------------------------

SUBSPACES = [frozenset(H) for H in {frozenset(s) for s in
             ({0} | {a} | {b} | {a ^ b} | {c} | {a ^ c} | {b ^ c} | {a ^ b ^ c}
              for a in range(8) for b in range(8) for c in range(8))}]
check("F_2^3 has 16 subspaces", len(SUBSPACES) == 16)


def dephased(psi, r):
    n = sum(v * v for v in psi)
    return [[(F(psi[x] * psi[y], n) * (1 if x == y else r)) for y in range(8)] for x in range(8)]


def predicted(psi, r):
    support = frozenset(x for x in range(8) if psi[x])
    if r == 0:
        return support == {0}
    return support in SUBSPACES and all(psi[x] == r * psi[0] for x in support if x)


cases = hits = 0
good = True
for r in (F(0), F(1, 3), F(1, 2), F(1)):
    for psi in product((-1, 0, 1), repeat=8):
        if any(psi):
            cases += 1
            answer = compatible(dephased(psi, r))
            hits += answer
            good &= answer == predicted(psi, r)
check("all amplitudes in {-1,0,1} and r = 0, 1/3, 1/2, 1: %d inputs, %d compatible, exactly the "
      "predicted ones" % (cases, hits), good and cases == 26240)
good = True
for H in SUBSPACES:
    for p, q in ((1, 2), (1, 3), (2, 3), (3, 7)):
        psi = [0] * 8
        for x in H:
            psi[x] = p if x else q
        good &= compatible(dephased(psi, F(p, q)))
check("for every subspace the amplitudes (q; p, ..., p) with r = p/q are compatible", good)

# Part 2: the least purity ------------------------------------------------------

root = R2(1, 2)                                   # u = 1 + sqrt(8)
b = (root + 7).inv()
a = root * b
c = b * (7 * root.inv() - 1) * F(1, 6)
BEST = [[a if x == y == 0 else b if x == 0 or y == 0 or x == y else c for y in range(8)] for x in range(8)]
check("the table with u = 1 + sqrt(8) is compatible with trace one",
      compatible(BEST) and sum((BEST[x][x] for x in range(8)), R2(0)) == 1)
check("its purity is (47 - 24 sqrt(2))/42", purity(BEST) == R2(F(47, 42), F(-24, 42)))
check("0.3109255834 < (47 - 24 sqrt(2))/42 < 0.3109255835",
      (R2(F(47, 42), F(-24, 42)) - F("0.3109255834")).sign() > 0
      > (R2(F(47, 42), F(-24, 42)) - F("0.3109255835")).sign())


def rank_and_psd(A):
    """Symmetric elimination: number of positive pivots, None if a pivot is negative."""
    A = [list(row) for row in A]
    left, rank = list(range(8)), 0
    while left:
        pivot = next((i for i in left if (A[i][i]).sign() != 0), None)
        if pivot is None:
            return rank if all(A[i][j].sign() == 0 for i in left for j in left) else None
        if A[pivot][pivot].sign() < 0:
            return None
        rank += 1
        left.remove(pivot)
        inverse = A[pivot][pivot].inv()
        for i in left:
            for j in left:
                A[i][j] = A[i][j] - A[i][pivot] * inverse * A[pivot][j]
    return rank


check("it is positive semidefinite of rank 7", rank_and_psd(BEST) == 7)

# Polynomials as coefficient lists, lowest degree first.


def mul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, s in enumerate(p):
        for j, t in enumerate(q):
            out[i + j] += s * t
    return out


def add(p, q, k=1):
    n = max(len(p), len(q))
    p, q = p + [0] * (n - len(p)), q + [0] * (n - len(q))
    return [F(s + k * t) for s, t in zip(p, q)]


def diff(p):
    return [i * v for i, v in enumerate(p)][1:]


# With s = (7/u - 1)/6 the purity is N(u)/(u^2 (u+7)^2), N = u^4 + 21 u^2 + (7/6)(7-u)^2.
N = add([0, 0, 21, 0, 1], [v * F(7, 6) for v in mul([7, -1], [7, -1])])
D = mul([0, 0, 1], mul([7, 1], [7, 1]))
lhs = add(mul(diff(N), D), mul(N, diff(D)), -1)
# Expected: a positive constant times u (u+7) (u^2-2u-7)(6u^2-7u+49).
rhs = mul(mul([0, 7, 1], [-7, -2, 1]), [49, -7, 6])
ratio = lhs[-1] / rhs[-1]
while len(lhs) > len(rhs):
    assert lhs[-1] == 0
    lhs.pop()
ratio = lhs[-1] / rhs[-1]
check("on 1 <= u <= 7 the derivative is a positive multiple of (u^2-2u-7)(6u^2-7u+49)",
      ratio > 0 and lhs == [ratio * v for v in rhs])
check("6u^2-7u+49 has negative discriminant", 49 - 4 * 6 * 49 < 0)
# For u >= 7 the purity is (u^2+21)/(u+7)^2 with derivative of the sign of 7u-21.
check("for u >= 7 the derivative numerator 2u(u+7)-2(u^2+21) equals 14u-42",
      add(mul([0, 2], [7, 1]), [21, 0, 1], -2) == [-42, 14, 0])


def rational_table(u):
    b = 1 / (u + 7)
    a, c = u * b, b * (7 / u - 1) / 6
    return [[a if x == y == 0 else b if x == 0 or y == 0 or x == y else c for y in range(8)] for x in range(8)]


near = rational_table(F(23, 6))
check("u = 23/6 gives a compatible rational table of purity 694927/2235025",
      compatible(near) and purity(near) == F(694927, 2235025)
      and rank_and_psd([[R2(v) for v in row] for row in near]) == 7)

# Part 3: the least purity for integer amplitudes -------------------------------


def purity_formula(m, t):
    return (1 + 3 * m * t ** 2 + m * (m - 1) * t ** 3) / (1 + m * t) ** 2


good = True
for H in SUBSPACES:
    for p, q in ((1, 2), (1, 3), (2, 3), (1, 1), (3, 7)):
        psi = [0] * 8
        for x in H:
            psi[x] = p if x else q
        good &= purity(dephased(psi, F(p, q))) == purity_formula(len(H) - 1, F(p, q) ** 2)
check("the purity of every such table is (1+3mt^2+m(m-1)t^3)/(1+mt)^2 with t = r^2, m = |H|-1", good)
num, den = [F(1), F(0), F(21), F(42)], [F(1), F(14), F(49)]
lhs = add(mul(diff(num), den), mul(num, diff(den)), -1)
rhs = mul([14, 98], [-1, 3, 9, 21])
check("for m = 7 the derivative numerator is 14(1+7t)(21t^3+9t^2+3t-1)", lhs == [F(v) for v in rhs])


def cubic(t):
    return 21 * t ** 3 + 9 * t ** 2 + 3 * t - 1


lo, hi = F("0.185472093"), F("0.185472094")
check("the root t* of 21t^3+9t^2+3t-1 lies in (0.185472093, 0.185472094)", cubic(lo) < 0 < cubic(hi))
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if cubic(mid) < 0 else (lo, mid)
low = (1 + 21 * lo ** 2 + 42 * lo ** 3) / (1 + 7 * hi) ** 2
high = purity_formula(7, hi)
check("the infimum F_7(t*) lies in (0.3768061630, 0.3768061631)",
      F("0.3768061630") < low <= high < F("0.3768061631"))
check("the cubic has no rational root", all(cubic(F(s, d)) != 0 for d in (1, 3, 7, 21) for s in (1, -1)))
check("r = 1/2 with amplitudes (2,1,...,1) has purity 95/242 < 1/2",
      purity(dephased([2] + [1] * 7, F(1, 2))) == F(95, 242) < F(1, 2))
check("3/(m+3) >= 1/2 for m = 1, 2, 3", all(F(3, m + 3) >= F(1, 2) for m in (1, 2, 3)))

print("PASS %d checks" % CHECKS)
