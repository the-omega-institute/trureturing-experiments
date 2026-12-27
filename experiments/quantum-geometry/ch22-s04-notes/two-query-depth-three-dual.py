"""Two adaptive queries cannot decide the depth-three Robin minimum.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/two-query-depth-three-dual.py

The program rebuilds the 64 bilateral gates, the depth-three constant words
and their Robin minimum positions, writes the linear equations of the note
and checks that the integer certificate in ../replay/robin-two-query-dual.txt
cancels every variable while the right side becomes 10.
"""

import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


HALF_UNITS = [(1, *s) for s in product((1, -1), repeat=3)]


def gate(d):
    """Return 4*U_d as a 4x4 integer matrix, d = 8*a + b, x -> l_a x conj(r_b)."""
    left, right = HALF_UNITS[d // 8], HALF_UNITS[d % 8]
    columns = []
    for e in range(4):
        x = tuple(int(i == e) for i in range(4))
        columns.append(qmul(qmul(left, x), conj(right)))
    return [[columns[c][r] for c in range(4)] for r in range(4)]


def sigma(n):
    total, p, m = 1, 2, n
    while p * p <= m:
        if m % p == 0:
            power, s = 1, 1
            while m % p == 0:
                m //= p
                power *= p
                s += power
            total *= s
        p += 1
    if m > 1:
        total *= m + 1
    return total


def first_minimum(q):
    """First k with ruler gain H_k >= divisor gain B_k on the ray 64^k q."""
    c = arb.const_euler().exp()
    a = (q & -q).bit_length() - 1
    m = q >> a
    ratio = Fraction(sigma(m), m)
    k = 0
    while True:
        x = arb(q).log() + k * arb(64).log()
        h = c * ((x + arb(64).log()) / x).log()
        b = arb(63 * ratio.numerator) / (64 * 2**a * 64**k * ratio.denominator)
        if h > b:
            return k
        if not h < b:
            raise AssertionError("unresolved comparison")
        k += 1


def main():
    ctx.prec = 256
    gates = [gate(d) for d in range(64)]
    for g in gates:
        prod_t = [[sum(g[i][k] * g[j][k] for k in range(4)) for j in range(4)] for i in range(4)]
        if prod_t != [[16 * (i == j) for j in range(4)] for i in range(4)]:
            raise AssertionError("gate is not 4 times an orthogonal matrix")
    check("64 gates, each equal to 4 times a real orthogonal matrix", len(gates) == 64)

    stride = 64**2 + 64 + 1
    depths = [first_minimum(64**3 + d * stride) for d in range(64)]
    check("constant words (d,d,d) at depth 3: 20 minima at the parent, 44 after one zero frame",
          Counter(depths) == {0: 20, 1: 44})

    data = (Path(__file__).resolve().parent.parent / "replay" / "robin-two-query-dual.txt").read_text()
    weights = {}
    for line in data.split("\n"):
        if line.strip():
            i, v = map(int, line.split())
            if i in weights or v == 0:
                raise AssertionError("repeated or zero weight")
            weights[i] = v
    check("certificate has 234 nonzero integer weights", len(weights) == 234)

    # Variables: X[(u, v)] with u <= v, u = 16 b + 4 c + d indexing z_{bcd};
    # rho[(d, f)] with d <= f.  All equations are stored as coefficient maps.
    total_x, total_rho = Counter(), Counter()
    rhs = Fraction(0)
    row = 0
    pair_rows = 0
    pair_abs = 0
    for i in range(64):
        for j in range(i):
            if depths[i] == depths[j]:
                continue
            w = weights.get(row, 0)
            if w:
                pair_rows += 1
                pair_abs += abs(w)
                gi, gj = gates[i], gates[j]
                # Re <psi_i, psi_j> = sum_a sum U^i_ab U^i_cd U^j_a b' U^j_ef X[bcd, b'ef]
                for a in range(4):
                    left = [(16*b + 4*c + d, gi[a][b] * gi[c][d])
                            for b, c, d in product(range(4), repeat=3) if gi[a][b] * gi[c][d]]
                    right = [(16*b + 4*c + d, gj[a][b] * gj[c][d])
                             for b, c, d in product(range(4), repeat=3) if gj[a][b] * gj[c][d]]
                    for u, s in left:
                        for v, t in right:
                            # gates are 4U, so this is 256 times the true coefficient
                            total_x[min(u, v), max(u, v)] += Fraction(w * s * t, 256)
            row += 1
    check("880 cross-class ordered pairs (20 x 44)", row == 880)
    check("147 of the cross-class equations carry nonzero weight", pair_rows == 147)
    for h, k in combinations_with_replacement(range(16), 2):
        w = weights.get(row, 0)
        # sum_b X[b h, b k] - delta_{ce} rho[d f] = 0 with h = 4c + d, k = 4e + f
        for b in range(4):
            total_x[16*b + h, 16*b + k] += w
        if h // 4 == k // 4:
            total_rho[h % 4, k % 4] -= w
        row += 1
    check("136 isometry equations follow", row == 880 + 136)
    w = weights.get(row, 0)
    for d in range(4):
        total_rho[d, d] += w
    rhs += w  # trace equation: Tr rho = 1
    check("the last row is the unit trace with weight 10", w == 10 and max(weights) == row)
    check("all 2080 Gram coefficients cancel", not any(total_x.values()))
    check("all 10 density coefficients cancel", not any(total_rho.values()))
    check("number of real variables is 2080 + 10 = 2090", 64 * 65 // 2 + 4 * 5 // 2 == 2090)
    check("the combined right side is 10, so the system is inconsistent", rhs == 10)
    bound = Fraction(10, pair_abs)
    check("sum of absolute pair weights is 306, overlap bound 5/153",
          pair_abs == 306 and bound == Fraction(5, 153))
    err = (1 - (1 - (arb(5) / 153)**2).sqrt()) / 2
    check("Helstrom error at overlap 5/153 lies in (2.6e-4, 2.7e-4)",
          err > arb("0.00026") and err < arb("0.00027"))
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
