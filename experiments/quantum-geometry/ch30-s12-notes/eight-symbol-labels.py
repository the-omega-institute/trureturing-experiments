"""Checks for eight-symbol-labels.md. Standard library only. Prints PASS <n> checks.

Classical labels with eight symbols (worst case exactly 1/4) and real
eight-dimensional labels (at least 1/2, strictly below 1 - 1/sqrt 5).
"""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, sqrt

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


# 1. Sixty-four of the seventy 4-subsets: worst-case success exactly 1/4.
subsets = list(combinations(range(8), 4))
check(len(subsets) == 70, "70 four-element subsets of eight symbols")
chosen = [set(s) for s in subsets[:64]]
worst = min(Fraction(len(a - b), 4) for a in chosen for b in chosen if a != b)
check(worst == Fraction(1, 4), "uniform sampling from distinct 4-sets: worst case exactly 1/4")

# 2. LYM weights: (1/C(8,k) + 1/C(8,k'))/2 with k' = k-1 for k >= 4, else k; minimum 9/560 at k = 4, 5.
def weight(k):
    kk = k - 1 if k >= 4 else k
    return (Fraction(1, comb(8, k)) + Fraction(1, comb(8, kk))) / 2


ws = {k: weight(k) for k in range(1, 9)}
check(min(ws.values()) == Fraction(9, 560) and ws[4] == ws[5] == Fraction(9, 560), "least weight 9/560, at sizes 4 and 5")
check(64 * Fraction(9, 560) > 1 and 62 * Fraction(9, 560) <= 1, "64 weights of 9/560 exceed 1; 62 do not")
# LYM by the permutation argument, checked on all antichains of a small ground set (n = 4).
ok = True
ground = range(4)
all_sets = [frozenset(c) for k in range(5) for c in combinations(ground, k)]
perms = list(permutations(ground))
for mask in range(1, 1 << len(all_sets)):
    fam = [all_sets[i] for i in range(len(all_sets)) if mask >> i & 1]
    if any(a < b for a in fam for b in fam):
        continue
    lym = sum(Fraction(1, comb(4, len(a))) for a in fam)
    prefix_hits = max(sum(1 for a in fam if a == frozenset(p[:len(a)])) for p in perms)
    ok &= lym <= 1 and prefix_hits <= 1
check(ok, "every antichain on 4 points: at most one member is a prefix of each permutation, and LYM holds")

# 3. Real labels: first coordinate +1, even number of minus signs.
vecs = [v for v in product((1, -1), repeat=8) if v[0] == 1 and v.count(-1) % 2 == 0]
check(len(vecs) == 64, "64 sign vectors")
ips = {Fraction(sum(a * b for a, b in zip(u, w)), 8) for u, w in combinations(vecs, 2)}
check(ips == {Fraction(1, 2), Fraction(0), Fraction(-1, 2)}, "distinct inner products are 1/2, 0, -1/2")
check(min(1 - abs(x) for x in ips) == Fraction(1, 2), "worst-case unambiguous success 1 - |g| >= 1/2")

# 4. The matrix bound: dimension of traceless symmetric 8x8 matrices, the norm of T_i, the polynomial identity.
check(8 * 9 // 2 - 1 == 35, "traceless symmetric 8x8 matrices form a 35-dimensional space")
check(1 - Fraction(2, 8) + Fraction(8, 64) == Fraction(7, 8), "||u u^T - I/8||^2 = 7/8")
ok = all(Fraction(x) ** 4 - Fraction(x) ** 2 / 5 == (Fraction(x) ** 2 - Fraction(1, 8)) ** 2 + Fraction(x) ** 2 / 20 - Fraction(1, 64)
         for x in [Fraction(i, 7) for i in range(-7, 8)])
check(ok, "x^4 - x^2/5 = (x^2 - 1/8)^2 + x^2/20 - 1/64")
N = 64
lower = Fraction(7 * N, 8) ** 2 / 35 + Fraction(N * N, 8) / 20 - Fraction(N * N, 64)
check(lower == Fraction(N * N, 80) and N * (1 - Fraction(1, 5)) == Fraction(N * N, 80), "sum f(g_ij) >= N^2/80 = N f(1) at N = 64")
# (I + A/sqrt5)^2 = 8 (I + A/sqrt5)  <=>  A^2 = 35 I + 6 sqrt5 A: compare coefficients of I and A in Q(sqrt5).
# Left: I + (2/sqrt5) A + A^2/5; right: 8 I + (8/sqrt5) A.  So A^2 = 35 I + 30/sqrt5 A = 35 I + 6 sqrt5 A.
check(5 * (8 - 1) == 35 and Fraction(5 * (8 - 2), 1) == 30 and 30 / sqrt(5) - 6 * sqrt(5) < 1e-12, "A^2 = 35 I + 6 sqrt5 A")
print(f"PASS {checks} checks")
