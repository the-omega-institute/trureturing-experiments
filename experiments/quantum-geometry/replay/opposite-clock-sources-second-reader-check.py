"""Second-reader check for the notes on opposite clock sources.

Written separately from the two certificate programs of the notes.
(a) The lower bounds of Theorems 1 and 2 of the main note: for every multiset
    of three multiplicities the box [0,1]^3 of the three values is bisected,
    and every leaf is decided by comparisons of integers (a constraint cannot
    hold on the box, an assumed ordering fails, or the fourth power sum
    exceeds the threshold on the whole box). No type is solved.
(b) The explicit pairs of Theorems 3, 4 and 5: Newton's identities in rational
    arithmetic, Sturm counts of the completing polynomials, and the exact
    values of D.
Needs sympy. Prints eight lines and "RESULT: all as stated"; exit status 0.
"""
import sys, time
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
import sympy as sp

def lower_bound(name, c, thr, N):
    t0 = time.time(); leaves = 0; types = 0; maxdepth = 0
    for k in cwr(range(1, N + 1), 3):
        if sum(k) > N: continue
        types += 1
        stack = [((0, 0, 0), (1, 1, 1), 0, 0)]          # lo, hi as integers over 2^E, E, depth
        while stack:
            lo, hi, E, d = stack.pop()
            maxdepth = max(maxdepth, d)
            done = False
            for i in (0, 1):
                if k[i] == k[i + 1] and lo[i] > hi[i + 1]: done = True
            if not done:
                for p in (1, 2, 3):
                    L = sum(a * x ** p for a, x in zip(k, lo)); U = sum(a * x ** p for a, x in zip(k, hi))
                    s = 1 << (E * p)
                    if L * c[p - 1].denominator > c[p - 1].numerator * s or U * c[p - 1].denominator < c[p - 1].numerator * s:
                        done = True; break
            if not done and sum(a * x ** 4 for a, x in zip(k, lo)) * thr.denominator > thr.numerator * (1 << (4 * E)):
                done = True
            if done:
                leaves += 1; continue
            if d > 400: print(name, "depth limit at type", k); return False
            j = max(range(3), key=lambda i: hi[i] - lo[i])
            if (lo[j] + hi[j]) % 2:
                lo = tuple(2 * x for x in lo); hi = tuple(2 * x for x in hi); E += 1
            m = (lo[j] + hi[j]) // 2
            stack.append((lo, hi[:j] + (m,) + hi[j + 1:], E, d + 1))
            stack.append((lo[:j] + (m,) + lo[j + 1:], hi, E, d + 1))
    print("(a) %s: N = %d, %d types, %d leaves, max depth %d, %.0f s: every point has sum w^4 > %s" % (name, N, types, leaves, maxdepth, time.time() - t0, thr))
    return True

x = sp.symbols('x')
def complete(pk, t, n):
    """power sums pk[1..n] of the whole vector, known entries t: monic polynomial of the n remaining entries and their next power sum."""
    P = [None] + [pk[i] - sum(v ** i for v in t) for i in range(1, n + 1)]
    e = [sp.Integer(1)]
    for kk in range(1, n + 1):
        e.append(sum((-1) ** (i - 1) * e[kk - i] * P[i] for i in range(1, kk + 1)) / kk)
    poly = sp.Poly(sum((-1) ** i * e[i] * x ** (n - i) for i in range(n + 1)), x)
    Pnext = sum((-1) ** (i - 1) * e[i] * P[n + 1 - i] for i in range(1, n + 1))
    return poly, Pnext
def real_simple(poly, t, positive=False):
    n = poly.degree()
    cnt = poly.count_roots(0, None) if positive else poly.count_roots()
    sqf = sp.gcd(poly, poly.diff()).degree() == 0
    return cnt == n and sqf and all(poly.eval(v) != 0 for v in t) and poly.eval(0) != 0 and len(set(t)) == len(t) and all(v != 0 for v in t)
R = sp.Rational
ok = True
# Theorem 3 (symmetric, weights q): sum q = 1/2, sum q^2 = 1/10, sum q^3 = 1/35, D = 350 sum q^4 - 3
d = R(1, 10 ** 6)
tm = [R(13129, 10 ** 6) + (j - R(9, 2)) * d for j in range(1, 9)]
tp = [j * d for j in range(1, 5)] + [R(27236, 10 ** 6) + j * d for j in range(1, 5)]
stated3 = {'minus': -R(1949920165310641453, 4 * 10 ** 22), 'plus': R(92073450599356421989, 5 * 10 ** 21)}
for nm, t in (('minus', tm), ('plus', tp)):
    poly, P4 = complete({1: R(1, 2), 2: R(1, 10), 3: R(1, 35)}, t, 3)
    D = 350 * (P4 + sum(v ** 4 for v in t)) - 3
    good = real_simple(poly, t, positive=True) and all(v > 0 for v in t) and D == stated3[nm]
    ok &= bool(good); print("(b) Theorem 3", nm, "three positive simple roots, none a t_j:", real_simple(poly, t, True), " D =", float(D), " equals the stated fraction:", D == stated3[nm])
# Theorem 4 (family A)
pk4 = {1: R(117, 100), 2: R(1), 3: R(0), 4: R(1, 5), 5: -R(17, 20000), 6: R(2, 35), 7: R(39, 100000)}
stated4 = {'minus': -R(258507134293898924573299070377724135395463, 5 * 10 ** 45), 'plus': R(1250814375329944731541763903640060173124537, 5 * 10 ** 45)}
for nm, c0 in (('minus', R(11, 80)), ('plus', R(7, 50))):
    t = [c0 + j * d for j in range(1, 12)]
    poly, P8 = complete(pk4, t, 7)
    D = 175 * (P8 + sum(v ** 8 for v in t)) - 3
    ok &= bool(real_simple(poly, t) and D == stated4[nm]); print("(b) Theorem 4", nm, "seven real simple roots, none 0 or a t_j:", real_simple(poly, t), " D =", float(D), " equals the stated fraction:", D == stated4[nm])
# Theorem 5 (family B)
pk5 = {1: R(0), 2: R(1), 3: R(0), 4: R(1, 5), 5: R(3136101, 10 ** 9), 6: R(2, 35), 7: R(2077682, 10 ** 9)}
n5 = {'minus': [-107677297, -107289870, -106777131, -106075033, -105282213, -103835970, -101911082, 154439482, 154643518, 154983781, 155349993, 155982177, 157275078],
      'plus': [-108189421, -106480371, -105213499, -104246367, -103614819, -102977005, -102536900, 154507147, 156067099, 156843033, 157150828, 157375587, 157541151]}
stated5 = {'minus': -R(4069929549999400657799254684587526849407784802036991222714577163, 5 * 10 ** 69), 'plus': R(2068618410312011669462955486978154323227516504884743654189618921, 25 * 10 ** 68)}
for nm in ('minus', 'plus'):
    t = [R(v, 10 ** 9) for v in n5[nm]]
    poly, P8 = complete(pk5, t, 7)
    D = 175 * (P8 + sum(v ** 8 for v in t)) - 3
    ok &= bool(real_simple(poly, t) and D == stated5[nm]); print("(b) Theorem 5", nm, "seven real simple roots, none 0 or a t_j:", real_simple(poly, t), " D =", float(D), " equals the stated fraction:", D == stated5[nm])
sys.stdout.flush()
ok &= lower_bound("symmetric family", [F(1, 2), F(1, 10), F(1, 35)], F(3, 350), 10); sys.stdout.flush()
ok &= lower_bound("general real roots", [F(1), F(1, 5), F(2, 35)], F(3, 175), 17)
print("RESULT:", "all as stated" if ok else "FAILED")
sys.exit(0 if ok else 1)
