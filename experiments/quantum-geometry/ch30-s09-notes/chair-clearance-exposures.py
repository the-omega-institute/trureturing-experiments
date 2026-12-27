"""Check program for chair-clearance-exposures.md (standard library only)."""
from fractions import Fraction as F
from itertools import product
from math import pi as PI

from exact_tools import add, atan, check, div, finish, mul, pi, sqrt, sub

h = F(1, 10)


def rows(c, q):
    """Rotation about (1,1,1) with cosine c and q = sine / sqrt 3."""
    a, b, d = (1 + 2 * c) / 3, (1 - c) / 3 + q, (1 - c) / 3 - q
    return (a, d, b), (b, a, d), (d, b, a)


def turn(m, p):
    return tuple(sum(x * y for x, y in zip(r, p)) for r in m)


def by_u(u):
    n = 1 + 3 * u * u          # u = tan(alpha/2)/sqrt 3
    return rows((1 - 3 * u * u) / n, 2 * u / n)


def in_outer(p):
    m = [abs(x) for x in p]
    return min(p) < 0 and all(h < x < 2 + h for x in m) and max(m) > 1 + h


# --- clearance of the turned chair, exact rational angles u = k/300, 0 <= alpha <= 60 degrees ---
corners = [p for p in product((-1, 1), repeat=3) if p != (1, 1, 1)]
e = F(1, 10 ** 4)
reach_ok = overlap_ok = True
passes = []
for k in range(0, 101):
    u = F(k, 300)
    m = by_u(u)
    reach = max(abs(x) for p in corners for x in turn(m, p))
    reach_ok &= reach - 1 == 4 * u * (1 - u) / (1 + 3 * u * u)
    if reach <= 1 + h:
        passes.append(k)
    else:
        near = [(1 - e, -1 + e, 1 - e), (1 - e, -1 + e, F(1, 2))]
        overlap_ok &= any(in_outer(turn(m, p)) for p in near)
check("reach - 1 = 4u(1-u)/(1+3u^2) for 101 angles", reach_ok)
check("passing angles are exactly k <= 7 (u <= 0.0233..), since the root is 0.02571", passes, list(range(8)))
check("beyond the threshold a point of the open chair lies in an open outer chair", overlap_ok)
root = div(sub(40, sqrt(F(1428))), 86)
val = add(sub(mul(43, mul(root, root)), mul(40, root)), 1)
check("(40 - sqrt 1428)/86 solves 43u^2 - 40u + 1 = 0", val[0] <= 0 <= val[1])

# --- constants ---
w = mul(sqrt(F(3)), root)
mid = F((w[0] * 10 ** 60).__floor__(), 10 ** 60)
r = mul(6, (atan(mid)[0], atan(mid + F(2, 10 ** 60))[1]))
assert mid <= w[0] and w[1] <= mid + F(2, 10 ** 60)
s = div(pi(), 3)
delta = mul(2, atan(F(19, 180)))
k = mul(F(3, 2), delta)
two_pi = mul(2, pi())
star = sub(div(s, 2), r)
print(f"      r = {float(r[0]):.12f}, delta = {float(delta[0]):.12f}")


def less(x, y):
    x, y = add(x, 0), add(y, 0)
    return x[1] < y[0]


check("the four label windows are disjoint: 2r < s", less(mul(2, r), s))
check("0 < s - 3r < K_* = s/2 - r < r < k", less(0, sub(s, mul(3, r))) and less(sub(s, mul(3, r)), star)
      and less(star, r) and less(r, k))
kmax = sub(mul(2, k), star)
tmax = sub(add(mul(3, r), kmax), s)
check("conditions of the lemma on [K_*, 2k - K_*]: K < s/2, 3s > 8r, t < 2K_*, t < 2r, t < s/2",
      less(kmax, div(s, 2)) and less(mul(8, r), mul(3, s)) and less(tmax, mul(2, star))
      and less(tmax, mul(2, r)) and less(tmax, div(s, 2)))
kd = sub(k, F("0.03"))
g = div(sub(add(mul(3, r), kd), s), two_pi)
check("offset 0.02: r < k - 0.03, minimum (3r + k - 0.03 - s)/(2 pi) = 0.006262615 to 9 digits",
      less(r, kd) and all(abs(x - F("0.006262615")) < F(1, 2 * 10 ** 9) for x in g))
d_star = sub(delta, mul(F(2, 3), star))
check("first collision at delta - (2/3)(s/2 - r) = 0.039277141 to 9 digits",
      all(abs(x - F("0.039277141")) < F(1, 2 * 10 ** 9) for x in d_star))
xor = div(mul(2, star), pi())
check("paired disagreement 2K_*/pi lies in (0.16334, 0.16335)", F("0.16334") < xor[0] and xor[1] < F("0.16335"))

# --- floating-point cross-checks that do not use the formula for the minimum ---
R, SS, KK = float(r[0]), PI / 3, float(k[0])
C = (0.0, SS, 3 * SS, 4 * SS)


def dist(x):
    return abs((x + PI) % (2 * PI) - PI)


def record(x, y):
    a = dist(x + y) <= R
    j = [i + 1 for i, c in enumerate(C) if dist(2 * x + y + c) <= R]
    assert len(j) <= 1
    return a, (j[0] if j else 0)


def law(y):
    """Exact arc lengths between all thresholds."""
    cuts = {0.0, 2 * PI}
    for n, c in ((1, 0.0),) + tuple((2, c) for c in C):
        for m in range(n):
            for sign in (-1, 1):
                cuts.add(((sign * R - y - c + 2 * PI * m) / n) % (2 * PI))
    cuts = sorted(cuts)
    out = {}
    for a, b in zip(cuts, cuts[1:]):
        if b - a > 1e-13:
            key = record((a + b) / 2, y)
            out[key] = out.get(key, 0.0) + (b - a) / (2 * PI)
    return out


def tv(p, q):
    return sum(abs(p.get(i, 0) - q.get(i, 0)) for i in set(p) | set(q)) / 2


best = 1.0
for i in range(13):
    K = KK - 0.03 + 0.06 * i / 12
    for n in range(1200):
        z = 2 * PI * n / 1200
        best = min(best, tv(law(z + K), law(z - K)))
g_f = float(g[0])
a0 = max(0.0, R - (KK - 0.03))
at = tv(law(a0 + KK - 0.03), law(a0 - KK + 0.03))
check("grid of 15600 mountings: no smaller value, and the value is attained",
      best > g_f - 1e-10 and abs(at - g_f) < 1e-12)
p, q = law(SS - 3 * R), law(-R)
check("at the collision the two joint laws agree", tv(p, q) < 1e-12)
check("the marginals do not depend on the mounting",
      all(abs(sum(v for (a, j), v in law(y).items() if (a if i == 0 else j == i)) - R / PI) < 1e-12
          for y in (0.0, 0.3, 1.7, 4.4) for i in range(5)))
finish()
