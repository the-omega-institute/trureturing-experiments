"""Check program for chair-yaw-moments.md (standard library only)."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from exact_tools import atan, check, div, finish, mul, pi

B = list(product((0, 1), repeat=3))
SLOTS = [c for c in B if c != (1, 1, 1)]

# --- the seated assembly in unit cells ---
centre = {tuple(1 + x for x in c) for c in SLOTS}
outer = []
for o in SLOTS:
    outer.append({tuple(2 * i + j for i, j in zip(o, c)) for c in B} - {tuple(1 + i for i in o)})
count = Counter(c for piece in [centre, *outer] for c in piece)
check("eight chairs cover the doubled chair once",
      count == Counter(c for c in product(range(4), repeat=3) if min(c) < 2))
panels = [sum(sum(abs(x - y) for x, y in zip(a, b)) == 1 for a in centre for b in p) for p in outer]
check("unit contact panels between the central chair and the outer chairs", (panels, sum(panels)), ([3] * 7, 21))

# --- polynomials in x, y, z with coefficients p + q omega, omega^2 = -1 - omega ---


def cm(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0] - a[1] * b[1]


def pm(p, q):
    out = {}
    for (m, a), (n, b) in product(p.items(), q.items()):
        k = tuple(i + j for i, j in zip(m, n))
        c = cm(a, b)
        o = out.get(k, (F(0), F(0)))
        out[k] = o[0] + c[0], o[1] + c[1]
    return out


X, Y, Z, ONE = (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)
one, om, om2 = (F(1), F(0)), (F(0), F(1)), (F(-1), F(-1))
w = {X: one, Y: om, Z: om2}
wbar = {X: one, Y: om2, Z: om}
t = {X: one, Y: one, Z: one, ONE: (F(-39, 14), F(0))}


def cube_integral(p, low, high):
    r = [F(0), F(0)]
    for m, c in p.items():
        v = F(1)
        for e in m:
            v *= (F(high) ** (e + 1) - F(low) ** (e + 1)) / (e + 1)
        r[0] += c[0] * v
        r[1] += c[1] * v
    return r


def moment(a, b, c):
    p = {ONE: one}
    for factor, e in ((t, a), (w, b), (wbar, c)):
        for _ in range(e):
            p = pm(p, factor)
    big, small = cube_integral(p, 0, 2), cube_integral(p, 1, 2)
    return (big[0] - small[0]) / 7, (big[1] - small[1]) / 7


check("centroid: mean of t and of w", (moment(1, 0, 0), moment(0, 1, 0)), ((0, 0), (0, 0)))
low = [(a, b, c) for a, b, c in product(range(4), repeat=3) if a + b + c <= 3 and b != c]
check(f"all {len(low)} moments of degree at most 3 that depend on the angle vanish",
      all(moment(*m) == (0, 0) for m in low))
flat = [(0, b, c) for b, c in product(range(6), repeat=2) if b + c <= 5 and b != c]
check(f"all {len(flat)} projected moments of degree at most 5 that depend on the angle vanish",
      all(moment(*m) == (0, 0) for m in flat))
check("E[t w^3]", moment(1, 3, 0), (F(-127, 280), 0))
check("E[w^6]", moment(0, 6, 0), (F(73, 84), 0))


# --- the turn by 60 degrees ---
def turn60(p):
    s = F(sum(p), 3)
    x, y, z = p
    # Rodrigues: axial part + cos * transverse part + sin/sqrt3 * (1,1,1) x p, with cos = sin/sqrt3 = 1/2
    return tuple(s + (a - s) / 2 + c / 2 for a, c in zip(p, (z - y, x - z, y - x)))


check("three steps of 60 degrees send p to its mirror point on the other side of the axis",
      turn60(turn60(turn60((F(1), F(0), F(0))))) == (F(-1, 3), F(2, 3), F(2, 3)))
check("every turned face normal has three non-zero components",
      all(all(turn60(e)) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))))
p = (F(-3, 4), F(-3, 4), F(3, 4))
q = tuple(2 + x for x in turn60(p))
check("an interior point of the central chair moves to", q, (F(9, 4), F(3, 4), F(9, 4)))
check("which is interior to an outer chair", any(all(c < x < c + 1 for c, x in zip(cell, q))
                                                for piece in outer for cell in piece))

# --- the relative angle of the two routes ---
n = 745 ** 2 + 144 ** 2
check("both spin numerators have the squared norm", (n, 756 ** 2 + 65 ** 2), (575761, 575761))
rel = (F(745 * 756 + 144 * 65, n), F(144 * 756 - 745 * 65, n))
check("relative spin", rel, (F(180, 181), F(19, 181)))
delta = mul(2, atan(F(19, 180)))
check("6 delta < pi", 6 * delta[1] < pi()[0])
for k in (3, 6):
    lim = div(mul(k, delta), pi())
    print(f"      limit {k} delta/pi = {float(lim[0]):.10f}")
finish()
