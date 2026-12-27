"""Check program for spectre-local-mark.md (standard library only).

Points of the plane are the integer combinations x0 + x1 e + x2 e^2 + x3 e^3 of
powers of e = exp(i pi/6), with e^4 = e^2 - 1. A pose (k, h, t) is the map
z -> e^k z + t (h = 1) or z -> e^k conj(z) + t (h = -1).
"""
from fractions import Fraction as F
from itertools import combinations, product

from exact_tools import add, check, cos_sin, div, finish, log, mul, pi, shrink, sqrt, sub

DIRS = (0, 10, 1, 3, 0, 2, 5, 7, 4, 6, 6, 8, 11, 9)


def plus(p, q):
    return tuple(a + b for a, b in zip(p, q))


def times(n, p):
    return tuple(n * a for a in p)


def turn(p, k):
    for _ in range(k % 12):
        a, b, c, d = p
        p = (-d, a, b + d, c)
    return p


UNIT = [turn((1, 0, 0, 0), k) for k in range(12)]


def conj(p):
    out = (0, 0, 0, 0)
    for j, c in enumerate(p):
        out = plus(out, times(c, UNIT[-j % 12]))
    return out


def act(f, z):
    k, h, t = f
    return plus(turn(z if h == 1 else conj(z), k), t)


def after(f, g):
    k, h, _ = f
    j, g1, t = g
    return (k + h * j) % 12, h * g1, act(f, t)


def real(p):
    # 2 Re = 2a + b sqrt3 + c, 2 Im = b + c sqrt3 + 2d, returned as (rational, sqrt 3) parts
    a, b, c, d = p
    return (2 * a + c, b), (b + 2 * d, c)


SQ3 = sqrt(F(3))


def value(pair):
    return add(pair[0], mul(pair[1], SQ3))


def norm2(p):
    (x, y) = real(p)
    x, y = value(x), value(y)
    return div(add(mul(x, x), mul(y, y)), 4)


V = [(0, 0, 0, 0)]
for d in DIRS:
    V.append(plus(V[-1], UNIT[d]))
check("the fourteen unit edges close up", V.pop(), (0, 0, 0, 0))
check("simple closed walk: the vertices are distinct", len(set(V)), 14)

# --- level-one placements of the section's card: eight slots, slot 2 vacant for Gamma ---
STEPS = ((60, 3, 1), (0, 2, 0), (60, 3, 1), (60, 3, 1), (0, 2, 0), (60, 3, 1), (-120, 3, 3))
quad = [V[i] for i in (3, 5, 7, 11)]
slots = [(0, 1, (0, 0, 0, 0))]
for deg, i, j in STEPS:
    k = (slots[-1][0] + deg // 30) % 12
    slots.append((k, 1, plus(act(slots[-1], quad[i]), times(-1, turn(quad[j], k)))))
mirror = (6, -1, (0, 0, 0, 0))          # z -> -conj z
slots = [after(mirror, s) for s in slots]
G = (1, 1, V[8])
first = slots[7]
second = after(first, G)
third = after(second, G)
B = set(slots) | {second}
A = B - {slots[2]}
check("sizes of the two templates (Gamma, Delta)", (len(A), len(B)), (8, 9))
print("      poses (slot, k, t) of z -> e^k conj(z) + t:")
for i, s in enumerate(slots):
    print("     ", i, s[0], s[2], "(absent in the Gamma template)" if i == 2 else "")
print("      second Mystic tile", second[0], second[2])
check("the third tile of the chain belongs to both templates, at slot", third in A and slots.index(third), 4)


def edges(P):
    return {p for p in P if after(p, G) in P}


def marks(P):
    return {f for f in P if (after(f, G) in P)
            and (after(f, G_INV) in P or after(after(f, G), G) in P)}


G_INV = (11, 1, times(-1, turn(V[8], 11)))
check("G_INV inverts G", after(G, G_INV), (0, 1, (0, 0, 0, 0)))
for name, P in (("Gamma", A), ("Delta", B)):
    check(f"{name}: steps of type G", edges(P) == {first, second})
    check(f"{name}: marked poses are the two Mystic tiles", marks(P) == {first, second})

counts = []
for left, right in product((A, B), repeat=2):
    cand = set()
    for f, g in product(left, right):
        # H g = f G, and the reverse contact f = H g G is covered by exchanging the blocks
        fg = after(f, G)
        for k in range(0, 12, 2):
            if (fg[0] - g[0] - k) % 12 == 0:
                cand.add((k, 1, plus(fg[2], times(-1, turn(g[2], k)))))
    shared = all(left & {after(H, g) for g in right} for H in cand)
    counts.append(len(cand))
    assert shared
check("relative placements with a cross-block step G, for the four ordered pairs", counts, [12, 13, 13, 14])
check("each of them makes the two blocks share a tile pose", True)

# --- displacement and centres ---
c14 = (0, 0, 0, 0)
for v in V:
    c14 = plus(c14, v)


def centre14(f):
    k, h, t = f
    return plus(turn(c14 if h == 1 else conj(c14), k), times(14, t))


disp = plus(centre14(third), times(-1, centre14(first)))
check("14 times the displacement from the first to the third centre", disp, (36, 40, -7, -27))
check("its length is below 5", norm2(disp)[1] < 25 * 196)
check("marks at the first and third tile", (first in marks(A), third in marks(A)), (True, False))

# the centre lies inside the flat tile: crossing number and distance from every edge
crossings, clear = 0, True
for i in range(14):
    p, q = (plus(times(14, V[(i + m) % 14]), times(-1, c14)) for m in (0, 1))
    px, py = (value(t) for t in real(p))
    qx, qy = (value(t) for t in real(q))
    assert py[0] * py[1] > 0 and qy[0] * qy[1] > 0
    cross = sub(mul(px, qy), mul(py, qx))          # sign tells on which side the origin lies
    assert cross[0] * cross[1] > 0
    if (py[0] > 0) != (qy[0] > 0):
        crossings += (cross[0] > 0) == (qy[0] > py[0])
    # squared distance of the origin from the segment is |cross|^2/|q-p|^2 or an endpoint norm
    dx, dy = sub(qx, px), sub(qy, py)
    s = sub(0, add(mul(px, dx), mul(py, dy)))
    L2 = add(mul(dx, dx), mul(dy, dy))
    if s[0] > 0 and s[1] < L2[0]:
        dist2 = div(mul(cross, cross), L2)
    else:
        assert s[1] < 0 or s[0] > L2[1]
        end = (px, py) if s[1] < 0 else (qx, qy)
        dist2 = add(mul(end[0], end[0]), mul(end[1], end[1]))
    clear &= dist2[0] > (F(1, 8) * 28) ** 2        # coordinates are scaled by 2*14
check("the centre is inside the flat tile (ray crossings)", crossings % 2, 1)
check("and farther than 1/8 from every edge", clear)

# --- the ledger modulo 7 and the 24 records ---
s, m, ledger = 1, 0, []
for _ in range(6):
    ledger.append((s + m) % 7)
    s, m = (7 * s + 6 * m) % 7, (s + m) % 7
check("(S, M) returns to (1, 0) modulo 7 after six steps", (s, m), (1, 0))
check("tile counts modulo 7", ledger, [1, 1, 0, 6, 6, 0])
rec = {}
for r, n, b in product((1, 2), range(6), (0, 1)):
    e = [ledger[(n + r * j) % 6] + 1 for j in range(4)] + [ledger[n] + b]
    rec[r, n, b] = tuple(x % 7 for x in e)


def orbit(e):
    return tuple((x - e[0]) % 7 for x in e)


check("four readings up to a common phase", len({orbit(e[:4]) for e in rec.values()}), 12)
check("five readings up to a common phase", len({orbit(e) for e in rec.values()}), 24)


def width(x, y):
    d = {(p - q) % 7 for p, q in zip(x, y)}
    return min(max((c - start) % 7 for c in d) for start in d)


check("smallest arc width between two records, in seventh turns",
      min(width(x, y) for x, y in combinations(rec.values(), 2)), 1)

# --- the prime 7 at T = 2^38 ---
T = 2 ** 38
l7 = log(7)
ratio = mul(div(mul(mul(2, pi()), 10 ** 6), mul(T, l7)),
            add(mul(7, mul(log(21 * T), log(21 * T))), div(log(2 * T), l7)))
check("relative error of the Landau main term is below 3/40", ratio[1] < F(3, 40))
sine = cos_sin(div(pi(), 14))[1]
check("(37/40) sin(pi/14) > 1/5", F(37, 40) * sine[0] > F(1, 5))
finish()
