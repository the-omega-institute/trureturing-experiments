"""Check program for chair-seven-lap-overlap.md (standard library only, exact rationals)."""
from fractions import Fraction as F
from itertools import product

from exact_tools import check, finish


def times(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def clip(poly, box):
    """Clip a convex polygon by the rectangle (x0, x1, y0, y1)."""
    for axis, bound, side in ((0, box[0], 1), (0, box[1], -1), (1, box[2], 1), (1, box[3], -1)):
        out = []
        for p, q in zip(poly, poly[1:] + poly[:1]):
            u, v = side * (p[axis] - bound), side * (q[axis] - bound)
            if u >= 0:
                out.append(p)
            if u * v < 0:
                t = u / (u - v)
                out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
        poly = out
        if not poly:
            break
    return poly


def area(poly):
    return abs(sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(poly, poly[1:] + poly[:1]))) / 2 if poly else F(0)


# cells by lower corner: the box is [-2,2]^3, its missing octant V = [0,2]^3
BOX = set(product(range(-2, 2), repeat=3))
V = {c for c in BOX if min(c) >= 0}
C = {c for c in product((-1, 0), repeat=3) if c != (0, 0, 0)}
U = BOX - V - C
check("cells of C, U, V", (len(C), len(U), len(V)), (7, 49, 8))


def quarter(cells):
    # (x, y, z) -> (x, -z, y); a cell [z, z+1] becomes [-z-1, -z]
    return {(x, -z - 1, y) for x, y, z in cells}


def chair(c):
    """The outer chair that owns a cell: its octant of the box."""
    return tuple(v >= 0 for v in c)


def panels(cells):
    found = [n for c in cells for i in range(3) for s in (-1, 1)
             for n in [tuple(v + s * (i == j) for j, v in enumerate(c))] if n in U]
    return len(found), len({chair(n) for n in found})


pose, table = set(C), []
for _ in range(4):
    table.append((len(pose & U), len(pose & V), *panels(pose)))
    pose = quarter(pose)
check("(J, L, shared panels, neighbours) at 0, 90, 180, 270 degrees", table,
      [(0, 0, 21, 7), (0, 1, 18, 6), (0, 1, 18, 6), (0, 1, 18, 6)])

one, two = (745, 144), (756, 65)
norm = 575761
rel = times(two, (one[0], -one[1]))
check("both spins have squared norm 575761", [a * a + b * b for a, b in (one, two)], [norm, norm])
rel = F(rel[0], norm), F(rel[1], norm)
check("relative spin", rel, (F(180, 181), F(-19, 181)))
z = (F(1), F(0))
for _ in range(14):
    z = times(z, rel)
b, a = z[0], -z[1]
check("14 half-angle factors give b - ia with a > b > 0", a > b > 0 and a * a + b * b == 1)
check("floor(gamma/2) = 7 on (14.134725139, 14.134725145)",
      {F(x).__floor__() // 2 for x in ("14.134725139", "14.134725145")}, {7})


def rot(p):
    return b * p[0] + a * p[1], -a * p[0] + b * p[1]


def cell_area(c, box):
    y, z = c
    return area(clip([rot((F(u), F(v))) for u, v in ((y, z), (y + 1, z), (y + 1, z + 1), (y, z + 1))], box))


J = L = F(0)
for x, y, z0 in C:
    for tx, ty, tz in U | V:
        if tx == x:
            piece = cell_area((y, z0), (ty, ty + 1, tz, tz + 1))
            if (tx, ty, tz) in U:
                J += piece
            else:
                L += piece
t = (a + b - 1) / (a + b + 1)
check("J from clipping cell by cell equals 6t + b^3/(2a(1+a)^2)", J == 6 * t + b ** 3 / (2 * a * (1 + a) ** 2))
check("L from clipping cell by cell equals 1 - b/(2a)", L == 1 - b / (2 * a))
print(f"      J = {float(J):.10f}, L = {float(L):.10f}")
check("0.268002 < J < 0.268003", F("0.268002") < J < F("0.268003"))
check("0.950604 < L < 0.950605", F("0.950604") < L < F("0.950605"))
check("J < 1/3 = 2 eps and L > 1/2 = 2 eta", J < F(1, 3) and L > F(1, 2))
finish()
