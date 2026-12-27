"""Recovering an erased first blueprint frame from the rest of the direction.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/klein64-path-sampling-notes/erased-first-frame.py

Part 1 uses planar area with exact rationals. Part 2 uses spherical area with
Arb balls: no tail, one tail frame, and the full tail by refinement. Part 3
checks the three squares that give the strict gap of an eight-level register.
Gate words and child order follow replay/blueprint-eight-state-recovery.py.
"""

import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parent / "replay" / "blueprint-eight-state-recovery.py"))
children, frame, gram, mass = (base[k] for k in ("children", "frame", "gram", "mass"))
no_larger_form, density_classes = base["no_larger_form"], base["density_classes"]
dot, cross = base["dot"], base["cross"]
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
CHECKS = 0
COUNTS = {"settled": 0, "truncated": 0}


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def det(cols):
    a, b, c = cols
    return dot(a, cross(b, c))


def planar_mass(cols):
    """Normalized planar area of the projected triangle with these columns."""
    total = 1
    for v in cols:
        total *= sum(v)
    return Fraction(abs(det(cols)), total)


def apply(cols, tail):
    """Columns of W V, where V is given by its columns in root coordinates."""
    return tuple(tuple(sum(cols[j][i] * v[j] for j in range(3)) for i in range(3))
                 for v in tail)


def part1(frames):
    h = {g: tuple(sum(frames[g][j][i] for i in range(3)) for j in range(3)) for g in range(64)}
    d = {g: abs(det(frames[g])) for g in range(64)}
    check("planar masses of the 64 first frames sum to 1",
          sum(planar_mass(frames[g]) for g in range(64)) == 1)
    # h/d^(1/3) is dominated if another vector is coordinatewise no larger;
    # compare cubes to stay with integers.
    def no_larger(o, g):
        return all(h[o][i] ** 3 * d[g] <= h[g][i] ** 3 * d[o] for i in range(3))

    def dominated(g):
        # Equal vectors are kept once, under the smallest label.
        return any(o != g and no_larger(o, g) and (o < g or not no_larger(g, o))
                   for o in range(64))
    minimal = sorted(g for g in range(64) if not dominated(g))
    check("the gates with the same vectors as 16, 20, 21 are 32, 48 / 36, 52 / 37, 53",
          [sorted(o for o in range(64) if o != g and no_larger(o, g) and no_larger(g, o))
           for g in (16, 20, 21)] == [[32, 48], [36, 52], [37, 53]])
    check("undominated gates are 16, 20, 21 with (h, d) as in the note",
          minimal == [16, 20, 21] and (h[21], d[21]) == ((1, 4, 4), 1)
          and (h[20], d[20]) == ((4, 6, 4), 2) and (h[16], d[16]) == ((7, 7, 6), 4))
    # (h16.y)/4^(1/3) >= average of (h21.y)/1 and (h20.y)/2^(1/3) coordinatewise.
    a = arb(2) ** (arb(1) / 3)
    check("gate 16 vector exceeds the average of the other two coordinatewise",
          all(h[16][i] / a ** 2 > (h[21][i] + h[20][i] / a) / 2 for i in range(3)))
    check("largest first-frame mass with no tail is 1/16 (gate 21)",
          max(planar_mass(frames[g]) for g in range(64)) == Fraction(1, 16)
          == planar_mass(frames[21]))
    one = sum(max(planar_mass(apply(frames[g], tail)) for g in range(64))
              for tail in (frame(ROOT, t) for t in range(64)))
    check("one tail frame gives exactly 552229/8736000", one == Fraction(552229, 8736000))
    x0, b0 = 4 * (a - 1) / (3 * a), 2 * (a - 1)
    gain = x0 * b0 * (arb(2) / (16 * (4 + 2 * b0)) - arb(1) / (16 * (4 - 3 * x0)))
    check("gain of the small triangle equals (cbrt2 - 1)^3 / 24",
          (gain - (a - 1) ** 3 / 24).contains(0) and abs(gain - (a - 1) ** 3 / 24) < arb(10) ** -40)
    return x0, b0


def top_one(cells, depth, limit):
    cubes = [tuple(x ** 3 for x in gram(c)) for c, _ in cells]
    det2 = [dd * dd for _, dd in cells]
    keep = []
    for i in range(len(cells)):
        beaten = False
        for j in range(len(cells)):
            if i != j and no_larger_form(cubes[j], cubes[i], det2[j], det2[i]):
                # j has density at least as large everywhere on the cell; keep
                # the smaller index among exact equals so one survives.
                if j < i or not no_larger_form(cubes[i], cubes[j], det2[i], det2[j]):
                    beaten = True
                    break
        if not beaten:
            keep.append(i)
    if len(keep) == 1:
        COUNTS["settled"] += 1
        value = mass(cells[keep[0]][0])
        return value, value
    if depth == limit:
        COUNTS["truncated"] += 1
        lower = arb(0)
        upper = arb(0)
        for i in keep:
            lower = lower.max(mass(cells[i][0]))
            g = arb(min(gram(cells[i][0])))
            upper = upper.max(cells[i][1] * 2 ** depth / (arb.pi() * g * g.sqrt()))
        return lower, arb(upper.upper())
    parts = [children(cells[i][0], integration_mesh=True) for i in keep]
    lower = upper = arb(0)
    for k in range(4):
        lo, hi = top_one([(p[k], cells[i][1]) for p, i in zip(parts, keep)], depth + 1, limit)
        lower += lo
        upper += hi
    return lower, upper


def part2(frames):
    zero = max(mass(frames[g]) for g in range(64))
    tails = [frame(ROOT, t) for t in range(64)]
    one = sum(max(mass(apply(frames[g], tail)) for g in range(64)) for tail in tails)
    check("spherical optimum without tail is about 0.03367558",
          abs(zero - arb("0.03367558")) < arb("5e-9"))
    check("spherical optimum with one tail frame is about 0.03963879",
          abs(one - arb("0.03963879")) < arb("5e-9"))
    classes = density_classes()
    check("22 density classes", len(classes) == 22)
    lower, upper = top_one([(c, dd) for c, dd, _ in classes], 0, 13)
    print(f"     full tail: [{lower.lower().str(12, radius=False)}, "
          f"{upper.upper().str(12, radius=False)}], "
          f"settled {COUNTS['settled']}, truncated {COUNTS['truncated']}")
    check("full-tail spherical optimum lies in (0.0396820572, 0.0396820588)",
          arb("0.0396820572") < lower and upper < arb("0.0396820588"))


def square(center, half):
    c1, c2 = center[0] / sum(center), center[1] / sum(center)
    return [(c1 + s * half, c2 + t * half, 1 - c1 - c2 - (s + t) * half)
            for s in (-1, 1) for t in (-1, 1)]


def part3(frames):
    A, B, C = {1, 2, 3}, {5, 9, 13}, {16, 32, 48}
    rows = [((1, 3, 1), Fraction(1, 10**3), {0} | A | B, arb("5.61e-4")),
            ((1, 16, 1), Fraction(1, 10**4), {0} | B | C, arb("1.24e-5")),
            ((1, 32, 1), Fraction(1, 10**5), {0} | A | C, arb("2.89e-7"))]
    ten = {0} | A | B | C
    check("every pair of the ten gates lies in one of the three top-seven sets",
          all(any({i, j} <= top for _, _, top, _ in rows) for i, j in combinations(ten, 2)))
    products = []
    for center, half, top, claimed in rows:
        verts = square([Fraction(x) for x in center], half)
        low, high = {}, {}
        for g in range(64):
            images = [tuple(sum(frames[g][j][i] * v[j] for j in range(3)) for i in range(3))
                      for v in verts]
            inner = [dot(u, w) for u, w in combinations(images, 2)] + [dot(u, u) for u in images]
            dd = abs(det(frames[g]))
            lo_n, hi_n = min(inner), max(inner)
            low[g] = dd / (arb.pi() * (arb(hi_n.numerator) / hi_n.denominator) ** arb(1.5))
            high[g] = dd / (arb.pi() * (arb(lo_n.numerator) / lo_n.denominator) ** arb(1.5))
        gap = min(low[g] for g in top) - max(high[g] for g in range(64) if g not in top)
        check(f"square at {center}: top seven {sorted(top)}, gap > {claimed.str(3, radius=False)}",
              gap > claimed)
        products.append(8 * (arb(half.numerator) / half.denominator) ** 2 * gap)
    loss = min(products) * (1 - (arb(35) / 36).sqrt())
    check("Gram bound: 100/8 - 10 = 2.5 over 45 pairs gives overlap >= 1/36",
          (Fraction(100, 8) - 10) / 2 / 45 == Fraction(1, 36))
    check("total loss exceeds 3e-18", loss > arb("3e-18"))


ctx.prec = 160
FRAMES = [frame(ROOT, g) for g in range(64)]
part1(FRAMES)
part2(FRAMES)
part3(FRAMES)
print(f"PASS {CHECKS} checks")
