#!/usr/bin/env python3
"""Second check of part 1 of tribonacci-pair-block-bulk-gaps-curve-certificate.py (x = 1 - rho), by a different method.

The curve certificate multiplies block matrices in ball arithmetic and uses Taylor bounds along three curves.  This
program follows whole arcs bond by bond in integer arithmetic (cross_bond of tribonacci-pair-block-bulk-gaps-window-certificate.py)
and treats two-dimensional windows: for every x in the given range, by default [0.001, 0.53], and EVERY energy with

    |E - (c + x p(x))| <= w x,

one common arc K satisfies M(sigma^n(X)) K inside int K for X = A, B, C.  Here p and w are those of the curve
certificate and c is a decimal within 10^-30 of 2 cos(pi (1 - nu)).  Floating-point numbers only propose arcs.

Standard library only (mpmath only to confirm the two decimals c).  Usage: no argument, or G1 or G2, followed if
wanted by the two ends of the range of x, for example: G1 1/50000 1/1000.  The running time grows like 1/x.
Last line 'RESULT: as stated' or 'RESULT: FAILED'.
"""
import importlib
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from math import atan2, cos, degrees, pi, radians, sin, sqrt, tan

sys.dont_write_bytecode = True
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
arcs = importlib.import_module("tribonacci-pair-block-bulk-gaps-window-certificate")

LOW, TOP, STEP = F(1, 1000), F(53, 100), F(1, 200)     # first boxes have relative width STEP
GAPS = {"G1": ((-1, 2, 1), "-1.58714115699870483192476752601793", ("2.195", "-0.628", "0.804", "-1.220"), "0.01", 2.0),
        "G2": ((1, -1, 1), "-0.56519146172883641958584059013900", ("0.7816", "-1.623", "0.283", "2.248"), "0.02", 0.7)}
OPENING = (45, 30, 20, 12, 6, 3, 1.5)


def energies(c, p, w, xa, xb):
    """Rational E1 <= c + x p(x) - w x and E2 >= c + x p(x) + w x for all x in [xa, xb]: second-order mean value
    form of g(x) = x p(x), with |g''| <= 2|p1| + 6|p2| X + 12|p3| X^2 for 0 <= x <= X."""
    x, r = (xa + xb) / 2, (xb - xa) / 2
    g = sum(a * x ** (i + 1) for i, a in enumerate(p))
    g1 = sum(a * (i + 1) * x ** i for i, a in enumerate(p))
    g2 = 2 * abs(p[1]) + 6 * abs(p[2]) * xb + 12 * abs(p[3]) * xb * xb
    spread = r * (abs(g1) + r * g2) + w * xb
    return c + g - spread, c + g + spread


@lru_cache(maxsize=None)
def word(u, n):
    return arcs.sigma(u, n)


def proposals(label, x, e, start):
    """(level, opening, arc): arcs around the complement of the direction contracted by sigma^n(A), in floating point."""
    beta = 1.8392867552141612
    nu = label[0] / beta + label[1] / beta ** 2 + label[2] / beta ** 3
    c0, s0 = cos(pi * (1 - nu)), sin(pi * (1 - nu))

    def bond(k):
        t = (1 - x) ** k
        return ((e - c0) / t, -s0 / t, (t - c0 * (e - c0) / t) / s0, c0 / t)

    mul = lambda P, Q: (P[0] * Q[0] + P[1] * Q[2], P[0] * Q[1] + P[1] * Q[3], P[2] * Q[0] + P[3] * Q[2], P[2] * Q[1] + P[3] * Q[3])
    m = {"A": bond(2), "B": bond(1), "C": bond(0)}
    size, n = {"A": 1, "B": 1, "C": 1}, 0
    while x * size["A"] <= start * 64 and n < 24:
        if x * size["A"] > start:
            a, b, c, d = m["A"]
            tr = a + d
            if abs(tr) > 2.05:
                small = 2 / (tr + (1 if tr > 0 else -1) * sqrt(tr * tr - 4))
                r = max(((a - small, b), (c, d - small)), key=lambda t: abs(t[0]) + abs(t[1]))
                s = degrees(atan2(-r[0], r[1]))
            else:
                s = degrees(atan2(2 * (a * b + c * d), a * a + c * c - b * b - d * d) / 2) + 90
            for opening in OPENING:
                ends = [c0 + s0 * tan(radians(s + t)) for t in (opening, -opening)]
                arc = tuple(round(z * 10 ** 6) * (arcs.S // 10 ** 6) for z in ends)
                if arc[0] != arc[1]:
                    yield n, opening, arc
        m = {"A": mul(m["B"], m["A"]), "B": mul(m["C"], m["A"]), "C": m["A"]}
        size, n = {"A": size["A"] + size["B"], "B": size["A"] + size["C"], "C": size["A"]}, n + 1


def one_arc(arc, n, box):
    """M(sigma^n(X)) K in int K for X = A, B, C and every point of the box."""
    try:
        return all(arcs.strictly_inside(arcs.push(arc, word(u, n), box), arc) for u in "CBA")
    except arcs.Full:
        return False


def cover(gap, low, top, depth=10):
    label, c, p, w, start = GAPS[gap]
    c, p, w = F(c), [F(t) for t in p], F(w)
    a, stack = low, []
    while a < top:
        b = min(top, F(int(a * (1 + STEP) * 10 ** 12), 10 ** 12))
        stack.append((a, b, 0))
        a = b
    boxes, levels, last = 0, set(), None
    while stack:
        xa, xb, k = stack.pop()
        e1, e2 = energies(c, p, w, xa, xb)
        box = arcs.make_box(1 - xb, 1 - xa, e1, e2)
        tries = list(proposals(label, float(xa + xb) / 2, float(e1 + e2) / 2, start))
        tries.sort(key=lambda t: t[:2] != last)                        # the previous choice first
        hit = next((t for t in tries if one_arc(t[2], t[0], box)), None)
        if hit:
            boxes, last = boxes + 1, hit[:2]
            levels.add(hit[0])
        elif k == depth:
            return False, f"x in [{float(xa):.6f}, {float(xb):.6f}]"
        else:
            m = (xa + xb) / 2
            stack += [(xa, m, k + 1), (m, xb, k + 1)]
    return True, (boxes, min(levels), max(levels))


def main():
    from mpmath import mp, mpf, cos as mcos, pi as mpi, findroot
    mp.dps = 60
    beta, t0, failed = findroot(lambda z: z ** 3 - z ** 2 - z - 1, mpf("1.8392867552141612")), time.time(), 0
    names = [t for t in sys.argv[1:] if t in GAPS] or list(GAPS)
    ends = [F(t) for t in sys.argv[1:] if t not in GAPS]
    low, top = ends if len(ends) == 2 else (LOW, TOP)
    for name in names:
        label, c, _, w, _ = GAPS[name]
        nu = label[0] / beta + label[1] / beta ** 2 + label[2] / beta ** 3
        good = abs(mpf(c) - 2 * mcos(mpi * (1 - nu))) < mpf(10) ** -30
        ok, what = cover(name, low, top)
        failed += not (good and ok)
        print(f"[{'ok' if good and ok else 'FAIL'}] {name}: every x in [{low}, {top}] and every E with |E - (c + x p(x))| <= "
              f"{w} x: one common arc; boxes, smallest and largest level: {what}; {time.time() - t0:.0f} s", flush=True)
    print("RESULT: FAILED" if failed else "RESULT: as stated")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
