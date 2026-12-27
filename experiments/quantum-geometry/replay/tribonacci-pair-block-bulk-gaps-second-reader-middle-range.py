#!/usr/bin/env python3
"""Second reader: the two bulk gaps on 1/5 <= rho <= 1/2, certified directly for the bulk operator along energy curves of the
reader's own.  Neither the older finite-chain certificate nor the window of Theorem 1 of tribonacci-pair-block-bulk-gaps.md
is used.

    G1: E(rho) = -0.0011 - 0.9775 rho - 0.3893 rho^2 - 0.2863 rho^3
    G2: E(rho) = -0.0079 - 0.8844 rho - 0.3331 rho^2 + 1.0404 rho^3

Links.  At rho = 1/5 the curves lie in the intervals of Theorem 2 of the older note tribonacci-pair-block-gaps.md,
which holds for 0 < rho <= 1/4 (G1) and 0 < rho <= 3/10 (G2).  At rho = 1/2 they lie in [E(x)-wx, E(x)+wx] of Theorem 3.
Ball arithmetic (python-flint); the cone search is that of tribonacci-pair-block-bulk-gaps-second-reader-cover.py."""
import importlib
import sys
import time
from fractions import Fraction as Q
from math import cos, pi, sin

from flint import arb

sys.dont_write_bytecode = True
V = importlib.import_module("tribonacci-pair-block-bulk-gaps-second-reader-cover")

CURVE = {"G1": ("-0.0011", "-0.9775", "-0.3893", "-0.2863"), "G2": ("-0.0079", "-0.8844", "-0.3331", "1.0404")}
ok = True


def note(c, t):
    global ok
    ok &= bool(c)
    print("[%s] %s" % ("ok" if c else "FAIL", t), flush=True)


def curve_energy(gap, kap, digits=9):
    c, s = V.frame(gap)
    p = [Q(t) for t in V.PCOEF[gap]]
    p[0] += kap * V.WID[gap]
    x = Q(1, 2)
    val = 2 * c + V.rat(x * sum(p[i] * x**i for i in range(4)))
    m = Q(int((val * 10**digits).mid().floor().unique_fmpz()), 10**digits)
    assert abs(val - V.rat(m)) < V.rat(Q(2, 10**digits))
    return m, val


def blocks_ball(E, lev):
    """level blocks at rho = 1/2, original coordinates, E a ball"""
    M = {}
    for a, t in (("A", Q(1, 4)), ("B", Q(1, 2)), ("C", Q(1))):
        T = V.rat(t)
        M[a] = (E / T, -1 / T, T, arb(0))
    mul = lambda P, S: (P[0] * S[0] + P[1] * S[2], P[0] * S[1] + P[1] * S[3], P[2] * S[0] + P[3] * S[2], P[2] * S[1] + P[3] * S[3])
    A, B, C = M["A"], M["B"], M["C"]
    for _ in range(lev):
        A, B, C = mul(B, A), mul(C, A), A
    return A, B, C


def cone_candidates(M):
    s = [V.contracted(m) for m in M]
    base = s[0]
    d = [((t - base + pi / 2) % pi) - pi / 2 for t in s]
    lo, hi = base + min(d), base + max(d)
    for pad in V.PADS:
        a, b = hi + pad, lo + pi - pad
        v = (Q(round(cos(a) * 1000), 1000), Q(round(sin(a) * 1000), 1000))
        w = (Q(round(cos(b) * 1000), 1000), Q(round(sin(b) * 1000), 1000))
        if v[0] * w[1] - v[1] * w[0] > 0 and v[0] != 0 and w[0] != 0:
            yield v, w


def signs(M, v, w):
    V_, W_ = [V.rat(t) for t in v], [V.rat(t) for t in w]
    det = lambda p, r: p[0] * r[1] - p[1] * r[0]
    ap = lambda z: (M[0] * z[0] + M[1] * z[1], M[2] * z[0] + M[3] * z[1])
    q = [det(ap(V_), W_), det(V_, ap(V_)), det(ap(W_), W_), det(V_, ap(W_))]
    return all(t > 0 for t in q) or all(t < 0 for t in q)


def point_cone(E):
    for lev in range(4, 9):
        M = blocks_ball(E, lev)
        for v, w in cone_candidates(M):
            if all(signs(m, v, w) for m in M):
                return lev, v, w
    return None


def exact_cone(E, lev, v, w):
    t = {"A": Q(1, 4), "B": Q(1, 2), "C": Q(1)}
    for X in "ABC":
        M = (Q(1), Q(0), Q(0), Q(1))
        for ch in V.sub(X, lev):
            T = t[ch]
            M = ((E * M[0] - M[2]) / T, (E * M[1] - M[3]) / T, T * M[0], T * M[1])
        det = lambda p, r: p[0] * r[1] - p[1] * r[0]
        ap = lambda z: (M[0] * z[0] + M[1] * z[1], M[2] * z[0] + M[3] * z[1])
        q = [det(ap(v), w), det(v, ap(v)), det(ap(w), w), det(v, ap(w))]
        if not (all(z > 0 for z in q) or all(z < 0 for z in q)):
            return False
        assert M[0] * M[3] - M[1] * M[2] == 1
    return True


def val(gap, rho):
    return sum(Q(a) * rho**i for i, a in enumerate(CURVE[gap]))


def in_x(gap):
    """coefficients of E as a polynomial in x = 1 - rho"""
    a = [Q(t) for t in CURVE[gap]]
    out = [Q(0)] * 4
    from math import comb
    for i, t in enumerate(a):
        for j in range(i + 1):
            out[j] += t * comb(i, j) * (-1) ** j
    return out


def main():
    for gap in ("G1", "G2"):
        r = Q(1, 5)
        lo, hi = ((-r - r**2 / 2 + r**4, -r - Q(8, 5) * r**3) if gap == "G1" else (-r + Q(3, 2) * r**4, -r + r**2 / 2 - Q(11, 10) * r**3))
        note(lo < val(gap, r) < hi, "%s: at rho = 1/5 the curve value %s lies in the hand-derived interval [%s, %s]" % (gap, float(val(gap, r)), float(lo), float(hi)))
        e = {k: curve_energy(gap, k)[0] for k in (-1, 1)}
        h = Q(1, 2)
        note(e[-1] + Q(1, 10**8) < val(gap, h) < e[1] - Q(1, 10**8), "%s: at rho = 1/2 the curve value %s lies in the window (%s, %s) of Theorem 3" % (gap, float(val(gap, h)), float(e[-1]), float(e[1])))
        c, s = V.rat(Q(-1, 4)), (1 - V.rat(Q(1, 16))).sqrt()
        t0 = time.time()
        V.PANEL_R = 24
        tot, used, bad = V.cover([V.rat(t) for t in in_x(gap)], c, s, Q(1, 2), Q(4, 5), minlevel=2, xi=(0, 200), depth=9)
        note(not bad, "%s: every rho in [1/5, 1/2] has a common cone on the curve: %d subintervals, levels %s; %.0f s %s" % (
            gap, tot, dict(sorted(used.items())), time.time() - t0, bad[:2]))
        want = tuple(sum(q * z[i] for q, z in zip(V.LAB[gap], (V.zb_pow(-1), V.zb_pow(-2), V.zb_pow(-3)))) for i in range(3))
        got = point_cone(V.rat(val(gap, h)))
        lab = V.label_at(h, val(gap, h), got[0], got[1:])
        note(exact_cone(val(gap, h), *got) and lab[1] == want, "%s: label at rho = 1/2 on the curve from half turns %s: %s = nu" % (gap, lab[0], lab[1]))
    print("RESULT:", "as expected" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
