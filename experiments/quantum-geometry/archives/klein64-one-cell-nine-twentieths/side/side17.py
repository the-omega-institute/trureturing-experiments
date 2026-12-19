"""r17: exact-rational checks of the side conditions in PROOF sections 2, 3, 6-8 and of L_Q at the segment ends.
Only Fractions and integer square roots are used; every statement printed as OK is an exact inequality.
r(c) = 4 + L_Q(c) is the larger root of A t^2 - B t - 9 c^2 = 0, A = 12 - 21 c^2, B = 48 - 30 c^2 (A > 0)."""
from fractions import Fraction as F
from math import isqrt
import sys

D1 = dict(k=F(14241, 625), knots=[(F(0), F(3741, 4000)), (F(1, 10), F(97189, 100000)), (F(1, 5), F(47129, 50000)),
                                  (F(3, 10), F(10977, 10000)), (F(2, 5), F(93213, 100000)), (F(23, 50), F(89923, 100000)),
                                  (F(3, 5), F(53869, 50000))], seg=(F(21, 50), F(11, 25)))
D2 = dict(k=F(200259, 10000), knots=[(F(0), F(23209, 25000)), (F(1, 10), F(51639, 50000)), (F(1, 5), F(48239, 50000)),
                                     (F(3, 10), F(44499, 50000)), (F(2, 5), F(86893, 100000)), (F(23, 50), F(85787, 100000)),
                                     (F(3, 5), F(102643, 100000))], seg=(F(11, 25), F(9, 20)))
G = F(513, 512)
ELL = F(4)
fails = 0


def ok(cond, msg):
    global fails
    print(("OK   " if cond else "FAIL ") + msg)
    if not cond:
        fails += 1


def AB(c):
    return 12 - 21 * c * c, 48 - 30 * c * c


def r_ge(t, c):
    """exact test t >= r(c)"""
    A, B = AB(c)
    return A * t * t - B * t - 9 * c * c >= 0 and 2 * A * t >= B


def r_le(t, c):
    """exact test t <= r(c)"""
    A, B = AB(c)
    return A * t * t - B * t - 9 * c * c <= 0 or 2 * A * t < B


def r_bracket(c, digits=12):
    """rational lo, hi with lo <= r(c) <= hi, width 10^-digits"""
    lo, hi = F(4), F(100)
    assert r_le(lo, c) and r_ge(hi, c)
    while hi - lo > F(1, 10 ** digits):
        mid = (lo + hi) / 2
        if r_ge(mid, c):
            hi = mid
        else:
            lo = mid
    return lo, hi


def bval(knots, x):
    if x >= knots[-1][0]:
        return knots[-1][1]
    for (x0, v0), (x1, v1) in zip(knots, knots[1:]):
        if x0 <= x <= x1:
            return v0 + (v1 - v0) * (x - x0) / (x1 - x0)
    raise ValueError


def bmin(knots, a, b):
    pts = [a, b] + [x for x, _ in knots if a < x < b]
    return min(bval(knots, p) for p in pts)


def sqrt_hi(q, den=10 ** 12):
    """rational >= sqrt(q) (q >= 0 rational)"""
    n = isqrt(q.numerator * den * den // q.denominator) + 1
    s = F(n, den)
    while s * s < q:
        s += F(1, den)
    return s


print("== section 2: design tables ==")
for name, d in (("d1", D1), ("d2", D2)):
    vals = [v for _, v in d["knots"]]
    xs = [x for x, _ in d["knots"]]
    ok(xs[0] == 0 and all(a < b for a, b in zip(xs, xs[1:])), f"{name}: knots start at 0 and increase")
    ok(min(vals) > F(1, 2), f"{name}: min knot value {float(min(vals))} > 1/2 (b is piecewise linear, so b >= min knot value)")
    print(f"     {name}: min b = {min(vals)} = {float(min(vals))}, max b = {max(vals)} = {float(max(vals))}")
bmin_all = min(min(v for _, v in d["knots"]) for d in (D1, D2))
bmax_all = max(max(v for _, v in d["knots"]) for d in (D1, D2))
ok(bmin_all == F(85787, 100000), "both designs: b >= 0.85787 (the value quoted in PROOF section 2)")
ok(bmax_all == F(10977, 10000), "both designs: b <= b_max = 1.0977 (the value quoted in PROOF section 2)")

print("== section 3: premises on the whole range [21/50, 9/20] ==")
cmax = F(9, 20)
ok(12 - 21 * cmax ** 2 > 0, f"12 - 21 c^2 = {12 - 21 * cmax ** 2} = {float(12 - 21 * cmax ** 2)} > 0 at c = 9/20 (decreasing in c)")
ok(48 - 138 * cmax ** 2 > 0, f"48 - 138 c^2 = {48 - 138 * cmax ** 2} = {float(48 - 138 * cmax ** 2)} > 0 at c = 9/20")
ok(cmax ** 2 < F(4, 7), "c^2 < 4/7 at c = 9/20")
ok(ELL ** 2 >= 12, "l^2 = 16 >= 12")
ok(G > 1, "g = 513/512 > 1")
# monotonicity of r(c): implicit differentiation of A r^2 - B r - 9c^2 = 0 gives
#   r' = 6 c (7 r - 3)(r - 1) / (2 A r - B),  2 A r - B = sqrt(B^2 + 36 c^2 A) > 0,
# so r' > 0 whenever r > 1; r >= 4 + 0 > 1 because r(c) > 4 (checked at the ends below, and r > 4 iff A*16 - 4B - 9c^2 < 0).
for c in (F(21, 50), F(11, 25), F(9, 20)):
    A, B = AB(c)
    ok(A * 16 - B * 4 - 9 * c * c < 0, f"r({c}) > 4, i.e. L_Q > 0")
print("     L_Q is increasing on (0, sqrt(4/7)): r' = 6c(7r-3)(r-1)/(2Ar-B) with 2Ar-B = sqrt(B^2+36c^2 A) > 0 and r > 4.")
for c in (F(21, 50), F(11, 25), F(9, 20)):
    lo, hi = r_bracket(c)
    print(f"     L_Q({c}) in [{float(lo - 4):.12f}, {float(hi - 4):.12f}]")
lo, hi = r_bracket(F(21, 50)); ok(abs(float(lo - 4) - 1.18518) < 1e-5, "L_Q(21/50) ~ 1.18518")
lo, hi = r_bracket(F(11, 25)); ok(abs(float(lo - 4) - 1.3585) < 1e-4, "L_Q(11/25) ~ 1.3585")
lo, hi = r_bracket(F(9, 20)); ok(abs(float(lo - 4) - 1.45455) < 1e-5, "L_Q(9/20) ~ 1.45455")
# exact: L_Q(9/20) = 16/11 ?
c = F(9, 20); A, B = AB(c); t = 4 + F(16, 11)
print(f"     check: A t^2 - B t - 9c^2 at t = 4 + 16/11 equals {A * t * t - B * t - 9 * c * c}")

print("== section 2: reach bound x <= c sqrt(1 + L_Q/4) < 3/5 on the whole range ==")
# x^2 <= c^2 w <= c^2 r(c)/4; need c^2 r/4 < 9/25, i.e. r(c) < 36/(25 c^2); both sides monotone in the right direction,
# so it suffices at c = 9/20 (c^2 r(c) increasing).
c = F(9, 20); t = F(36, 25) / (c * c)
A, B = AB(c)
ok(A * t * t - B * t - 9 * c * c > 0 and 2 * A * t > B, f"r(9/20) < 36/(25 c^2) = {float(t):.6f}, so x <= c sqrt(w) < 3/5")
lo, hi = r_bracket(c)
print(f"     c sqrt(r/4) at 9/20 <= {float(c * sqrt_hi(hi / 4)):.6f}")

print("== section 8: the contradiction bound is finite ==")
for name, d in (("d1", D1), ("d2", D2)):
    c1 = d["seg"][1]
    lo, hi = r_bracket(c1)
    LQ = hi - 4
    bound = LQ + bmax_all * LQ * (1 + c1 * c1 * (4 + LQ))
    print(f"     {name}: U_n <= {float(bound):.6f} at the segment end (any finite value suffices)")

print("== section 7: start condition (S) by exact subdivision ==")


def start_check(name, d, nc, ns):
    k = d["k"]; knots = d["knots"]
    ca, cb = d["seg"]
    bad = 0; worst = None; cells = 0
    for i in range(nc):
        c0 = ca + (cb - ca) * i / nc; c1 = ca + (cb - ca) * (i + 1) / nc
        lo, hi = r_bracket(c1, 10)
        smax = sqrt_hi(hi / 4)          # >= sqrt(w0) for every L0 in [0, L_Q(c)], c <= c1
        for j in range(ns):
            s0 = 1 + (smax - 1) * j / ns; s1 = 1 + (smax - 1) * (j + 1) / ns
            # bracket >= bmin(c0 s0, c1 s1)(1 - c1^2) - k c1^3 (1 - c0)^2 s1
            v = bmin(knots, c0 * s0, c1 * s1) * (1 - c1 * c1) - k * c1 ** 3 * (1 - c0) ** 2 * s1
            cells += 1
            if worst is None or v < worst:
                worst = v
            if v <= 0:
                bad += 1
    ok(bad == 0, f"{name}: (S) bracket > 0 on {cells} exact cells ({nc} x {ns}); min cell lower bound {float(worst):.6f}")


start_check("d1", D1, 40, 20)
start_check("d2", D2, 20, 20)

print("== section 6: L' >= 0 uses b >= 1/2; P4 uses b > 0 ==")
ok(bmin_all >= F(1, 2), "b >= 1/2 on [0, inf) for both designs")
print("== segments ==")
ok(D1["seg"][1] == D2["seg"][0], "d1 and d2 meet at c = 11/25 (both include it)")
ok(D1["seg"][0] == F(21, 50) and D2["seg"][1] == F(9, 20), "union is [21/50, 9/20]")
print("FAILURES:", fails)
sys.exit(1 if fails else 0)
