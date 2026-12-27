"""Checks for crossing-clock-decoder.md (python-flint 0.9.0).

The crossing window of the endpoint index, the decoder that recovers the
first j unordered slots from the two crossing frames, and the
counterexamples for errors of two frames.
"""
import math
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 200
a = Fr(128, 63)
A = arb(128) / 63
L64 = arb(64).log()
checks = 0


def ok(cond, what):
    global checks
    if not cond:
        raise SystemExit("FAIL: " + what)
    checks += 1


def ar(q):
    return arb(q.numerator) / q.denominator


def T(j, u):
    """T_j(u) = a 64^j / u - log_64 u for a rational u."""
    return A * arb(64) ** j / ar(u) - ar(u).log() / L64


def eps(t):
    """Window error at depth t: 360 a t (6t+1)^2 8^-t + (6 a t + 1) 64^-t."""
    return 360 * a * t * (6 * t + 1) ** 2 / Fr(8) ** t + (6 * a * t + 1) / Fr(64) ** t


def tau(j, u):
    """The crossing frame: the integer in (T - eps, T + 1 + eps), certified."""
    x = T(j, u)
    m = int(x.floor().unique_fmpz())
    fr = x - m
    e = eps(min(m, 400))   # eps decreases from t = 11 (check 1)
    ok(fr > ar(e) and fr < 1 - ar(e) and e < Fr(1, 10 ** 6),
       "crossing frame is certified for j=%d" % j)
    return m + 1


def tails(slots, tail):
    """Limits u_-, u_+ of the smaller and larger digit streams."""
    um, up = Fr(1), Fr(1)
    for n, (i, l) in enumerate(slots, 1):
        um += Fr(8 * i + l, 64 ** n)
        up += Fr(8 * l + i, 64 ** n)
    n = len(slots)
    um += Fr(8 * tail[0] + tail[1], 63 * 64 ** n)
    up += Fr(8 * tail[1] + tail[0], 63 * 64 ** n)
    return um, up


def clocks(j, slots, tail=(0, 0)):
    """(all orientations, at least one orientation) = (tau(u_-), tau(u_+))."""
    um, up = tails(slots, tail)
    return tau(j, um), tau(j, up)


# 1. The window error.  eps(11) < 1/200 and eps decreases from t = 11.
ok(eps(11) < Fr(1, 200), "eps(11) < 1/200")
ok(all(eps(t + 1) < eps(t) for t in range(11, 400)), "eps decreases on 11..400")
# For t >= 11 the ratio of the first term is (t+1)(6t+7)^2/(8t(6t+1)^2) <= its value at 11.
ok(Fr(12 * 73 ** 2, 8 * 11 * 67 ** 2) < 1, "ratio bound of the first term")
# T_j(u) +- 2 lies in the band 64^j < 6t <= 64^(j+1) for u in [1,2], j >= 1.
ok(6 * (a * 64 / 2 - Fr(1, 6) - 2) > 64 and 6 * (a * 64 + 2) <= 64 * 64,
   "T_1 +- 2 inside the band (larger j only widen the margins)")

# 2. The example {1,6},{2,5},{0,0},...: layer 1 gives (74,107)... as (at least one, all).
ex = [(1, 6), (2, 5)]
ok(clocks(1, ex)[::-1] == (74, 107), "layer 1 times (74,107)")
ok(clocks(2, ex)[::-1] == (4687, 6800), "layer 2 times (4687,6800)")


def T_inv(j, y):
    """Solve T_j(v) = y on [1,2] by bisection (T_j decreases)."""
    lo, hi = Fr(1), Fr(2)
    for _ in range(80):
        mid = (lo + hi) / 2
        if T(j, mid) > ar(y):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def decode(j, n_all, n_any):
    """Recover the first j slots from the two reported frames."""
    def est(n):
        y = Fr(2 * n - 1, 2)
        if T(j, Fr(2)) > ar(y):   # clip into T_j([1,2])
            return Fr(2)
        if T(j, Fr(1)) < ar(y):
            return Fr(1)
        return T_inv(j, y)
    um, up = est(n_all), est(n_any)
    I = (8 * (um - 1) - (up - 1)) / 63
    D = (8 * (up - 1) - (um - 1)) / 63
    out = []
    for X in (I, D):
        z = round(64 ** j * X - Fr(1, 18))
        digs = []
        for _ in range(j):
            z, r = divmod(z, 64)
            digs.append(r)
        out.append(digs[::-1])
    return list(zip(out[0], out[1]))


# 3. Decoder constants and the nine perturbations of each example.
ok(Fr(151, 100) * 4 / a < 3 and Fr(8 * 3 + 3, 63) == Fr(3, 7)
   and Fr(3, 7) + Fr(1, 18) == Fr(61, 126) < Fr(1, 2), "decoder error budget")
for j, slots in ((1, [(1, 6)]), (2, [(1, 6), (2, 5)]), (3, [(3, 4), (0, 7), (2, 2)])):
    na, ny = clocks(j, slots + [(0, 0)])
    good = all(decode(j, na + d1, ny + d2) == slots
               for d1 in (-1, 0, 1) for d2 in (-1, 0, 1))
    ok(good, "decoder recovers %s from all nine one-frame perturbations" % slots)

# 4. Two-frame errors are not enough.
# j = 3: {7,7},{7,7},{0,7},{0,0},... and {7,7},{7,7},{1,6},{0,0},...
p = clocks(3, [(7, 7), (7, 7), (0, 7)])[::-1]   # (at least one, all)
q = clocks(3, [(7, 7), (7, 7), (1, 6)])[::-1]
ok(p == (266309, 266334) and q == (266313, 266331), "j=3 true times")
ok(all(abs(266311 - x) <= 2 for x in (p[0], q[0])) and
   all(abs(266332 - x) <= 2 for x in (p[1], q[1])), "j=3 common report (266311,266332)")
# Every j >= 2: both coordinates of T differ by less than 7a/(2-57/4096)^2 < 3.61.
ok(7 * a / (2 - Fr(57, 4096)) ** 2 < Fr(361, 100), "continuous gap below 3.61 for j >= 2")
ok(all(max(abs(x - y) for x, y in zip(clocks(j, [(7, 7)] * (j - 1) + [(0, 7)]),
                                        clocks(j, [(7, 7)] * (j - 1) + [(1, 6)])))
       <= 4 for j in range(2, 9)), "integer gaps at most 4 for j = 2..8")
# j = 1: {0,6},{7,7},{0,0},... and {0,7},{1,1},{0,0},...  (all, at least one)
p = clocks(1, [(0, 6), (7, 7)])
q = clocks(1, [(0, 7), (1, 1)])
ok(p == (118, 74) and q == (117, 70), "j=1 true times")
ok(max(abs(x - y) for x, y in zip(p, q)) == 4, "j=1 common report within two frames")

print("PASS %d checks" % checks)
