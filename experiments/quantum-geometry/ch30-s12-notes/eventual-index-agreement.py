"""Checks for eventual-index-agreement.md (python-flint 0.9.0).

Disagreement windows of the endpoint index for two ordered streams, the
three densities, and the reference stream 21,21,... against one flip to 42.
"""
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 300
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


def eps(t):
    return 360 * a * t * (6 * t + 1) ** 2 / Fr(8) ** t + (6 * a * t + 1) / Fr(64) ** t


def tau(j, u):
    x = A * arb(64) ** j / ar(u) - ar(u).log() / L64
    m = int(x.floor().unique_fmpz())
    fr = x - m
    e = eps(min(m, 400))
    ok(fr > ar(e) and fr < 1 - ar(e), "certified crossing")
    return m + 1


u = Fr(4, 3)                                   # digit 21 = row 2, column 5, every frame
ok(1 + Fr(21, 63) == u, "u = 4/3")
for n in range(2, 7):
    v = u + Fr(21, 64 ** n)                    # frame n carries 42 = row 5, column 2
    first = (32 * 64 ** n) // 21 - 23
    ok(tau(n, v) == first and tau(n, u) == first + 24,
       "flip at frame %d: indices differ exactly on frames %d..%d" % (n, first, first + 23))
    ok((v / u - 1) / 63 == Fr(1, 4 * 64 ** n), "lower density 1/(4*64^%d)" % n)
ok(tau(2, u + Fr(21, 64 ** 2)) == 6218 and tau(2, u) == 6242, "frames 6218 and 6242 for the flip at frame 2")

# Densities from the windows [tau_j(v), tau_j(u)) for the flip at frame 1.
v = u + Fr(21, 64)
lo_d, hi_d = (v / u - 1) / 63, Fr(64, 63) * (1 - u / v)
count, rows = 0, []
for j in range(1, 10):
    s, e = tau(j, v), tau(j, u)
    ok(s <= e and 6 * e <= 64 ** (j + 1) and 6 * s > 64 ** j, "window of layer %d inside its band" % j)
    rows.append((Fr(count, s - 1), Fr(count + e - s, e - 1)))
    count += e - s
low, high = rows[-1]
ok(abs(low / lo_d - 1) < Fr(1, 1000) and abs(high / hi_d - 1) < Fr(1, 1000),
   "ratios at the start and end of window 9 within 0.1% of the two densities")
ok(all(abs(rows[k][0] / lo_d - 1) < Fr(1, 10 ** 6) and abs(rows[k][1] / hi_d - 1) < Fr(1, 10 ** 5)
       for k in range(3, 9)), "ratios at the window starts and ends of layers 4..9 near the two densities")
# Halting-time reader: rows 2 and 5 are complementary, so their cube markers are antipodal.
ok(bin(2 ^ 5).count("1") == 3, "rows 010 and 101 differ in all three bits")
print("PASS %d checks" % checks)
