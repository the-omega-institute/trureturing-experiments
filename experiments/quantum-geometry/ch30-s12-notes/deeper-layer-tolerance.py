"""Checks for deeper-layer-tolerance.md (python-flint 0.9.0).

The sharp spacing (20/3)64^-r of the two extreme tails, the integer
distances D_d = floor((640/189) 64^d) at layer j = r + d, the records that
attain D_d for every d, and two records separated by neither "all" clock.
"""
import math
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


SLOTS = [(i, l) for i in range(8) for l in range(i, 8)]
lo = lambda s: 8 * s[0] + s[1]
hi = lambda s: 8 * s[1] + s[0]

# 1. First difference with (h,b) other than +-(1,-1): some coordinate differs by >= 8.
pairs = [(s, t) for s in SLOTS for t in SLOTS if s != t]
ok(all(max(abs(lo(s) - lo(t)), abs(hi(s) - hi(t))) >= 8
       for s, t in pairs if (s[0] - t[0], s[1] - t[1]) not in ((1, -1), (-1, 1))),
   "first difference other than (1,-1): a coordinate gap of at least 8")
ok(all(max(abs(lo(s) - lo(t)), abs(hi(s) - hi(t))) >= 14
       for s, t in pairs if max(abs(s[0] - t[0]), abs(s[1] - t[1])) >= 2),
   "max(|h|,|b|) >= 2 gives a gap of at least 14")
# 2. Scores for the case (1,-1): w = span difference, s = row-sum difference.
W = lambda s, t: (s[1] - s[0]) - (t[1] - t[0])
S = lambda s, t: (s[0] + s[1]) - (t[0] + t[1])
ok(all(abs(W(s, t)) <= 6 for s in SLOTS for t in SLOTS if S(s, t) == 0), "s = 0 forces |w| <= 6")
ok(max(7 * W(s, t) - 9 * abs(S(s, t)) for s in SLOTS for t in SLOTS if S(s, t) != 0) == 40,
   "first nonzero s: score at most 40")
ok(max(max(7 * W(s, t) - 9 * S(s, t), 7 * W(s, t) + 9 * S(s, t)) for s in SLOTS for t in SLOTS) == 126,
   "later positions: score at most 126")
ok(max(abs(S(s, t)) for s in SLOTS for t in SLOTS) == 14 and Fr(14, 63) < 1, "the first nonzero s fixes the sign of S")
ok(all(8 * (s[0] - t[0]) + (s[1] - t[1]) == Fr(9 * S(s, t) - 7 * W(s, t), 2) and
       8 * (s[1] - t[1]) + (s[0] - t[0]) == Fr(9 * S(s, t) + 7 * W(s, t), 2)
       for s in SLOTS for t in SLOTS), "digit differences in terms of w and s")
ok(Fr(42, 63) == Fr(2, 3) and 7 - Fr(1, 3) == Fr(20, 3), "the bound 7 - (2/3)/2 = 20/3")


def tails(slots, tail):
    um, up = Fr(1), Fr(1)
    for n, s in enumerate(slots, 1):
        um += Fr(lo(s), 64 ** n)
        up += Fr(hi(s), 64 ** n)
    n = len(slots)
    return um + Fr(lo(tail), 63 * 64 ** n), up + Fr(hi(tail), 63 * 64 ** n)


# 3. Equality: {1,1} then {0,6},... against {0,2} then {3,3},...
for r in (1, 2, 5):
    x = tails([(7, 7)] * (r - 1) + [(1, 1)], (0, 6))
    y = tails([(7, 7)] * (r - 1) + [(0, 2)], (3, 3))
    ok(((x[0] - y[0]) * 64 ** r, (x[1] - y[1]) * 64 ** r) == (Fr(20, 3), Fr(-20, 3)),
       "spacing exactly (20/3, -20/3) 64^-r for r=%d" % r)

# 4. Integer distances D_d.
G = lambda d: Fr(640 * 64 ** d, 189)
ok(Fr(20, 3) * a / 4 == Fr(640, 189), "(20/3)(a/4) = 640/189")
ok([G(d) - math.floor(G(d)) for d in range(6)] == [Fr(73, 189), Fr(136, 189), Fr(10, 189)] * 2,
   "fractional parts 73/189, 136/189, 10/189 repeating")
ok(math.floor(G(0)) == 3 and math.floor(G(1)) == 216 and (216 - 1) // 2 == 107, "D_0 = 3, D_1 = 216, tolerance 107")
ok(Fr(10, 189) > Fr(1, 100) and Fr(10, 189) - Fr(1, 100) > (a + 1) / 4096,
   "margin above the window slack and the prefix width of the decoder")


def eps(t):
    return 360 * a * t * (6 * t + 1) ** 2 / Fr(8) ** t + (6 * a * t + 1) / Fr(64) ** t


def tau(j, u):
    x = A * arb(64) ** j / (arb(u.numerator) / u.denominator) - (arb(u.numerator) / u.denominator).log() / L64
    m = int(x.floor().unique_fmpz())
    fr = x - m
    e = eps(min(m, 400))
    ok(fr > arb(e.numerator) / e.denominator and fr < 1 - arb(e.numerator) / e.denominator, "certified crossing")
    return m + 1


# 5. Attaining D_d: phases of the four extremes.
def records(r, h):
    pre = [(7, 7)] * (r - 2) + [(h, h + 1)]
    return (pre + [(1, 1)], (0, 6)), (pre + [(0, 2)], (3, 3))


def phases(d, h):
    m = 64 ** d
    out = []
    for slot_r, tail in (((1, 1), (0, 6)), ((0, 2), (3, 3))):
        for f in (lo, hi):
            p = 64 * (63 - f((h, h + 1))) + 64 - f(slot_r) - Fr(f(tail), 63)
            out.append(Fr(1, 63) - Fr(1, 6) + Fr(32, 63) * m * p)
    return out   # lowX, highX, lowY, highY


def dist(d, h):
    P = phases(d, h)
    if any(x.denominator == 1 for x in P):
        return None
    c = [math.ceil(x) for x in P]
    ok(abs(P[0] - P[2]) == G(d) and abs(P[1] - P[3]) == G(d), "phase gaps equal G_d")
    return max(abs(c[0] - c[2]), abs(c[1] - c[3]))


ok(pow(64, 21, 63 * 21) == 1, "64^21 = 1 mod 1323: phases have period 21 in d")
TABLE = {0: (1, 2, 4, 8, 11, 15, 17, 18, 20), 1: (3, 5, 6, 10, 13), 3: (0, 7, 14), 4: (9, 12, 16, 19)}
first = {}
for d in range(21):
    for h in (0, 1, 3, 4):
        if dist(d, h) == math.floor(G(d)):
            first[d] = h
            break
ok(all(first.get(d) == h for h, ds in TABLE.items() for d in ds) and len(first) == 21,
   "the table of the first successful h for every d mod 21")
# Direct certified frames once (a/8) p^2 64^(d-r) is small.
for d in (0, 1, 2):
    h = first[d]
    for r in (d + 6, d + 7, d + 9):
        (sx, tx), (sy, ty) = records(r, h)
        ux, uy = tails(sx, tx), tails(sy, ty)
        j = r + d
        gap = max(abs(tau(j, ux[0]) - tau(j, uy[0])), abs(tau(j, ux[1]) - tau(j, uy[1])))
        ok(gap == math.floor(G(d)), "records attain D_%d at r=%d" % (d, r))

# 6. Neither "all" clock separates {0,1},{7,7},... from {0,2},{0,0},...
for t in range(1, 9):
    q1 = 64 ** t + 1 * 64 ** (t - 1) + sum(63 * 64 ** (t - n) for n in range(2, t + 1))
    q2 = 64 ** t + 2 * 64 ** (t - 1)
    ok(q1 == 66 * 64 ** (t - 1) - 1 and q2 == q1 + 1 and q2 % 6 == 0,
       "smaller addresses 66*64^(t-1)-1 and 66*64^(t-1), the latter not a prime power")

print("PASS %d checks" % checks)
