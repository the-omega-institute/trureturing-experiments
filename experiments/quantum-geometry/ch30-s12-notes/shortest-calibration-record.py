"""Checks for shortest-calibration-record.md (python-flint 0.9.0). Prints PASS <n> checks.

A 63-frame record that certifies the whole table of gate names from Robin
readings with error at most 1/1024, and the corner cylinders that force an
infinite second moment of the certification time.
"""
from fractions import Fraction
from math import atan2, sqrt, pi
from flint import arb, ctx

ctx.prec = 200
checks = 0


def check(condition, message):
    global checks
    if not condition:
        raise SystemExit("FAIL: " + message)
    checks += 1


RECORD = [17, 13, 32, 0, 60, 48, 18, 36, 6, 30, 28, 8, 24, 12, 40, 44, 42, 10, 26, 16, 35,
          56, 46, 20, 34, 54, 45, 4, 14, 50, 52, 62, 55, 22, 2, 63, 38, 25, 27, 57, 15, 39,
          9, 51, 21, 3, 58, 5, 33, 23, 1, 31, 59, 19, 43, 29, 11, 7, 47, 37, 41, 49, 53]
check(len(RECORD) == 63 and len(set(RECORD)) == 63 and set(range(64)) - set(RECORD) == {61}, "63 distinct gates; the unused gate is 61")

C = arb.const_euler().exp()
DELTA = arb(1) / 1024

# Frame 3: the address and the whole layer.
q3 = ((1 * 64 + 17) * 64 + 13) * 64 + 32
check(q3 == 332640, "frame 3 address 332640")
lo, hi = 64 ** 3, 2 * 64 ** 3
sigma = [0] * hi
for d in range(1, hi):
    for m in range(d, hi, d):
        sigma[m] += d
from math import exp, log
Cf = exp(0.5772156649015329)
vals = {n: Cf * log(log(n)) - sigma[n] / n for n in range(lo, hi)}
close = [n for n in range(lo, hi) if n != q3 and vals[n] < 0.176390 + 1e-6]
check(not close, "every other integer of layer 3 has R > 0.176390 (float margin 1e-6)")
Rq3 = C * (arb(q3).log()).log() - arb(sigma[q3]) / q3
check(Rq3 < arb("0.165218") and arb("0.176390") - arb("0.165218") > 2 * DELTA, "R(332640) < 0.165218, and the gap exceeds 2/1024")
# The four lowest rivals, rechecked with 200-bit balls.
rivals = sorted((n for n in range(lo, hi) if n != q3), key=lambda n: vals[n])[:4]
check(all(C * (arb(n).log()).log() - arb(sigma[n]) / n > arb("0.176390") for n in rivals), "the four lowest rivals exceed 0.176390 in ball arithmetic")


# Frames 4..63: true child against every unused gate.
def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(8192)


def r_interval(n):
    d_exact = Fraction(1)
    v = n
    for p in PR:
        if v % p == 0:
            e = 0
            while v % p == 0:
                v //= p
                e += 1
            d_exact *= Fraction(p ** (e + 1) - 1, (p - 1) * p ** e)
    if v > 1 and v < 8192 ** 2:
        d_exact *= Fraction(v + 1, v)  # v is prime
        v = 1
    k = v.bit_length() // 13 if v > 1 else 0
    dlo = arb(d_exact.numerator) / d_exact.denominator
    dhi = dlo * (arb(8192) / 8191) ** k
    ruler = C * (arb(n).log()).log()
    return ruler - dhi, ruler - dlo


q = q3
used = set(RECORD[:3])
gaps = []
for t in range(4, 64):
    g = RECORD[t - 1]
    true_lo, true_hi = r_interval(64 * q + g)
    gap = None
    for h in range(64):
        if h in used or h == g:
            continue
        lo_h, hi_h = r_interval(64 * q + h)
        sep = lo_h - true_hi if lo_h > true_hi else (true_lo - hi_h if true_lo > hi_h else arb(0))
        gap = sep if gap is None or float(sep) < float(gap) else gap
    gaps.append((float(gap), t))
    used.add(g)
    q = 64 * q + g
mgap, mt = min(gaps)
check(all(gp > 2 / 1024 for gp, _ in gaps), "frames 4-63: every unused rival interval is more than 2/1024 from the true interval")
check(mt == 42 and mgap > 0.0153136, "least separation exceeds 0.0153136, at frame 42")

# Corner cylinders: staying at a vertex for n substeps leaves normalized area 1/(n+1)^2.
def area(P):
    # area of a triangle in the plane x+y+z = 1 relative to the root triangle, from barycentric coordinates
    (a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = P
    return abs(a1 * (b2 * c3 - b3 * c2) - a2 * (b1 * c3 - b3 * c1) + a3 * (b1 * c2 - b2 * c1))


ok = True
for n in range(0, 40):
    cols = [(1, 0, 0), (n, 1, 0), (n, 0, 1)]
    P = [tuple(Fraction(x, sum(c)) for x in c) for c in cols]
    ok &= area(P) == Fraction(1, (n + 1) ** 2)
check(ok, "n corner steps at e_1 give the columns (e_1, n e_1 + e_2, n e_1 + e_3) and normalized area 1/(n+1)^2")


def solid_angle(a, b, c):
    def unit(v):
        s = sqrt(sum(x * x for x in v))
        return [x / s for x in v]
    a, b, c = unit(a), unit(b), unit(c)
    trip = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])
    dot = lambda u, w: sum(x * y for x, y in zip(u, w))
    return 2 * atan2(abs(trip), 1 + dot(a, b) + dot(b, c) + dot(c, a))


ratios = [solid_angle((1, 0, 0), (n, 1, 0), (n, 0, 1)) * (n + 1) ** 2 for n in (10 ** 3, 10 ** 4, 10 ** 5)]
check(all(abs(r - 0.5) < 2 / n for r, n in zip(ratios, (10 ** 3, 10 ** 4, 10 ** 5))), "solid angle / normalized area -> 1/2 at a vertex")
check(abs(solid_angle((1, 0, 0), (0, 1, 0), (0, 0, 1)) - pi / 2) < 1e-12, "the root octant has solid angle pi/2")
ok = all(2 * (3 + S) / (9 * pi * (2 + S)) > 0.05 for S in [-sqrt(3) + i * 2 * sqrt(3) / 1000 for i in range(1001)])
check(ok, "the constant 2(3+S)/(9 pi (2+S)) exceeds 0.05 for |S| <= sqrt 3")
print(f"PASS {checks} checks")
