"""Checks for blind-readings.md.

Run with python-flint 0.9.0 from any directory; loads ../replay/robin-erased-end-radius.py.
Takes about half a minute. Prints PASS <n> checks.
"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz

replay = run_path(str(Path(__file__).resolve().parent.parent / "replay" / "robin-erased-end-radius.py"))
ctx.prec = 124
C = arb.const_euler().exp()
H = arb(64).log()
SIZE = 64**3
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


# the whole layer three with the promise m <= 1/2 or m >= 2
sigma = replay["odd_divisor_sums"]()
labels = replay["classify"](sigma)  # asserts 71 low and 221888 high parents
lows = [SIZE + i for i, v in enumerate(labels) if v == 1]
highs = [SIZE + i for i, v in enumerate(labels) if v == 2]
check((len(lows), len(highs)) == (71, 221888), "71 low and 221888 high parents")


def readings(q):
    y, ceiling, defect = replay["ray_parameters"](q, sigma)
    return C * y.log() - ceiling + defect, C * (y + H).log() - ceiling + defect / 64


low_r = {q: readings(q) for q in lows}
high_r = {q: readings(q) for q in highs}
top_low = max(lows, key=lambda q: float(low_r[q][1].mid()))
bottom_high = min(highs, key=lambda q: float(high_r[q][1].mid()))
check(top_low == 282240 and all(bool(low_r[q][1] < low_r[top_low][1]) for q in lows if q != top_low),
      "largest k=1 reading among the low parents at 282240")
check(bool(low_r[top_low][1] > arb("0.9830417137") and low_r[top_low][1] < arb("0.983042")), "it is 0.98304171...")
check(bottom_high == 499689 and all(bool(high_r[q][1] > high_r[bottom_high][1]) for q in highs if q != bottom_high),
      "smallest k=1 reading among the high parents at 499689")
check(bool(high_r[bottom_high][1] > arb("2.000005") and high_r[bottom_high][1] < arb("2.0000060")), "it is 2.0000059...")
gap1 = high_r[bottom_high][1] - low_r[top_low][1]
check(bool(gap1 > arb("1.01696427") and gap1 < arb("1.01696428")), "least k=1 gap 1.01696427...")
check(bool(low_r[top_low][1] + arb(1) / 2 < arb(3) / 2 and high_r[bottom_high][1] - arb(1) / 2 > arb(3) / 2),
      "with error 1/2 the bit 'reading > 3/2' is right on the whole layer")

# two probes k = 0, 1: least max-norm distance between a low and a high pair
hf = [(float(high_r[q][0].mid()), float(high_r[q][1].mid()), q) for q in highs]
best, pair = 10.0, None
for q in lows:
    a0, a1 = float(low_r[q][0].mid()), float(low_r[q][1].mid())
    for b0, b1, h in hf:
        d = abs(a0 - b0)
        e = abs(a1 - b1)
        if e > d:
            d = e
        if d < best:
            best, pair = d, (q, h)
check(pair == (504000, 377124), "the closest pair for the two probes is 504000, 377124")


def dist(q, h):
    return max(abs(low_r[q][0] - high_r[h][0]), abs(low_r[q][1] - high_r[h][1]))


dmin = dist(*pair)
check(bool(dmin > arb("1.50206651849996") and dmin < arb("1.50206651849997")), "its distance 1.50206651849996...")
close = [(q, h) for q in lows for b0, b1, h in hf
         if (q, h) != pair and max(abs(float(low_r[q][0].mid()) - b0), abs(float(low_r[q][1].mid()) - b1)) < best + 1e-9]
check(all(bool(dist(q, h) > dmin) for q, h in close), f"every other pair is farther ({len(close)} near pairs certified)")

# the precision law at depth three: two readings at 2t and 3t recover 332640
t, U = 3, 64**3
ctx.prec = 200
C = arb.const_euler().exp()
h = arb(64).log()


def R(n):
    d = Fraction(int(fmpz(n).divisor_sigma(1)), n)
    return C * arb(n).log().log() - arb(d.numerator) / d.denominator


q = 332640
r = arb("5.4384e-9")
x2, x3 = arb(2179996593) / 2**30, arb(2727137898) / 2**30
check(bool(abs(x2 - R(64 ** (2 * t) * q)) < r and abs(x3 - R(64 ** (3 * t) * q)) < r),
      "the two readings are within 5.4384e-9 of R(64^6 q) and R(64^9 q)")
Dt = C * t / (2 * h * U * (3 * t + arb(1) / 6) * (4 * t + arb(1) / 6))
check(bool(arb(5 * t) / U**2 + 4 * r < Dt), "5t/U^2 + 4 r < D_t, so the difference determines q")
odd = q // (q & -q)
d_q = Fraction(2 * int(fmpz(odd).divisor_sigma(1)), odd) / 2 ** ((q & -q).bit_length())
check(bool(arb(d_q.numerator) / d_q.denominator <= 1 + arb(2 * U).log()) and bool(1 + arb(2 * U).log() < 5 * t),
      "d <= 1 + ln(2U) <= 5t")
xq = arb(q).log() / h
ideal = C * ((xq + 3 * t) / (xq + 2 * t)).log() - arb(d_q.numerator) / d_q.denominator * (arb(U) ** -2 - arb(U) ** -3)
check(bool(abs(ideal - (R(64 ** (3 * t) * q) - R(64 ** (2 * t) * q))) < arb("1e-40")),
      "R(64^3t q) - R(64^2t q) = G(x) - d (U^-2 - U^-3)")
check(bool(abs((x3 - x2) - ideal) < 2 * r), "the observed difference lies within 2r of 332640's value")

# two primes of layer three that stay close on the whole ray
p, p2 = 524219, 524221
check(all(fmpz(n).is_prime() for n in (p, p2)) and U <= p < p2 < 2 * U, "524219 and 524221 are primes of layer three")
A = arb(1) / p - arb(1) / p2


def ray_gap(k):
    return C * ((arb(p2).log() + k * h) / (arb(p).log() + k * h)).log() + (2 - arb(64) ** (-k)) * A


check(all(bool(abs(ray_gap(k) - (R(64**k * p2) - R(64**k * p))) < arb("1e-50")) for k in range(4)),
      "R(64^k p') - R(64^k p) = C log ratio + (2 - 64^-k)(1/p - 1/p')")
half0 = ray_gap(0) / 2
check(bool(abs(half0 - arb("2.57987897476060e-7")) < arb("1e-20")), "half the k=0 gap is 2.57987897476060e-7")
tail = (C * ((arb(p2).log() + h) / (arb(p).log() + h)).log() + 2 * A) / 2
check(bool(tail < arb("1.96075e-7") and tail < half0), "every k >= 1 gives half a gap below 1.96075e-7")
check(bool(half0 < arb("2.58e-7")), "error 2.58e-7 per reading allows the same answer at every endpoint")

print(f"PASS {checks} checks")
