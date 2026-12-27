"""Checks for the prefix reader, the abstention bounds and the forced abstentions.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/lcm-endpoint-prefix-reader.py

It loads endpoint_index from ../replay/robin-lcm-endpoint-reader.py.
"""

import importlib.util
import sys
from fractions import Fraction
from math import ceil, floor, log

from flint import arb, ctx
from pathlib import Path

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


path = Path(__file__).resolve().parent.parent / "replay" / "robin-lcm-endpoint-reader.py"
spec = importlib.util.spec_from_file_location("reader", path)
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)
endpoint_index = reader.endpoint_index


# 1. Scaled error E_t = 128*6t*(100(6t+1)^2+1)/(63*8^t) is below 1/4 from t = 10 on and decreases.
def scaled(t):
    return Fraction(128 * 6 * t * (100 * (6 * t + 1) ** 2 + 1), 63 * 8 ** t)


check("E_10 < 0.043 and E_t decreases for 10 <= t <= 400",
      scaled(10) < Fraction(43, 1000) and all(scaled(t + 1) < scaled(t) for t in range(10, 400)))
check("the abstention bound 10^5 t^3 8^-t dominates 128 M/63 (guard + 8^-t) with M < 6t, 2 <= t <= 400",
      all(Fraction(128 * 6 * t, 63) * Fraction(100 * (6 * t + 1) ** 2 + 1, 8 ** t) <= Fraction(10 ** 5 * t ** 3, 8 ** t)
          for t in range(2, 401)))


# 2. Prefix intervals I(V) and the counts for j = 2.
def interval(V, M):
    return (Fraction(128 * M * M, 63 * (V + 1)) - Fraction(1, 6) - Fraction(1, 4),
            Fraction(128 * M * M, 63 * V) + Fraction(1, 4))


M = 64 ** 2
lo_t = next(t for t in range(1, 10 ** 6) if 64 ** 2 < 6 * t)
hi_t = max(t for t in range(1, 10 ** 6) if 6 * t <= 64 ** 3)
check(f"j = 2 exactly for {lo_t} <= t <= {hi_t}", (lo_t, hi_t) == (683, 43690))
width = max(interval(V, M)[1] - interval(V, M)[0] for V in range(M, 2 * M))
check(f"every I(V) with M <= V < 2M has width {float(width):.6f} <= 128/63 + 2/3 < 3",
      width <= Fraction(128, 63) + Fraction(2, 3) < 3)

small_any = [8 * a + b for a in range(8) for b in range(a, 8)]
large_any = [8 * b + a for a in range(8) for b in range(a, 8)]
small_axis = [8 * a + (7 - a) for a in range(4)]
large_axis = [8 * (7 - a) + a for a in range(4)]


def exceptional(digit_sets):
    out = set()
    for digits in digit_sets:
        for d1 in digits:
            for d2 in digits:
                left, right = interval(M + 64 * d1 + d2, M)
                out.update(t for t in range(max(lo_t, ceil(left)), min(hi_t, floor(right)) + 1))
    return out


counts = (len(exceptional([small_any, large_any])), len(exceptional([small_axis, large_axis])),
          len(exceptional([small_axis + large_axis])))
check(f"exceptional lengths for j = 2: unordered {counts[0]}, four axes unordered {counts[1]}, four axes ordered {counts[2]}",
      counts == (2846, 51, 105))
check("small axis digits are 7, 14, 21, 28 and large ones 35, 42, 49, 56",
      sorted(small_axis) == [7, 14, 21, 28] and sorted(large_axis) == [35, 42, 49, 56])

# 3. The prefix decision agrees with the full reader at every completion extreme, 683 <= t <= 720.
axis_ex = exceptional([small_axis, large_axis])
ok = True
for t in range(683, 721):
    if t in axis_ex:
        continue
    for digits in (small_axis, large_axis):
        for d1 in digits:
            for d2 in digits:
                V = M + 64 * d1 + d2
                left, right = interval(V, M)
                expected = 2 if t < left else 3
                tail = 64 ** (t - 2)
                ok &= endpoint_index(V * tail, t) == expected == endpoint_index((V + 1) * tail - 1, t)
check("outside the exceptional set the first two axis slots fix the full reader's index, t = 683..720", ok)

# 4. A forced abstention after the empty prefix (n = 0, j = 2).
def f(u):
    return 128 * M / (63 * u) - log(u) / log(64)


ok = True
for target_u in (1.4, 1.6):
    t = round(f(target_u))
    ctx.prec = 6 * t + 64
    u = arb(target_u)
    for _ in range(40):                       # Newton for A(u) = 21 u (6t + log2 u) / (256 M) = 1
        value = 21 * u * (6 * t + u.log() / arb(2).log()) - 256 * M
        slope = 21 * (6 * t + u.log() / arb(2).log()) + 21 / arb(2).log()
        u = arb((u - value / slope).mid())
    q = int((u * arb(2) ** (6 * t)).floor().unique_fmpz())
    ok &= 64 ** 2 < 6 * t <= 64 ** 3 and 5 * 64 ** t < 4 * q < 7 * 64 ** t and endpoint_index(q, t) is None
check("two forced abstentions after the empty prefix: the full reader returns None at q = floor(64^t u*)", ok)

# 5. The constant of Matveev's bound in the form of Bugeaud-Mignotte-Siksek, Theorem 9.4, real case, n = 2, D = 1.
K = 1.4 * 30 ** 5 * 2 ** 4.5
check(f"1.4 * 30^5 * 2^4.5 = {K:.4g} < 7.7e8", K < 7.7e8)
t = 1e18
h = 1e-7 * t ** 0.5
ok = (1 + h * log(64) < 1e-6 * t ** 0.5 and log(1000) + h * log(64) + log(t + 1) < 1e-6 * t ** 0.5
      and K * log(64) * 1e-12 * t + 1 < t
      and log(20) + h * log(64) + log(1e5) + 3 * log(t) - t * log(8) < -t)
check("at t = 1e18 with h = 1e-7 sqrt t the two sides of the gap lemma contradict", ok)

print(f"PASS {CHECKS} checks")
