"""Isolate the zeta zeros at the decisive truncations of the 22.4 certificate tables.

Run with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/zero-isolation-checks.py

For every decisive truncation K of the two tables, and for K = 10 and
K = 3000, the indices K - 1 and K are isolated. For each such index i the
program takes the separation heights between consecutive certified zeros,
counts all zeros of the critical strip below them with acb_dirichlet_zeta_nzeros,
and checks a sign change of Hardy's Z function between the two heights.
"""

import sys

from flint import acb, arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label, flush=True)
    if not condition:
        sys.exit(1)


SMALL = [382, 2060, 137, 778, 44, 80, 31, 56, 42, 60, 34, 49,
         49, 62, 42, 54, 57, 69, 51, 62]                      # [2, 10], q = 1..5
LARGE = [1797, 4672, 1307, 2313, 1305, 1957, 1404, 1920, 1541, 1989]   # [2, 100], q = 2..6
DECISIVE = sorted(set(SMALL + LARGE + [10, 3000]))


def hardy_z(t):
    s = acb(arb(1) / 2, t)
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t / 2 * arb.pi().log()
    value = (acb(0, theta).exp() * s.zeta())
    return value.real, value.imag


ctx.prec = 128
top = max(DECISIVE) + 1
zeros = [z.imag for z in acb.zeta_zeros(1, top)]       # zeros[i - 1] is the i-th ordinate
check(f"{top} zeros certified; ordinates increase strictly",
      all(zeros[i] < zeros[i + 1] for i in range(top - 1)))

indices = sorted({i for k in DECISIVE for i in (k - 1, k)})
gaps = sorted({g for i in indices for g in (i - 1, i)})
check(f"{len(DECISIVE)} decisive truncations give {len(indices)} indices and {len(gaps)} separation heights",
      len(indices) == 57 and len(gaps) == 80)


def height(g):
    """A rational point strictly between the g-th and (g + 1)-th ordinates."""
    low = zeros[g - 1].upper() if g >= 1 else arb(0)
    high = zeros[g].lower()
    assert low < high
    mid = (low + high) / 2
    return arb(mid.mid())


counts_ok = all(arb.zeta_nzeros(height(g)) == g for g in gaps)
check("every separation height H_g has exactly g zeros of the critical strip below it", counts_ok)

signs_ok = True
for i in indices:
    left, right = hardy_z(height(i - 1)), hardy_z(height(i))
    signs_ok &= (abs(left[1]) < arb(10) ** -20 and abs(right[1]) < arb(10) ** -20
                 and ((left[0] > 0 and right[0] < 0) or (left[0] < 0 and right[0] > 0)))
check("Hardy's Z changes sign between H_(i-1) and H_i for all 57 indices", signs_ok)

t = zeros[4671]
check(f"T_4672 = {t.mid().str(15)} lies in (5142.4479078, 5142.4479080)",
      arb("5142.4479078") < t < arb("5142.4479080"))

print(f"PASS {CHECKS} checks")
