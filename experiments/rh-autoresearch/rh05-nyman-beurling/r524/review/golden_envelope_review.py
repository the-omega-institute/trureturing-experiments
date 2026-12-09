"""Exact finite diagnostics for the lower-rational envelope obstruction.

All irrational comparisons take place exactly in Q(sqrt(5)).  These
checks support the written argument and do not verify its analytic
physical suppliers or establish a Lean theorem.
"""

from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import json


def sign(a, b=0):
    """The exact sign of a + b*sqrt(5)."""
    a, b = F(a), F(b)
    if b == 0:
        return (a > 0) - (a < 0)
    if a >= 0 and b > 0:
        return 1
    if a <= 0 and b < 0:
        return -1
    if b > 0:
        return (5 * b * b > a * a) - (5 * b * b < a * a)
    return (a * a > 5 * b * b) - (a * a < 5 * b * b)


def floor_alpha(n):
    return (isqrt(5 * n * n) - n) // 2


def within(a, b, cap):
    return sign(F(cap) - a, -b) >= 0 and sign(F(cap) + a, b) >= 0


checks = {"quadratic_approximation": 0, "fibonacci_error": 0,
          "shifted_blocks": 0, "greedy_prefix": 0,
          "weighted_prefix": 0, "rational_envelope": 0}

for q in range(2, 161):
    for p in range(-q, floor_alpha(q) + 1):
        if gcd(p, q) != 1:
            continue
        assert sign(-F(1, 2) - F(p, q) - F(1, 3*q*q), F(1, 2)) > 0
        checks["quadratic_approximation"] += 1

# Denominators 1,2,3,5,... with corresponding convergent numerators 1,1,2,3,... .
qs, ps = [1, 2], [1, 1]
while qs[-1] < 2048:
    qs.append(qs[-1] + qs[-2])
    ps.append(ps[-1] + ps[-2])
for q, p in zip(qs, ps):
    assert within(-F(1, 2)-F(p, q), F(1, 2), F(1, q*q))
    checks["fibonacci_error"] += 1
    if q > 377:
        continue
    for start in range(97):
        nn = q*(2*start+q+1)//2
        floors = sum(floor_alpha(n) for n in range(start+1, start+q+1))
        assert within(-nn-q-2*floors, nn, 2)
        checks["shifted_blocks"] += 1

harmonics = [F(0)]
floor_weight = [F(0)]
for n in range(1, 2049):
    harmonics.append(harmonics[-1]+F(1, n))
    floor_weight.append(floor_weight[-1]+F(floor_alpha(n), n))
    rem, used = n, []
    for k in range(len(qs)-1, -1, -1):
        if qs[k] <= rem:
            used.append(k)
            rem -= qs[k]
    assert rem == 0
    assert all(a-b >= 2 for a, b in zip(used, used[1:]))
    assert len(used) <= n.bit_length()
    s_n = n*(n+1)//2
    s_floor = sum(floor_alpha(j) for j in range(1, n+1))
    assert within(-s_n-n-2*s_floor, s_n, 2*n.bit_length())
    checks["greedy_prefix"] += 1
    # D_n(alpha) = n*sqrt(5)-n-H_n-2*sum floor(j alpha)/j.
    d_a = -n-harmonics[n]-2*floor_weight[n]
    assert within(d_a, n, 4)
    checks["weighted_prefix"] += 1

for n in [1, 2, 3, 7, 15, 31, 63, 127, 256, 511, 1024, 2048]:
    for q in range(2, 161):
        p = floor_alpha(q)
        if gcd(p, q) != 1:
            continue
        m = q//2
        c_q = harmonics[m]-F(2*m, q)
        # Irrational terms cancel in envelope-D_n(alpha), leaving this rational.
        difference = (c_q-harmonics[n//q]/q-2*n*F(p, q)
                      +harmonics[n]+2*floor_weight[n])
        assert difference >= 0
        checks["rational_envelope"] += 1

result = {
    "status": "passed",
    "arithmetic": "exact Q(sqrt(5)); no floating-point comparisons",
    "checks": checks,
    "total": sum(checks.values()),
    "scope": "finite support only; no actual root or physical supplier verified",
}
Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result))
