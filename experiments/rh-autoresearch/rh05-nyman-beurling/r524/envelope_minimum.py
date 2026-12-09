"""Exact all-denominator minima for the golden lower-rational envelope.

The finite denominator search is closed by an exact infinite-tail
certificate.  Supporting arithmetic diagnostics do not establish a
physical root equation or replace Lean verification.
"""

from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import json


def sign(a, b=0):
    """Sign of a+b*sqrt(5), using only rational comparisons."""
    if b == 0:
        return (a > 0) - (a < 0)
    if a >= 0 and b > 0:
        return 1
    if a <= 0 and b < 0:
        return -1
    if b > 0:
        return (5*b*b > a*a) - (5*b*b < a*a)
    return (a*a > 5*b*b) - (a*a < 5*b*b)


def floor_alpha(n):
    return (isqrt(5*n*n)-n)//2


def enclose(a, b):
    """Outward rational enclosure, with output denominator 10**20."""
    denominator = 10**60
    root = isqrt(5*denominator**2)
    lo, hi = F(root, denominator), F(root+1, denominator)
    if b < 0:
        lo, hi = hi, lo
    lo, hi = a+b*lo, a+b*hi
    scale = 10**20
    lower = (lo*scale).__floor__()
    upper = (hi*scale).__ceil__()
    assert sign(a-F(lower, scale), b) >= 0
    assert sign(F(upper, scale)-a, -b) >= 0
    return {"lower_numerator": str(lower), "upper_numerator": str(upper),
            "denominator": str(scale)}


ns = sorted(set(range(1, 49)) | {63, 64, 127, 128, 255, 256, 511, 512, 1024})
harmonic = [F(0)]
for n in range(1, 4*max(ns)+2):
    harmonic.append(harmonic[-1]+F(1, n))


def cap(q):
    return harmonic[q//2]-F(2*(q//2), q)


checks = {"cap_monotonicity": 0, "denominator_cost_monotonicity": 0,
          "noncoprime_nearest_reduction": 0,
          "record_reduction": 0, "infinite_denominator_tail": 0,
          "exact_envelope_majorizes_actual_sum": 0,
          "numerator_sensitive_recovery": 0}
samples = []
for n in ns:
    qmax = 8*n
    candidates, records = [], []
    record_distance = None
    previous_cost = None
    for q in range(2, qmax+1):
        p = floor_alpha(q)
        cost = cap(q)-harmonic[n//q]/q
        if previous_cost is not None:
            assert cap(q) > cap(q-1)
            assert cost > previous_cost
            checks["cap_monotonicity"] += 1
            checks["denominator_cost_monotonicity"] += 1
        previous_cost = cost
        common = gcd(p, q)
        if common != 1:
            # Here 1<=floor(q*alpha)<q, so the nearest fraction never
            # reduces to an ineligible integer. Its reduced version
            # occurs earlier and dominates all other lower numerators.
            reduced_p, reduced_q = p//common, q//common
            assert 2 <= reduced_q < q
            assert floor_alpha(reduced_q) == reduced_p
            assert cap(reduced_q)-harmonic[n//reduced_q]/reduced_q < cost
            checks["noncoprime_nearest_reduction"] += 1
            continue
        # All candidates have the SAME sqrt(5) coefficient n.
        a = cost-n-2*n*F(p, q)
        candidates.append((a, p, q))
        distance_rational_part = -F(1, 2)-F(p, q)
        if record_distance is None or distance_rational_part < record_distance:
            record_distance = distance_rational_part
            records.append((a, p, q))
    best = min(candidates)
    assert min(records)[0] == best[0]
    checks["record_reduction"] += 1
    # For EVERY q>qmax: cost(q)>=cost(qmax+1), and drift>=0.
    tail_cost = cap(qmax+1)-harmonic[n//(qmax+1)]/(qmax+1)
    assert sign(tail_cost-best[0], -n) > 0
    checks["infinite_denominator_tail"] += 1
    actual_a = -n-harmonic[n]-2*sum(
        (F(floor_alpha(k), k) for k in range(1, n+1)), F(0))
    assert best[0] >= actual_a
    checks["exact_envelope_majorizes_actual_sum"] += 1
    # Pick a lower rational in the same finite floor cell as alpha.
    denominator = 10*n*n
    numerator = floor_alpha(denominator)
    while any((k*numerator)//denominator != floor_alpha(k)
              for k in range(1, n+1)):
        denominator *= 2
        numerator = floor_alpha(denominator)
    rational_sum = sum((F(2*((k*numerator) % denominator)-denominator,
                         denominator*k) for k in range(1, n+1)), F(0))
    recovered_a = rational_sum-n-2*n*F(numerator, denominator)
    assert recovered_a == actual_a
    checks["numerator_sensitive_recovery"] += 1
    if n in {1, 8, 32, 64, 128, 256, 512, 1024}:
        samples.append({"N": n, "p": best[1], "q": best[2],
                        "envelope": enclose(best[0], n),
                        "actual_D": enclose(actual_a, n),
                        "all_q_greater_than_excluded": qmax})

result = {"status": "passed", "arithmetic": "exact Q(sqrt(5))",
          "checks": checks, "total": sum(checks.values()), "samples": samples,
          "scope": "finite cutoffs with certified all-denominator minima; no actual root"}
Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result))
