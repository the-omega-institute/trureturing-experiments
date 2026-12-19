"""Check the sequential Pell test on hypothetical matched counts."""
from fractions import Fraction as Q
from math import factorial
import json

r_low, r_high = Q(707106781186, 10**12), Q(707106781187, 10**12)
assert r_low * r_low < Q(1, 2) < r_high * r_high
weight = Q(4, 25)
matches, accepts, wins = 4000, 2000, 1901
assert 0 <= wins <= accepts <= matches


def log_evidence(r, tolerance):
    bound = (1 - r) / 4 + tolerance
    observed = wins - r * accepts - matches * bound
    return weight * observed - weight**2 * matches / 8


rows = []
for tolerance, conservative in ((Q(0), 18), (Q(1, 100), 11)):
    values = [log_evidence(r, tolerance) for r in (r_low, r_high)]
    low, high = min(values), max(values)
    assert low > conservative > 5
    rows.append({'preparation_trace_distance':str(tolerance),
                 'log_evidence_closed':[str(low), str(high)],
                 'certified_log_evidence_lower':conservative})
assert sum(Q(5**n, factorial(n)) for n in range(7)) > 100
print(json.dumps({'hypothetical_counts': [matches, accepts, wins],
                  'weight': str(weight), 'alpha': '1/100',
                  'tests': rows}, indent=2))
