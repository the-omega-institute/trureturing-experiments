"""Reconcile preserved native receipts; recompute rational endpoints, not matrices."""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import json
import math

B = Path(__file__).parent
E = B if (B / 'r241-acceptance.json').exists() else B.parent / 'r241-evidence'
read = lambda n: json.loads((E / n).read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
a = read('r241-acceptance.json')
sq = read('r241-square-certificates.json')
four = read('r241-fourth-certificates.json')
gamma = read('r241-independent-Gamma.json')
fixed = read('r241-fixed-thresholds.json')
run = read('r241-computation-result.json')
assert a['status'] == gamma['status'] == 'pass'
assert sq['status'] == four['status'] == run['status'] == 'complete'
for key in ['source_hashes', 'receipt_hashes']:
    for name, digest in a[key].items():
        assert sha(E / name) == digest, name
for stage in run['steps']:
    assert stage['exit_code'] == 0
    assert sha(E / stage['source']) == stage['source_sha256']
assert four['square_receipt_sha256'] == sha(E / 'r241-square-certificates.json')
assert sq['unresolved'] == four['refined_carriers'] == list(range(817, 833))
assert not four['unresolved']
n, D, Qden = 5632, 2**20, 4096
delta = 44 * 322 * (F(200, 2**25) + F(2, D))
assert delta == F(58443, 524288)
loss = F(1, 48) * (F(44, 7) + F(3, 1024000)) + F(97, 24)
assert loss == F(1435648021, 344064000)

def log_box(y):
    """Positive atanh expansion and a geometric bound for its full tail."""
    exponent = 0
    while y >= 2:
        y /= 2
        exponent += 1
    def core(z):
        w = (z - 1) / (z + 1)
        lo = 2 * sum((w**(2*k+1) / (2*k+1) for k in range(50)), F())
        return lo, lo + 2 * w**101 / (101 * (1 - w*w))
    lo, hi = core(y)
    l2, h2 = core(F(2))
    return lo + exponent*l2, hi + exponent*h2

endpoints = []
for p, s, v, g, t, accepted in zip(range(817, 833), sq['receipts'],
        four['receipts'], gamma['rows'], fixed['rows'], a['accepted']):
    assert p == s['carrier'] == v['carrier'] == g['p'] == t['p'] == accepted['carrier']
    assert v == read(f'r241-fourth-p{p}.json')
    assert v['status'] == 'pass' and v['native_exit_code'] == 0
    assert not (E / f'r241-fourth-p{p}.stderr').read_bytes()
    for k, value in read(f'r241-fourth-p{p}.stdout').items():
        assert v[k] == value
    assert (v['dimension'], v['rounded_square_denominator']) == (n, Qden)
    assert (v['independent_rounded_square_entries'], v['independent_fourth_entries']) == (605, 5)
    L = F(v['Gamma_lower'])
    assert L == F(s['Gamma_lower']) == F(g['Gamma_lower']) == F(t['Gamma_lower'])
    t2 = (327680 * p)**2
    head = sum((F(16*t2, (2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)), F())
    lo, hi = log_box(1 + F(4*t2, 129**2))
    assert head + lo > L and head + hi - L < F(1, 10**6)
    assert head + lo - L == F(g['strict_lower_margin'])
    r, bb = int(v['rounded_square_norm_root']), int(v['twice_rounded_fourth_row_upper'])
    assert 2*(r-1)**2 < bb <= 2*r*r < 2**61
    maxq, maxr = int(s['max_coefficient_component']), int(v['max_rounded_square_component'])
    assert 512**2*11*maxq**2 < 2**62
    assert 99*6*512*11*maxq**2 < 2**63
    assert 8*n*n*maxr**2 < 2**61
    x = F(r + 2*n, Qden)*D*D
    root = math.isqrt(x.numerator // x.denominator)
    root += root*root < x
    assert (root-1)**2 < x <= root*root
    C = F(root, D) + delta
    matching = L/2 - C
    assert C == F(v['complete_arithmetic_norm_upper']) == F(accepted['conservative_norm_upper'])
    assert root == accepted['conservative_k']
    x = F(70*r+99*n-29,70*Qden)*D*D
    root = math.isqrt(x.numerator//x.denominator)
    root += root*root < x
    assert (root-1)**2 < x <= root*root and root == accepted['k']
    C = F(root,D)+delta
    matching = L/2-C
    assert C == F(accepted['norm_upper'])
    assert matching == F(accepted['matching_lower'])
    assert F(v['matching_lower']) == F(accepted['conservative_matching_lower'])
    assert F(accepted['exact_matching_improvement']) == matching-F(v['matching_lower'])
    endpoints.append((matching, p))

weakest, carrier = min(endpoints)
mixed = weakest - loss
assert carrier == 822 and mixed == F(34392399152129,5376000000000) > F(25,4)
assert mixed - F(25,4) == F(792399152129,5376000000000)
previous = F(260422979690857,43008000000000)
assert mixed - previous == F(28030882907,81920000000)
prefix = F(2057305236341, 409600000000) - loss
assert prefix == F(7312209438161, 8601600000000) > F(17, 20)
assert 2*831*n == a['prefix_dimension'] == 9360384
assert 149999 - 832 == a['remaining_positive_blocks'] == 149167
assert sum(int(v['dimension']) for v in four['receipts']) == 90112
result = dict(status='pass', carriers=16, minimum_carrier=carrier,
    band_floor=str(mixed), prefix_floor=str(prefix),
    original_source_hashes=len(a['source_hashes']),
    original_receipt_hashes=len(a['receipt_hashes']),
    independent_Gamma_enclosures=16, native_matrices_recomputed=False,
    independent_complete_audit=False, lean_verification=False)
(B / 'r242-certificate-check.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
