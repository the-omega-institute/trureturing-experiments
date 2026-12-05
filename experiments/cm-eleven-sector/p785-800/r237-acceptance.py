"""Reconcile complete native receipts and the original bilingual CM endpoints.

This accepts manual finite certificates. It makes no Lean-verification claim.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import importlib.util
import json
import math
import numpy as np

B = Path(__file__).parent
ROOT = Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')


def read(name):
    return json.loads((B/name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


D, E, n = 2**20, 4096, 5632
carriers = list(range(785, 801))
loss = F(1435648021, 344064000)
epsilon = F(1, 24)*(F(44, 7)+F(3, 1024000))
assert epsilon == F(45056021, 172032000)
assert loss == epsilon/2+F(97, 24)
spec = importlib.util.spec_from_file_location('current_intervals', B/'r85-complete-integrals.py')
intervals = importlib.util.module_from_spec(spec)
spec.loader.exec_module(intervals)
pi_lower, pi_upper = intervals.pi_box()
assert 8*pi_lower > 25*intervals.S and 7*pi_upper < 22*intervals.S
target = F(2057305236341, 409600000000)
delta = 44*322*(F(200, 2**25)+F(2, D))
assert delta == F(58443, 524288)
square = read('r237-square-certificates.json')
four = read('r237-fourth-certificates.json')
actual = read('r237-computation-result.json')
gamma = read('r237-independent-Gamma.json')
fixed = read('r237-fixed-thresholds.json')
baseline = json.loads((B.parent/'r237-baseline-endpoints.json').read_text())
assert baseline['status'] == 'pass' and baseline['positive_carriers'] == 783
for path, digest in baseline['source_sha256'].items():
    assert sha(ROOT/path) == digest, path
assert actual['status'] == 'complete' and len(actual['steps']) == 3
for step in actual['steps']:
    assert step['exit_code'] == 0 and sha(B/step['source']) == step['source_sha256']
    assert not (B/step['source'].replace('.py', '.stderr')).read_bytes()
assert square['status'] == four['status'] == 'complete'
assert square['native_exit_code'] == 0
assert not (B/'r237-block-square.stderr').read_bytes()
for report in [square, four]:
    for name, digest in report['sources'].items():
        assert sha(B/name) == digest, name
assert four['square_receipt_sha256'] == sha(B/'r237-square-certificates.json')
assert gamma['status'] == 'pass'
assert gamma['source_sha256'] == sha(B/'r237-independent-Gamma.py')
assert (gamma['head_terms'], gamma['log_terms'], gamma['fixed_tail_denominator']) == (64, 50, 129**2)
assert fixed['source_sha256'] == sha(B/'r237-fixed-thresholds.py')
assert F(fixed['target']) == target and fixed['remaining_if_all_pass'] == 149199
coeff = B/'r237-coefficients.npz'
assert sha(coeff) == square['coefficient_file_sha256']
arrays = np.load(coeff)
assert arrays['carriers'].tolist() == carriers
assert arrays['qr'].shape == arrays['qi'].shape == (16, 11, 11, 512)
for key, digest in square['coefficient_array_sha256'].items():
    assert hashlib.sha256(arrays[key].astype('<i8').tobytes()).hexdigest() == digest
assert square['unresolved'] == four['refined_carriers'] and not four['unresolved']
refined = {v['carrier']: v for v in four['receipts']}
assert sorted(refined) == square['unresolved']
assert len(square['receipts']) == len(gamma['rows']) == len(fixed['rows']) == 16
accepted = []
for p, sq, g, threshold in zip(carriers, square['receipts'], gamma['rows'], fixed['rows']):
    assert p == sq['carrier'] == g['p'] == threshold['p']
    L = F(sq['Gamma_lower'])
    assert g['verified'] and L == F(g['Gamma_lower']) == F(threshold['Gamma_lower'])
    assert F(g['strict_lower_margin']) > 0
    assert F(threshold['required_arithmetic_upper_strictly_below']) == L/2-target
    maxq = int(sq['max_coefficient_component'])
    assert 512**2*11*maxq**2 < 2**62
    assert 99*6*512*11*maxq**2 < 2**63
    if p in refined:
        v = refined[p]
        assert v == read(f'r237-fourth-p{p}.json')
        assert v['native_exit_code'] == 0 and v['status'] == 'pass'
        assert not (B/f'r237-fourth-p{p}.stderr').read_bytes()
        raw = read(f'r237-fourth-p{p}.stdout')
        assert all(v[key] == value for key, value in raw.items())
        assert (v['dimension'], v['rounded_square_denominator']) == (n, E)
        assert (v['independent_rounded_square_entries'], v['independent_fourth_entries']) == (605, 5)
        assert L == F(v['Gamma_lower'])
        r = int(v['rounded_square_norm_root'])
        twice = int(v['twice_rounded_fourth_row_upper'])
        assert 2*(r-1)**2 < twice <= 2*r*r < 2**61
        maxr = int(v['max_rounded_square_component'])
        assert 8*n*n*maxr**2 < 2**61
        x = F(r+2*n, E)*D*D
        k = math.isqrt(x.numerator//x.denominator)
        if k*k < x:
            k += 1
        assert (k-1)**2 < x <= k*k
        C = F(k, D)+delta
        assert C == F(v['complete_arithmetic_norm_upper'])
        details = dict(method='complete rounded fourth power', B=twice, r=r, k=k)
    else:
        v = sq
        assert v['squared_row_pass']
        r = int(v['candidate_norm_root'])
        twice = int(v['twice_square_row_upper'])
        assert 2*(r-1)**2 < twice <= 2*r*r < 2**63
        C = F(r, D)+delta
        details = dict(method='complete squared rows', B=twice, r=r)
    matching = L/2-C
    assert matching == F(v['matching_lower']) > target
    conservative_C, conservative_matching = C, matching
    if p in refined:
        # Q^2-R/E is Hermitian. Its diagonal is real, and its off-diagonal
        # entries have both components strictly below 1/E in magnitude.
        # Since (99/70)^2>2, the exact row allowance is (99*n-29)/(70*E).
        original_k = k
        x = F(70*r+99*n-29, 70*E)*D*D
        k = math.isqrt(x.numerator//x.denominator)
        if k*k < x:
            k += 1
        assert (k-1)**2 < x <= k*k
        assert D*D*(70*r+99*n-29) <= 70*E*k*k
        assert k < original_k
        C = F(k, D)+delta
        matching = L/2-C
        assert matching > conservative_matching > target
        details.update(conservative_k=original_k, k=k,
                       squared_norm_rounding=str(F(99*n-29, 70*E)))
    accepted.append(dict(carrier=p, Gamma_lower=str(L), norm_upper=str(C),
                         matching_lower=str(matching),
                         conservative_norm_upper=str(conservative_C),
                         conservative_matching_lower=str(conservative_matching),
                         exact_matching_improvement=str(matching-conservative_matching),
                         **details))

weakest = min(accepted, key=lambda row: F(row['matching_lower']))
mixed = F(weakest['matching_lower'])-loss
assert target-loss == F(7312209438161, 8601600000000) > F(17, 20)
old_rows = baseline['original_endpoint_rows']
full = {int(p): row for p, row in old_rows.items()}
full.update({row['carrier']: row for row in accepted})
assert sorted(full) == list(range(2, 801))
assert min(full, key=lambda p: F(full[p]['matching_lower'])) == 3
# Choose a display floor only after every complete producer has terminated.
quarter_floor = F((mixed*4)//1, 4)
if quarter_floor == mixed:
    quarter_floor -= F(1, 4)
report = dict(status='pass', accepted=accepted, weakest=weakest,
              band_mixed_floor=str(mixed), display_floor=str(quarter_floor),
              display_floor_margin=str(mixed-quarter_floor),
              prefix_floor=str(target-loss), crossing_loss=str(loss),
              positive_matching_blocks=len(full), prefix_dimension=2*799*n,
              remaining_positive_blocks=149999-800,
              complete_rows=16*n,
              complete_fourth_entries=len(refined)*n*(n+1)//2,
              first_square_direct_entries=16*605,
              fourth_power_direct_entries=len(refined)*5,
              old_squared_norm_rounding=str(F(2*n, E)),
              new_squared_norm_rounding=str(F(99*n-29, 70*E)),
              exact_squared_norm_debit_reduction=str(F(41*n+29, 70*E)),
              source_sha256=sha(Path(__file__)),
              source_hashes={p.name: sha(p) for p in sorted(B.iterdir()) if p.suffix in ['.py', '.cpp']},
              receipt_hashes={p.name: sha(p) for p in sorted(B.iterdir()) if p.suffix in ['.json', '.stdout', '.stderr'] and p.name != 'r237-acceptance.json'},
              lean_verification=False, independent_full_audit=False)
(B/'r237-acceptance.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps({key: value for key, value in report.items()
                  if key not in ['accepted', 'source_hashes', 'receipt_hashes']}, indent=2))
