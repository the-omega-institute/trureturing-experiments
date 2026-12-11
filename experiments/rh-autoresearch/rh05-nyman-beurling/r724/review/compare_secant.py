"""Comparison performed only after the independent review result was sealed."""
from pathlib import Path
import hashlib
import json
from fractions import Fraction as Q
from flint import arb, ctx
import secant_review as rv

HERE = Path(__file__).resolve().parent
ctx.prec = 60000
producer_path = HERE.parent/'signed_secant.json'
review_path = HERE/'secant_review.json'
p = json.loads(producer_path.read_text())
v = json.loads(review_path.read_text())
c = p['physical']
tests = 0


def ck(t):
    global tests
    assert t
    tests += 1


ck(v['producer_artifacts_read_before_sealing'] is False)
ck(c['actual_rational_denominator'] == v['actual_cusp_reduced_denominator'])
for name, val in v['dependency_sha256'].items():
    ck(p['dependency_sha256'][name] == val)
    ck(rv.digest(rv.ROOT/name) == val)
ck(not p['original_pair_excluded'] and not v['original_root_pair_excluded'])
ck(not p['physical_source_realization_verified'] and not v['analytic_suppliers_verified'])
ck(not p['Lean_acceptance_claimed'] and not v['Lean_acceptance_claimed'])
ck(not c['illustrative_pair_claimed_to_be_original_roots'])
ck(c['both_original_equations_retained_as_target'] and c['both_anchored_errors_retained'])
ck(c['full_denominators_retained'] and not c['shift61_used'])
b = int(c['actual_rational_denominator'])
J = 10**4100
expected_lower = (arb(J)-(2*arb(b)).log())/b-arb(3)*b/2-arb(1)/b
ck(arb(c['cusp_secant_directed_lower_bound']).contains(expected_lower))
ck(arb(c['smooth_upper_slope']).overlaps(arb(v['actual_G_upper_slope'])))
ck(expected_lower > arb(c['smooth_upper_slope']))
ck(arb(J) > arb(c['gap_barrier']))
ck(c['gap_barrier'] == rv.rd('r723/left_window.json')['retained_gap_barrier'])
ck(c['upper_chart_limit'] == '3/4' and c['rational_chart_coordinate'] == '1/2')
ck(Q(3,4) < 1-Q(1,2**14))
ck(c['symbolic_gap'] == 'exp(-10^4100)' and c['symbolic_gap_not_materialized'])
ck(p['uniform_all_pairs_shortcut_refuted'] and v['uniform_all_pairs_upper_bound_refuted'])
ck(len(c['all_twenty_original_components']) == 20)
ck(c['all_twenty_original_components'] == rv.rd('r696/refined_source.json')['error_components'])
out = {
    'scope': 'post-sealing independent comparison of complete-source secant derivation and physical instance',
    'producer_result_sha256': rv.digest(producer_path),
    'independent_result_sha256': rv.digest(review_path),
    'checks': tests,
    'mathematical_constants_agree': True,
    'physical_denominator_agrees_exactly': True,
    'complete_physical_cusp_lower_bound_recomputed': True,
    'full_retained_gap_barrier_compared_directly': True,
    'original_root_pair_excluded': False,
    'Lean_acceptance_claimed': False}
(HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
