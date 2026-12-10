"""Compare independently completed sixth-return finite certificates.

Agreement does not verify the conditional infinite analytic premises.
"""
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ctx.prec = 60000
checks = []


def ck(test, name):
    assert test, name
    checks.append(name)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


owner = json.loads((ROOT/'twelve_integral_return.json').read_text())
review = json.loads((HERE/'independent_sixth.json').read_text())
ck(owner['program_sha256'] == sha(ROOT/'twelve_integral_return.py'), 'owner_program_current')
ck(review['program_sha256'] == sha(HERE/'independent_sixth.py'), 'review_program_current')
ck(owner['supplier_sha256'] == review['suppliers_sha256'], 'identical_source_supplier_set')
for name, digest in owner['supplier_sha256'].items():
    ck(digest == sha(ROOT.parent/name), 'supplier_current_'+name)
for field in ('sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','new_literal_N_tail_upper'):
    ck(arb(owner[field]).overlaps(arb(review[field])), 'independent_numeric_agreement_'+field)
for a,b in zip(owner['same_T0_parent_level_bounds'],review['same_T0_parent_level_bounds']):
    ck(arb(a).overlaps(arb(b)), 'same_T0_full_parent_endpoint_agreement')
for a,b in zip(owner['new_S_band'],review['safe_S_band']):
    numerator,denominator = b.split('/')
    ck(arb(a).contains(arb(int(numerator))/int(denominator)), 'same_outward_S_endpoint')
ck(owner['next_actual_parent_S'] == review['next_parent_S'] == '35/3', 'same_actual_parent_S')
ck(owner['next_actual_parent_native_w'] == review['next_parent_native_w'] == '3471/16885', 'same_actual_native_parent')
ck(owner['K5_derivative_error_bound'] == review['derivative_error_bound'] == 524288, 'same_derivative_error_bound')
ck(owner['complete_K5_derivative_debit'] == review['derivative_error_budget'] == '4338448/11', 'same_full_derivative_debit')
for of,rf in (('parent_physical_denominator_digits','next_parent_physical_denominator_digits'),
              ('parent_original_H_denominator_digits','next_parent_original_H_denominator_digits')):
    ck(owner[of] == review[rf], 'same_full_denominator_'+of)
ck(owner['parent_level_contains_zero'] and review['same_T0_parent_level_contains_zero'], 'unresolved_parent_level_preserved')
for field in ('original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed','literal_N_changed'):
    ck(owner[field] is False and review[field] is False, 'no_overclaim_'+field)
ck(owner['all_fifteen_allowances_retained'] and review['all_fifteen_allowances_retained'], 'all_fifteen_allowances_preserved')
ck(owner['integral_terms'] == 12 and review['intermediate_signed_errors_cancelled'] == 4, 'complete_integrals_and_correct_cancellation_count')
ck(owner['verified_metric_delta'] == 0, 'formal_milestone_delta_zero')
out = {'scope':'comparison of independent conditional finite certificates; no infinite or Lean verification',
       'program_sha256':sha(Path(__file__)), 'owner_result_sha256':sha(ROOT/'twelve_integral_return.json'),
       'review_result_sha256':sha(HERE/'independent_sixth.json'),
       'checks':checks,'total_assertions':len(checks),
       'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}
(HERE/'compare_sixth.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'total_assertions':len(checks),'scope':out['scope']},indent=2))
