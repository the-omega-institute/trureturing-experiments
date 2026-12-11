"""Compare complete conditional shift47 evidence and the unsigned next batch.

Requires Python >=3.12 and python-flint. All physical realization and AC
supplier hypotheses remain conditional; these finite checks are not Lean.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
SEALED = 'a7913357725fb3c076b6d0b540b80fcb8de4f43c167793262ad5972e86da4348'
PROPOSAL = '9a86060513af1ee16b2fe40c3102309bed9026427d784d749a04e0cd4f9191ba'

def ck(v, key):
    assert v, key
    COUNTS[key] += 1

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    return json.loads(p.read_text())

def st(x):
    return x.str(180, more=True)

def ab(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator

def main():
    ctx.prec = 60000
    files = ['shift47_return.py', 'shift47_return.json',
             'review/independent_shift47.py', 'review/independent_shifted_return.json',
             'review/independent_next_proposal.py', 'review/independent_next_proposal.json']
    own, rev, proposal = [read(HERE / p) for p in (files[1], files[3], files[5])]
    ck(own['program_sha256'] == sha(HERE / files[0]), 'current_producer_bound')
    ck(rev['program_sha256'] == sha(HERE / files[2]) == SEALED,
       'independent_program_sealed_before_current_outputs')
    ck(not rev['owner_r671_outputs_read'], 'independent_blind_production')
    ck(proposal['program_sha256'] == sha(HERE / files[4]) == PROPOSAL,
       'independent_next_batch_program_bound')
    for data in (own, rev, proposal):
        for path, digest in data['dependency_sha256'].items():
            ck(sha(ROOT / path) == digest, 'all_actual_input_bytes_unchanged')
    for path in own['dependency_sha256'].keys() & rev['dependency_sha256'].keys():
        ck(own['dependency_sha256'][path] == rev['dependency_sha256'][path],
           'same_shared_exact_inputs')
    src = read(ROOT / 'r670/refined_source.json')
    ck(len(src['error_components']) == 20, 'twenty_complete_analytic_allowances')
    for v in src['error_components'].values():
        ck(arb(v) > 0, 'every_analytic_allowance_positive')
    ck(hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest()
       == own['error_components_sha256']
       == '282b2a22166cce32767f826cba62f1d1a3f8f2290ae926d39306686cced7b751',
       'all_twenty_R670_allowance_strings_bound')
    ck(src['full_infinite_source_tail_retained'] and
       'baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],
       'infinite_and_actual_reverse_conversion_uncertainty_retained')
    ck((src['K_bits'], src['B_bits'], src['h'], src['strip_half_width'])
       == (496, 512, '1/360', '3*pi/8'), 'same_full_source')
    ck(own['saved_outward_endpoint_union_retained'], 'both_outward_endpoint_paths_retained')
    for a, b in zip(own['actual_shifted_return_band'], rev['actual_root_v_band']):
        ck(abs(arb(a) - arb(b)) < arb('1e-175'), 'directed_endpoint_consistency_not_equality')
    ck(own['safe_shifted_return_band'] == rev['safe_v_band'], 'same_exact_safe_rectangle')
    for a, b in [('sharp_joint_lambda_coefficient', 'sharp_joint_lambda_coefficient'),
                 ('literal_N_tail_upper', 'literal_N_tail_upper'),
                 ('necessary_gap_log_lower', 'current_necessary_gap_log_lower'),
                 ('retained_necessary_gap_log_lower', 'inherited_necessary_gap_log_lower')]:
        ck(arb(own[a]).overlaps(arb(rev[b])), 'same_complete_conditional_bound')
    ck(arb(own['finite_joint_debit']) < arb(rev['complete_integer_debit']),
       'independent_integer_majorant_is_validly_larger')
    ck(arb(own['necessary_gap_log_lower']) > arb('2.06599313508855e4093') and
       arb(own['retained_necessary_gap_log_lower']) > arb('3.57218044054884e4094') and
       arb(own['necessary_gap_log_lower']) < arb(own['retained_necessary_gap_log_lower']),
       'stronger_inherited_gap_bound_retained')
    ck(own['numerator_chain'] == rev['numerator_pairs'], 'complete_actual_affine_chain')
    ck(rev['whole_rectangle_signchange'] == [False]*13 + [True],
       'complete_last_kernel_split_required')
    ck(own['complete_K47_derivative_debit'] == rev['complete_derivative_debit']
       == '61572651156159/2' and
       own['K47_derivative_error_bound'] == rev['derivative_error_bound'] == 2**45,
       'complete_actual_supplier_derivative_debit')
    for data in (own, rev):
        ck((data['integral_terms'], data['raw_offsets'], data['physical_orientation'])
           == (30, 14, -1), 'complete_return_with_negative_physical_orientation')
        ck(not any(data[k] for k in ('literal_N_changed', 'fixed_T0_changed',
               'physical_realization_verified', 'original_pair_excluded',
               'Lean_acceptance_claimed')), 'all_unproved_bridges_remain_explicit')
    ck(own['next_parent_native_w'] == rev['next_parent_native_w']
       == '27476983/133664320', 'same_original_physical_next_parent')
    ck((own['parent_physical_denominator_digits'], own['parent_original_H_denominator_digits'])
       == (1464, 4098), 'both_full_physical_denominator_sizes')
    lo, hi = map(arb, own['parent_level_bounds'])
    ck(lo < 0 < hi and own['parent_level_contains_zero'], 'next_parent_remains_unresolved')
    for a, b in zip(own['parent_level_bounds'], proposal['original_parent_level']):
        ck(arb(a).overlaps(arb(b)), 'independent_original_parent_reproduction')
    full = arb(own['single_radius_separation_threshold'])
    half = arb(own['insufficient_legacy_half_upper_threshold'])
    ck(full.overlaps(hi) and full.overlaps(arb(proposal['sufficient_zero_shift_radius_saving']))
       and proposal['producer_scalar_field_is_full_upper'], 'full_positive_upper_is_sufficient_saving')
    ck((2*half-full).contains(0) and half < full,
       'half_upper_is_not_a_sufficient_radius_saving')
    one_saving = arb(proposal['potential_radius_reduction'])
    ck(half < one_saving < full and arb(proposal['zero_signed_shift_prospective_upper']) > 0,
       'actual_one_node_counterexample_to_half_threshold')
    batch = proposal['first_radius_only_sufficient_prefix']
    ck(batch['number_of_nodes'] == 4 and proposal['grid_j'] == -27054 and batch['last_j'] == -27051,
       'smallest_tested_historical_prefix_requires_four_nodes')
    ck(arb(batch['complete_tail']) < arb('1.12764929136011e-296') and
       arb(batch['potential_radius_saving']) > full and arb(batch['zero_shift_upper']) < 0,
       'whole_unsigned_four_node_tail_satisfies_full_threshold')
    ck(proposal['prior_R670_actual_parent_negative_preserved'],
       'prior_complete_signed_result_survives_threshold_correction')
    ck((proposal['old_bits'], proposal['new_bits'], proposal['old_last_j'], proposal['actual_weight'])
       == (440, 448, -27055, '1/360'), 'same_actual_historical_integrand_and_current_weight')
    ck(not any(proposal[k] for k in ('signed_value_acquired', 'original_pair_excluded',
           'physical_realization_verified', 'Lean_acceptance_claimed')),
       'next_batch_proposal_is_unsigned_and_conditional')
    out = {'scope': 'complete conditional shift47 comparison and corrected unsigned next batch',
           'program_sha256': sha(Path(__file__)),
           'dependency_sha256': {p: sha(HERE/p) for p in files},
           'safe_current_gap_log_lower': '2.06599313508855e4093',
           'retained_gap_log_lower': '3.57218044054884e4094',
           'full_radius_saving_threshold': st(full),
           'one_node_insufficient': True, 'next_unsigned_batch': batch,
           'all_twenty_allowances_retained': True, 'original_pair_excluded': False,
           'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
           'verified_metric_delta': 0, 'assertions': dict(COUNTS),
           'total_assertions': sum(COUNTS.values()),
           'total_executed_overlapping_assertions': sum(COUNTS.values()) +
              sum(x['total_assertions'] for x in (own, rev, proposal))}
    (HERE / 'comparison_and_next.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('next_unsigned_batch', 'total_assertions',
          'total_executed_overlapping_assertions')}, indent=2))

if __name__ == '__main__':
    main()
