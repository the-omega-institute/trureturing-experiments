"""Compare sealed independent acquisition with the complete original consumer.

This binds reproducible finite evidence, not a Lean or physical acceptance.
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
C = Counter()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((HERE/p).read_text())
def ck(v, label):
    assert v, label
    C[label] += 1
def st(v): return v.str(180, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def main():
    ctx.prec = 60000
    node, src, out, rev = [read(p) for p in (
        'acquired_node.json', 'refined_source.json', 'fixed_parent_level.json',
        'review/independent_one_node.json')]
    prior = json.loads((ROOT/'r663/refined_source.json').read_text())
    ck(out['program_sha256'] == node['program_sha256'] == src['program_sha256'] ==
       sha(HERE/'acquire_one_node.py'), 'owner_program_bound')
    ck(rev['program_sha256'] == sha(HERE/'review/independent_one_node.py'),
       'independent_program_bound')
    ck(rev['owner_r665_outputs_read'] is False, 'independent_output_sealed')
    ck(out['new_complete_source_sha256'] == sha(HERE/'refined_source.json') and
       src['acquisition_sha256'] == sha(HERE/'acquired_node.json'), 'current_source_bound')
    for p, h in out['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'fixed_owner_inputs_including_paired_transitive_source')
    ck(node['paired_scalar_source_sha256'] == out['dependency_sha256']['r501/review/scalar_flatten.py'],
       'paired_transitive_scalar_source_bound')
    for p, h in rev['dependency_sha256'].items():
        ck(sha(ROOT/p) == h, 'fixed_independent_inputs')
        if p in out['dependency_sha256']:
            ck(out['dependency_sha256'][p] == h, 'same_owner_and_independent_inputs')
    ck((node['K_bits'], node['j'], node['coordinate'], node['weight']) ==
       (488, rev['j'], rev['coordinate'], rev['weight']) ==
       (488, 2355, '2355/360', '1/360'), 'same_literal_signed_node')
    ck(arb(node['weighted_value']).overlaps(arb(rev['correction'])) and
       abs(arb(node['weighted_value'])-arb(rev['correction'])) < arb('1e-1290'),
       'accelerated_full_finite_sum_matches_independent_twelve_terms')
    for key in ('finite_grid', 'complete_source', 'analytic_radius'):
        ck(arb(src[key]).overlaps(arb(rev[key])), 'complete_source_agreement')
    ck(arb(node['new_complete_half_line']).overlaps(arb(rev['new_tail'])),
       'same_complete_remaining_half_line')
    ck(len(src['error_components']) == len(rev['error_components']) == 20,
       'all_twenty_allowances_on_both_paths')
    for k, v in src['error_components'].items():
        ck(arb(v) > 0 and arb(v).overlaps(arb(rev['error_components'][k])),
           'complete_positive_analytic_component_agreement')
        if k != 'second_odd_right':
            ck(v == rev['error_components'][k] == prior['error_components'][k],
               'other_nineteen_strings_identical')
    ck(src['reverse_conversion_explicit_radius'] == rev['reverse_conversion_explicit_radius'] ==
       prior['reverse_conversion_explicit_radius'], 'full_reverse_conversion_metadata_retained')
    ck(src['reconstructed_R630_parts']['baseline_reverse_conversion_allowance'] ==
       prior['reconstructed_R630_parts']['baseline_reverse_conversion_allowance'],
       'actual_reverse_conversion_leaf_retained_inside_finite_source')
    ck(arb(src['finite_grid']).rad() >= arb(prior['finite_grid']).rad(),
       'inherited_finite_radius_not_subtracted')
    for k in ('parent_level_bounds', 'actual_V14_band'):
        for a, b in zip(out[k], rev[k]):
            ck(arb(a).overlaps(arb(b)), 'original_parent_and_root_band_agreement')
    ck(out['parent_sign'] == rev['parent_sign'] == -1 and
       out['parent_straddle_excluded'] and rev['parent_straddle_excluded'],
       'conditional_signed_parent_and_straddle_agreement')
    ck(arb(out['parent_straddle_log_magnitude_upper']) < arb('681') <
       arb('3.57909917052140e4094') < arb(out['parent_straddle_log_window_lower']),
       'full_original_denominator_straddle_margin')
    vl, vu = map(arb, out['actual_V14_band'])
    ck(36 < vl < vu < arb('221.046919550555'), 'same_original_pair_entirely_above_parent')
    ck(out['actual_same_root_side_of_parent'] == 1 and rev['same_root_side'] == 'both_roots_above_36',
       'actual_same_pair_common_side_on_both_paths')
    low, high = 1/(vu-36), 1/(vl-36)
    L, U = Q('0.00555287495485635'), Q('16.6145805733768')
    ck(ab(L) < low < high < ab(U), 'outward_next_reciprocal_chart')
    ck(2795911*29675-77057*1076718 == -1, 'negative_next_physical_orientation')
    for x in (L, (L+U)/2, U):
        v = 36+1/x
        ck(Q(569074*v+161431, 2768313*v+785296) ==
           Q(20648095*x+569074, 100444564*x+2768313), 'same_native_original_chart')
    for owner_endpoint, review_endpoint in zip((low,high), rev['actual_V15_band']):
        ck(owner_endpoint.overlaps(arb(review_endpoint)), 'next_actual_same_pair_band_agreement')
    ck(rev['next_physical_orientation'] == -1 and rev['next_complete_return_integrals_required'] == 30
       and rev['next_raw_offsets_required'] == 14, 'same_complete_next_return_obligations')
    ck(out['necessary_gap_log_lower'] == rev['necessary_gap_log_lower'] and
       arb(out['necessary_gap_log_lower']) > arb('3.57218044054884e4094'), 'same_inherited_complete_gap_barrier')
    for d in (out, rev, src):
        ck(not d['original_pair_excluded'] and not d['physical_realization_verified'] and
           not d['Lean_acceptance_claimed'] and not d['literal_N_changed'] and
           not d['fixed_T0_changed'], 'no_formal_or_original_pair_overclaim')
    result = {
        'scope': 'comparison of two independently authored finite enclosures',
        'program_sha256': sha(Path(__file__)),
        'dependency_sha256': {p: sha(HERE/p) for p in (
            'acquire_one_node.py', 'acquired_node.json', 'refined_source.json',
            'fixed_parent_level.json', 'review/independent_one_node.py',
            'review/independent_one_node.json')},
        'conditional_parent_sign': -1, 'conditional_parent_straddle_excluded': True,
        'next_V15_outward_band': [str(L), str(U)],
        'next_V15_inner_bounds': [st(low.lower()), st(high.upper())],
        'next_t_numerator': [2795911, 77057],
        'next_A_coefficient_pairs': [[1076718, 2795911], [29675, 77057]],
        'next_physical_orientation': -1, 'next_return_integrals_required': 30,
        'next_return_raw_offsets_required': 14,
        'next_complete_return_established': False,
        'original_pair_excluded': False, 'physical_realization_verified': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(C), 'total_assertions': sum(C.values()),
        'total_executed_overlapping_assertions':
            out['total_assertions']+rev['total_assertions']+sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in (
        'conditional_parent_sign', 'next_V15_outward_band', 'total_assertions',
        'total_executed_overlapping_assertions')}, indent=2))

if __name__ == '__main__': main()
