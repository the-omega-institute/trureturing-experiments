"""Bind two finite implementations and preserve conservative outer enclosures.

This comparison certifies no infinite physical representation or Lean theorem.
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
ROOT = HERE.parent.parent
C = Counter()


def ck(v, label):
    assert v, label
    C[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(x): return x.str(180, more=True)


def main():
    ctx.prec = 60000
    p = read('r686/fixed_parent_level.json')
    a = read('r686/acquired_nodes.json')
    s = read('r686/refined_source.json')
    i = read('r686/review/independent_r686.json')
    old = read('r684/refined_source.json')
    key = 'omitted_r606_cutoff_increment'
    ck(sha(HERE/'independent_r686.py') ==
       '2b513f870b433779a8d7ec6217df8aea166675837924c6685cddbef94f9410d7',
       'sealed_independent_implementation')
    for output, prog in ((p, 'r686/acquire_difference_nodes.py'),
                         (a, 'r686/acquire_difference_nodes.py'),
                         (s, 'r686/acquire_difference_nodes.py'),
                         (i, 'r686/review/independent_r686.py')):
        ck(output['program_sha256'] == sha(ROOT/prog), 'current_program_binding')
    for output in (p, i):
        for path, digest in output['dependency_sha256'].items():
            ck(sha(ROOT/path) == digest, 'fixed_dependency_binding')
    ck(p['new_complete_source_sha256'] == sha(ROOT/'r686/refined_source.json'),
       'current_complete_source_binding')
    ck(s['acquisition_sha256'] == sha(ROOT/'r686/acquired_nodes.json'),
       'current_acquisition_binding')
    ck(i['owner_r686_outputs_read'] is False and i['code_sealed_before_current_owner_outputs'],
       'independent_input_boundary_recorded')
    ck(a['old_bits'] == i['old_bits'] == 448 and a['new_bits'] == i['new_bits'] == 456,
       'same_actual_historical_cutoffs')
    ck([n['j'] for n in a['nodes']] == i['grid_js'] == [-27567, -27566],
       'exact_two_nodes_no_reacquisition')
    for node in a['nodes']:
        j = node['j']
        ck(Q(node['coordinate']) == Q(j, 90) and node['weight'] == '1/360',
           'historical_coordinate_and_current_weight_once')
        ck(arb(node['weighted_value']).overlaps(arb(node['seven_jet_value'])),
           'both_producer_finite_node_evaluators')
    ck(arb(a['weighted_value']).overlaps(arb(i['correction'])),
       'independent_actual_signed_sum')
    for field in ('C2', 'C3'):
        ck(a[field] == i[field], 'independent_exact_all_prefix_budget')
    ck(a['complete_rational_mean'] == i['rational_mean'] and Q(i['rational_mean']) > 0,
       'complete_nonzero_rational_mean')
    ck(arb(a['new_complete_tail']).overlaps(arb(i['new_tail'])) and
       arb(a['new_complete_tail']) < arb('8.65819267221798e-296'),
       'independent_complete_strict_halfline_tail')
    ck(a['remaining_indices'] == i['remaining_historical_indices'] == 'j>-27566',
       'complete_remaining_halfline')
    ck(len(s['error_components']) == len(i['error_components']) == 20,
       'all_twenty_components')
    for k, v in s['error_components'].items():
        ck(arb(v) > 0, 'every_positive_allowance_retained')
        ck(v == i['error_components'][k], 'independent_component_strings_match')
        if k != key:
            ck(v == old['error_components'][k], 'other_nineteen_byte_exact')
    for field in ('reconstructed_R630_parts', 'reconstruction_stages',
                  'reverse_conversion_explicit_radius', 'full_infinite_source_tail_retained',
                  'literal_N_changed', 'fixed_T0_changed', 'old_coarse_complete_source_unioned_into_fine'):
        ck(s[field] == old[field], 'all_finite_leaves_and_physical_boundaries_retained')
    ck(arb(s['finite_grid']).rad() >= arb(old['finite_grid']).rad(),
       'inherited_finite_radius_preserved')
    ck(arb(s['finite_grid']).contains(arb(i['finite_grid'])) and
       arb(s['complete_source']).contains(arb(i['complete_source'])),
       'producer_conservative_outer_serialization_contains_independent')
    ck(arb(s['analytic_radius']).overlaps(arb(i['analytic_radius'])),
       'same_complete_analytic_radius')
    ck(p['parent_native_w'] == i['parent_native_w'] == '31460501/153042511',
       'same_original_physical_parent')
    ck(p['parent_physical_denominator_digits'] == i['physical_denominator_digits'] == 1464 and
       p['parent_original_H_denominator_digits'] == i['original_H_denominator_digits'] == 4099,
       'both_full_original_denominators')
    for lo, hi in (p['parent_level_bounds'], i['parent_level_bounds']):
        ck(arb(lo) < arb(hi) < 0, 'complete_parent_strictly_negative')
    ck(arb(p['parent_level_bounds'][0]) < arb(i['parent_level_bounds'][0]) and
       arb(i['parent_level_bounds'][1]) < arb(p['parent_level_bounds'][1]),
       'conservative_parent_interval_contains_independent')
    for pf, inf in (('actual_original_t_band', 'same_original_t_band'),
                    ('actual_shift54_return_band', 'same_original_v_band'),
                    ('licensed_next_shift55_band', 'next_shift55_root_band')):
        pl, pu = map(arb, p[pf])
        il, iu = map(arb, i[inf])
        ck(0 < pl < il < iu < pu, 'complete_same_pair_outer_band_preserved')
    ck(arb(p['actual_shift54_return_band'][1]) < 1,
       'entire_original_pair_below_parent_independent_of_parent_sign')
    ck(p['parent_sign'] == i['parent_sign'] == -1 and
       p['parent_straddle_excluded'] and i['parent_straddle_excluded'],
       'both_conditional_parent_tests_agree')
    ck(p['necessary_gap_log_lower'] == i['necessary_gap_log_lower'] and
       arb(p['necessary_gap_log_lower']) > arb('3.57218044054884e4094'),
       'stronger_inherited_gap_barrier_retained')
    for output in (p, i):
        for field in ('physical_realization_verified', 'original_pair_excluded',
                      'Lean_acceptance_claimed', 'verified_metric_delta'):
            ck(not output[field], 'no_infinite_physical_or_kernel_upgrade')
    out = {'scope': 'bounded independent finite comparison with conservative outer bands',
           'program_sha256': sha(Path(__file__)),
           'producer_program_sha256': p['program_sha256'],
           'independent_program_sha256': i['program_sha256'],
           'parent_level_bounds': p['parent_level_bounds'],
           'actual_shift54_return_band': p['actual_shift54_return_band'],
           'licensed_next_shift55_band': p['licensed_next_shift55_band'],
           'physical_realization_verified': False, 'original_pair_excluded': False,
           'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
           'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_r686.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'total_assertions': out['total_assertions'],
                      'parent_upper': st(arb(p['parent_level_bounds'][1])),
                      'next_band': [arb(x).str(45, more=True) for x in p['licensed_next_shift55_band']]}, indent=2))


if __name__ == '__main__': main()
