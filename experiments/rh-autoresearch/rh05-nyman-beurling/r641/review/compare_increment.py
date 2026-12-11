"""Compare the independently executed seven-jet acquisition with the owner.

Uniform strip and right-grid bounds are reconstructed independently.
No infinite physical realization or Lean acceptance is established.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()


def ck(x, label):
    assert x, label
    COUNT[label] += 1


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads((ROOT/p).read_text())


def st(x, n=180):
    return x.str(n, more=True)


def compare_ball(x, y, label):
    ck(arb(x).overlaps(arb(y)), label)


def main():
    ctx.prec = 3072
    own = read('r641/refined_source.json')
    physical = read('r641/fixed_parent_level.json')
    independent = read('r641/review/independent_increment.json')
    old = read('r640/refined_source.json')
    src, other = independent['source'], independent['consumer']
    ck(independent['review_derived_and_executed_before_owner_read'], 'prior_blind_execution_attested')
    ck(independent['program_sha256'] == sha(HERE/'independent_increment.py'), 'independent_program_binding')
    ck(own['program_sha256'] == sha(ROOT/'r641/cutoff_source_acquisition.py'), 'actual_owner_program_binding')
    ck(physical['program_sha256'] == own['program_sha256'] and physical['source_sha256'] == sha(ROOT/'r641/refined_source.json'), 'actual_physical_source_binding')
    for output in (own, physical, independent):
        deps = output.get('dependency_sha256', output.get('supplier_sha256', {}))
        for p, value in deps.items():
            ck(sha(ROOT/p) == value, 'all_bound_actual_dependencies')
    ck(own['previous_source_sha256'] == src['old_source_sha256'] == sha(ROOT/'r640/refined_source.json'), 'same_complete_prior_source')
    ck(own['input_sha256'] == src['input_sha256'] == old['input_sha256'] == sha(ROOT/'r519/input.json'), 'same_actual_original_input')
    for key in ('K_bits', 'B_bits', 'left', 'old_left', 'last_j', 'source_prefix_budget_bits', 'source_interval_prefix_factor'):
        ck(own[key] == src[key], 'same_full_acquisition_parameters')
    ck((own['old_K_bits'], own['K_bits'], own['B_bits'], own['left'], own['last_j']) == (480, 488, 504, 30156, -29705), 'literal_power_of_two_cutoffs_and_minimal_endpoints')
    stages = {'new_cutoff_left_extension': 'left', 'new_cutoff_increment': 'increment'}
    owner_rows = {(stages[row['stage']], row['j']): row for row in own['selected_nodes']}
    review_rows = {(row['kind'], row['j']): row for row in src['selected_nodes']}
    ck(owner_rows.keys() == review_rows.keys() and len(owner_rows) == 452, 'all_452_original_grid_nodes_identical')
    ck(sorted(j for kind, j in review_rows if kind == 'left') == list(range(-30156, -29845)), 'new_K_left_nodes_exactly_once')
    ck(sorted(j for kind, j in review_rows if kind == 'increment') == list(range(-29845, -29705+1)), 'new_minus_old_nodes_exactly_once')
    for index in owner_rows:
        owner, reviewer = arb(owner_rows[index]['value']), arb(review_rows[index]['value'])
        ck(owner.overlaps(reviewer), 'all_native_signed_nodes_independently_overlap')
        ck(abs(owner-reviewer) < arb('1e-450'), 'all_native_signed_node_difference_bounds')
        ck(owner.rad() < arb('1e-500') and reviewer.rad() < arb('1e-500'), 'all_serialized_node_radii_small')
    for stage, kind in stages.items():
        compare_ball(own['parts'][stage], src['parts'][kind], 'both_independent_signed_block_totals')
        review_sum = sum((arb(row['value']) for (tag, _), row in review_rows.items() if tag == kind), arb(0))/90
        compare_ball(st(review_sum, 650), src['parts'][kind], 'independent_literal_h_weighted_block_sum')
    for key in ('correction', 'finite_grid', 'raw_finite_radius', 'analytic_radius', 'complete_source'):
        compare_ball(own[key], src[key], 'same_complete_source_and_radii')
    ck(own['error_components'] == src['error_components'], 'all_sixteen_independently_recomputed_error_strings_byte_exact')
    ck(len(own['error_components']) == 16 and all(arb(v) > 0 for v in own['error_components'].values()), 'all_sixteen_errors_positive')
    for key, value in old['error_components'].items():
        if key not in ('left', 'source'):
            ck(own['error_components'][key] == value, 'all_thirteen_untargeted_errors_byte_exact')
    ck(own['reverse_conversion_explicit_radius'] == src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'], 'unchanged_reverse_conversion_allowance')
    ck(arb(own['raw_finite_radius']) >= arb(old['raw_finite_radius']), 'inherited_finite_radius_retained')
    ck(arb(old['complete_source']).contains(arb(own['complete_source'])), 'nested_owner_complete_source')
    h, strip = arb(1)/90, 3*arb.pi()/8
    boundary = (arb(5)/6)/strip.cos()**3
    discretization = arb(24)/((2*arb.pi()*strip/h).exp()-1)
    ck(boundary < 24, 'complete_strip_boundary_factor_less_than_24')
    ck(arb(own['error_components']['discretization']).contains(discretization), 'actual_uniform_discretization_recomputed')
    T = (588*h).exp()
    right = 5*(-T).exp()*(T*T+2*T+2)/(48*(1-(-T).exp())**2)
    ck(T > 3, 'uniform_right_preceding_cell_domain')
    ck(arb(own['error_components']['right']).contains(right), 'complete_uniform_right_bound_with_5_over_48')
    for n in range(1, 50):
        for t in (Q(1, 7), Q(1), Q(15, 2)):
            ck(2*t+Q(2, n)-n*(t*t+2*t/n+Q(2, n*n)) == -n*t*t, 'exact_complete_tail_primitive_derivative')
    ctx.prec = 60000
    for key in ('parent_native_w', 'parent_S', 'sign', 'physical_denominator_digits', 'original_H_denominator_digits'):
        ck(physical[key] == other[key], 'same_literal_physical_parent_and_sign')
    for key in ('level_bounds',):
        for owner, review in zip(physical[key], other[key]):
            compare_ball(owner, review, 'same_directed_parent_level_endpoints')
    for owner, review in zip(physical['S_strip'], other['S_band']):
        compare_ball(owner, review, 'same_directed_S_band_endpoints')
    for owner, review in (('transport_allowance', 'transport_allowance'), ('complete_Green_allowance', 'Green_allowance'), ('parent_straddle_log_window_lower', 'parent_straddle_log_window_lower'), ('actual_negative_log_inverse_upper', 'negative_log_inverse_upper'), ('inherited_gap_log_lower', 'inherited_gap_log_lower')):
        compare_ball(physical[owner], other[review], 'same_complete_physical_suppliers_and_windows')
    ck(physical['sign'] == 'negative' and arb(physical['level_bounds'][1]) < 0, 'complete_same_fixed_level_strictly_negative')
    ck(arb(physical['actual_negative_log_inverse_upper']) < arb(physical['parent_straddle_log_window_lower']), 'negative_level_separates_complete_exponential_window')
    ck(physical['parent_endpoint_roots_conditionally_excluded'] and physical['parent_strict_straddles_conditionally_excluded'] and other['parent_endpoint_and_straddle_conditionally_excluded'], 'both_endpoint_and_straddle_exclusions_conditional')
    ck(arb(physical['S_strip'][0]) > arb(35)/3, 'both_original_roots_above_same_parent_S')
    for key in ('literal_N_changed', 'fixed_T0_changed', 'physical_realization_verified', 'Lean_acceptance_claimed', 'original_pair_excluded'):
        ck(not physical[key], 'unchanged_original_problem_and_honest_open_boundaries')
    ck(physical['same_side_pairs_unresolved'] and physical['verified_metric_delta'] == 0, 'no_original_pair_exclusion_or_new_verified_milestone')
    spec = spec_from_file_location('r641_reconsume', HERE/'independent_increment.py')
    checker = module_from_spec(spec)
    spec.loader.exec_module(checker)
    rebuilt = checker.consume(own)
    for owner, review in zip(physical['level_bounds'], rebuilt['level_bounds']):
        compare_ball(owner, review, 'owner_source_reconsumed_with_full_union_and_max_Green')
    for owner, review in zip(physical['S_strip'], rebuilt['S_band']):
        compare_ball(owner, review, 'owner_source_reconsumed_native_S_band')
    ck(rebuilt['parent_endpoint_and_straddle_conditionally_excluded'] and not rebuilt['original_pair_excluded'], 'reconsumed_exclusion_scope_exact')
    out = {'program_sha256': sha(Path(__file__)),
        'input_sha256': {p: sha(ROOT/p) for p in ('r641/cutoff_source_acquisition.py', 'r641/refined_source.json', 'r641/fixed_parent_level.json', 'r641/review/independent_increment.py', 'r641/review/independent_increment.json')},
        'strip_boundary_factor': st(boundary), 'uniform_discretization': st(discretization),
        'complete_uniform_right_bound': st(right),
        'all_452_nodes_compared': True, 'all_sixteen_debits_byte_exact': True,
        'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
        'independent_reconsumption_assertions': dict(checker.COUNT),
        'independent_reconsumption_total': sum(checker.COUNT.values()),
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False}
    (HERE/'compare_increment.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'total_assertions': out['total_assertions'], 'independent_reconsumption_total': out['independent_reconsumption_total'], 'strip_boundary_factor': out['strip_boundary_factor'], 'all_452_nodes_compared': True, 'all_sixteen_debits_byte_exact': True}, indent=2), flush=True)


if __name__ == '__main__':
    main()
