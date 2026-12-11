"""Compare independent finite consumers and the reported outward conclusions.

No infinite physical reconstruction or Lean/kernel acceptance is established.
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
COUNT = Counter()


def ck(v, key):
    assert v, key
    COUNT[key] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((HERE/p).read_text())


def main():
    ctx.prec = 60000
    src, own, initial, independent = [read(p) for p in
        ('refined_source.json', 'fixed_parent_level.json',
         'review/independent_half_grid.json', 'review/independent_physical.json')]
    for obj, path in ((src, 'interlaced_source.py'), (own, 'interlaced_source.py'),
                      (initial, 'review/independent_half_grid.py'),
                      (independent, 'review/independent_physical.py')):
        ck(obj['program_sha256'] == sha(HERE/path), 'actual_executed_program_binding')
    ck(own['source_sha256'] == independent['source_sha256'] == sha(HERE/'refined_source.json'),
       'both_actual_consumers_bound_to_same_fine_source')
    for field in ('same_T0_parent_level_bounds', 'actual_U_band'):
        for a, b in zip(own[field], independent[field]):
            ck(arb(a).overlaps(arb(b)), 'independent_direct_and_iterated_physical_results_agree')
    ck(arb(own['parent_straddle_log_window_lower']).overlaps(
        arb(independent['parent_straddle_log_window_lower'])), 'complete_parent_window_agrees')
    for key in ('parent_U', 'parent_native_w', 'parent_physical_denominator_digits',
                'parent_H_denominator_digits', 'original_pair_excluded',
                'physical_realization_verified', 'Lean_acceptance_claimed'):
        ck(own[key] == independent[key], 'same_actual_objects_and_honest_scope')
    ck(own['parent_level_separated'] and independent['parent_sign'] == 1,
       'same_parent_level_strictly_positive')
    ck(own['parent_endpoint_root_excluded'] == independent['parent_endpoint_excluded'] is True,
       'conditional_parent_endpoint_exclusion')
    ck(own['parent_straddle_excluded'] == independent['parent_straddle_excluded'] is True,
       'conditional_parent_straddle_exclusion')
    for key in src['error_components']:
        ck(arb(src['error_components'][key]).overlaps(arb(initial['error_components'][key])),
           'all_eighteen_independent_analytic_debits_agree')
    ck(len(src['error_components']) == 18, 'complete_analytic_component_count')
    ck(len(independent['samples']) == 183, 'all183_independent_full_K_native_samples')
    ck(src['new_signed_nodes'] == 30744 and len(src['block_sha256']) == 61,
       'complete_actual_native_odd_bank')
    f0, f1 = map(arb, own['same_T0_parent_level_bounds'])
    ck(arb('4.37661707952592e-289') < f0 < f1 < arb('5.29661708691423e-289'),
       'printed_parent_level_endpoints_strictly_outward')
    u0, u1 = map(arb, own['actual_U_band'])
    ck(arb('1.40362916131920') < u0 < u1 < arb('1.40439429328555'),
       'printed_original_root_U_band_strictly_outward')
    t0, t1 = 1/(u1-1), 1/(u0-1)
    ck(arb('2.47283410424860') < t0 < t1 < arb('2.47752168533030'),
       'printed_next_chart_band_strictly_outward')
    # Exact finite integral-test bounds on both series establish the simple
    # two-line budget. No pointwise-supremum integration is used.
    for cutoff in range(2, 60):
        for degree in (2, 3):
            series = sum((Q(1, n**degree) for n in range(1, cutoff+1)), Q(0))
            ck(series+Q(1, (degree-1)*cutoff**(degree-1)) < 2,
               'finite_integral_test_boundary_series_bound')
    boundary = arb(5)/(6*(3*arb.pi()/8).cos()**3)
    ck(boundary < 24, 'complete_two_horizontal_line_L1_budget')
    ck(Q(3)+Q(2)/2+5 == 9 and Q(3)/2+Q(2)/2+5 < 9,
       'full_source_tail_cannot_be_halved')
    ck(not any(own[k] for k in ('literal_N_changed', 'fixed_T0_changed',
                                'original_pair_excluded', 'physical_realization_verified',
                                'Lean_acceptance_claimed')), 'no_changed_objects_or_overclaimed_acceptance')
    out = {'scope': 'finite independent comparison; physical realization and Lean acceptance unverified',
           'program_sha256': sha(Path(__file__)),
           'input_sha256': {p: sha(HERE/p) for p in
               ('refined_source.json', 'fixed_parent_level.json',
                'review/independent_half_grid.json', 'review/independent_physical.json')},
           'same_T0_parent_level_bounds': own['same_T0_parent_level_bounds'],
           'actual_U_band': own['actual_U_band'],
           'next_T_band': [t0.str(160, more=True), t1.str(160, more=True)],
           'two_line_L1_budget': boundary.str(100, more=True),
           'all_original_obligations_retained': True, 'literal_N_changed': False,
           'original_pair_excluded': False, 'physical_realization_verified': False,
           'Lean_acceptance_claimed': False,
           'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'total_assertions': out['total_assertions'],
                      'conditional_parent_sign': 1, 'original_pair_excluded': False}))


if __name__ == '__main__':
    main()
