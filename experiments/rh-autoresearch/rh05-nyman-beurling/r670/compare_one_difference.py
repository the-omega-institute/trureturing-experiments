"""Bind both signed acquisitions, complete uncertainty and the next chart.

The exact chart comparison does not supply the unproved infinite physical
bridge or a new actual-supplier bound. No Lean acceptance is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
SEAL = 'd66da186aedadf13b5f2dad5d5dafd3e55e6b099b83842bc9cf1aa96f77f8d7d'

def ck(v, label):
    assert v, label
    C[label] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((HERE/p).read_text())
def st(v): return v.str(180, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def main():
    ctx.prec = 60000
    a, s, p, r = map(read, ('acquired_node.json', 'refined_source.json',
        'fixed_parent_level.json', 'review/independent_difference_node.json'))
    old = json.loads((ROOT/'r668/refined_source.json').read_text())
    ck(sha(HERE/'acquire_one_difference.py') == a['program_sha256'] ==
       s['program_sha256'] == p['program_sha256'], 'exact_producer_program_binding')
    ck(sha(HERE/'review/independent_difference_node.py') == r['program_sha256'] == SEAL,
       'independent_program_sealed_before_producer_reads')
    ck(sha(HERE/'acquired_node.json') == s['acquisition_sha256'] and
       sha(HERE/'refined_source.json') == p['new_complete_source_sha256'],
       'same_acquisition_source_and_physical_consumer')
    for data in (p, r):
        for path, digest in data['dependency_sha256'].items():
            ck(sha(ROOT/path) == digest, 'actual_unchanged_prior_inputs')
    ck(not r['owner_r670_outputs_read'], 'independent_production_did_not_read_current_owner')
    ck((a['j'], a['old_bits'], a['new_bits'], a['weight']) ==
       (r['j'], r['old_bits'], r['new_bits'], r['weight']) ==
       (-27055, 440, 448, '1/360'), 'same_actual_historical_difference_node')
    ck(arb(a['weighted_value']).overlaps(arb(r['correction'])), 'actual_signed_node_agrees')
    ck(arb(a['new_complete_tail']).overlaps(arb(r['new_tail'])), 'whole_strict_tail_agrees')
    ck(a['C2'] == r['C2'] and a['C3'] == r['C3'] and
       a['complete_rational_mean'] == r['rational_mean'], 'all_actual_prefix_budgets_and_mean_agree')
    ck(s['error_components'] == r['error_components'], 'all_twenty_allowances_byte_exact_between_producers')
    ck(len(s['error_components']) == 20, 'all_twenty_analytic_allowances')
    for key, value in old['error_components'].items():
        if key != 'omitted_r605_cutoff_increment':
            ck(s['error_components'][key] == value, 'other_nineteen_original_strings_byte_exact')
    for key in ('reconstructed_R630_parts', 'reconstruction_stages',
                'reverse_conversion_explicit_radius', 'full_infinite_source_tail_retained',
                'literal_N_changed', 'fixed_T0_changed'):
        ck(s[key] == old[key], 'every_inherited_finite_leaf_and_boundary_retained')
    ck('historical_integrand_K_bits' not in s and
       (s['historical_integrand_old_bits'], s['historical_integrand_new_bits']) == (440, 448),
       'historical_difference_metadata_not_previous_single_cutoff')
    ck(arb(s['finite_grid']).contains(arb(r['finite_grid'])) and
       arb(s['complete_source']).contains(arb(r['complete_source'])),
       'owner_outward_balls_contain_independent_results')
    fd = arb(s['finite_grid']).rad()-arb(r['finite_grid']).rad()
    sd = arb(s['complete_source']).rad()-arb(r['complete_source']).rad()
    ck(fd == arb(2)**(-1022) and sd == arb(2)**(-1004),
       'exact_binary_radius_granularity_difference')
    full_parent = arb(p['parent_level'])
    for b in r['parent_level_bounds']:
        ck(full_parent.contains(arb(b)), 'full_owner_parent_contains_independent_endpoint')
    ck(p['parent_sign'] == r['parent_sign'] == -1 and
       p['parent_straddle_excluded'] and r['parent_straddle_excluded'],
       'complete_conditional_parent_sign_and_straddle_agree')
    lo, hi = map(arb, p['actual_shift46_return_band'])
    rlo, rhi = map(arb, r['same_original_v_band'])
    ck(0 < lo < rlo < rhi < hi < 1, 'same_original_pair_common_side_both_computations')
    ck(p['necessary_gap_log_lower'] == r['necessary_gap_log_lower'],
       'same_stronger_inherited_original_gap_barrier')
    for data in (s, p, r):
        ck(not data.get('Lean_acceptance_claimed', False) and
           not data.get('physical_realization_verified', False) and
           not data.get('original_pair_excluded', False), 'no_unproved_acceptance_or_root_exclusion')
    next_lo, next_hi = lo/(1-lo), hi/(1-hi)
    ck(0 < next_lo < next_hi, 'next_same_original_shift47_band_positive')
    u, H, P46, P13, D46, D13 = sy.symbols('u H P46 P13 D46 D13')
    v = u/(1+u)
    A46 = lambda x: (1373468+3566481*H)*x+29675+77057*H
    A47 = (1403143+3643538*H)*u+29675+77057*H
    tt46 = (3566481*v+77057)/A46(v)
    tt47 = (3643538*u+77057)/A47
    ck(sy.cancel(tt46-tt47) == 0 and sy.cancel(sy.diff(tt47,u)+1/A47**2) == 0,
       'next_shift47_exact_t_chart_and_negative_orientation')
    x46 = (P46*v+P13)/(D46*v+D13)
    x47 = ((P46+P13)*u+P13)/((D46+D13)*u+D13)
    ck(sy.cancel(x46-x47) == 0, 'next_chart_uses_same_literal_original_physical_roots')
    ck(sy.cancel((1-v)/v-1/u) == 0, 'exact_shift47_without_fake_reciprocal_depth')
    ck(sy.cancel((1+u)*A46(v)-A47) == 0, 'next_full_physical_denominator_transport')
    ns = [(3643538, 77057), (1403143, 29675), (837252, 17707), (565891, 11968),
          (271361, 5739), (23169, 490), (16502, 349), (6667, 141), (3168, 67),
          (331, 7), (189, 4), (142, 3), (47, 1), (1, 0), (0, 1)]
    oldns = json.loads((ROOT/'r669/shifted_return.json').read_text())['numerator_chain']
    for (a0,b0),(a1,b1) in zip(oldns[:-2], ns[:-2]):
        ck((a1,b1) == (a0+b0,b0), 'all_original_affine_coefficients_rebased_by_one_shift')
    out = {'scope': 'finite-source comparison and exact next chart proposal; no complete new supplier bound',
        'program_sha256': sha(Path(__file__)),
        'input_sha256': {p0: sha(HERE/p0) for p0 in
            ('acquired_node.json', 'refined_source.json', 'fixed_parent_level.json',
             'review/independent_difference_node.py', 'review/independent_difference_node.json')},
        'other_nineteen_strings_byte_exact': True, 'all_twenty_allowances_retained': True,
        'owner_contains_independent': True,
        'finite_radius_extra_exact': '2^-1022', 'complete_radius_extra_exact': '2^-1004',
        'next_coordinate': 'u=v46/(1-v46)=1/(V14-47)',
        'next_same_original_band': [st(next_lo.lower()), st(next_hi.upper())],
        'next_physical_orientation': -1,
        'next_numerator_chain': ns,
        'next_supplier_complete_bound_proved': False,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0, 'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('next_coordinate', 'next_same_original_band',
        'finite_radius_extra_exact', 'complete_radius_extra_exact', 'total_assertions')}, indent=2))


if __name__ == '__main__': main()
