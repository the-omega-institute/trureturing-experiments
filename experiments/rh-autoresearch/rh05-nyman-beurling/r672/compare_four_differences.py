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
SEAL = '51053c32661ca45686cdfa1d1813cd10a854978284d2b977e816fb47630f8978'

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
    a, s, p, r = map(read, ('acquired_nodes.json', 'refined_source.json',
        'fixed_parent_level.json', 'review/independent_four_difference.json'))
    old = json.loads((ROOT/'r670/refined_source.json').read_text())
    ck(sha(HERE/'acquire_four_differences.py') == a['program_sha256'] ==
       s['program_sha256'] == p['program_sha256'], 'exact_producer_program_binding')
    ck(sha(HERE/'review/independent_four_difference.py') == r['program_sha256'] == SEAL,
       'independent_program_sealed_before_producer_reads')
    ck(sha(HERE/'acquired_nodes.json') == s['acquisition_sha256'] and
       sha(HERE/'refined_source.json') == p['new_complete_source_sha256'],
       'same_acquisition_source_and_physical_consumer')
    for data in (p, r):
        for path, digest in data['dependency_sha256'].items():
            ck(sha(ROOT/path) == digest, 'actual_unchanged_prior_inputs')
    ck(not r['owner_r672_outputs_read'], 'independent_production_did_not_read_current_owner')
    ck((a['j'], a['old_bits'], a['new_bits'], a['weight']) ==
       (r['grid_js'][-1], r['old_bits'], r['new_bits'], r['weight']) ==
       (-27051, 440, 448, '1/360'), 'same_actual_historical_difference_node')
    ck(arb(a['weighted_value']).overlaps(arb(r['correction'])), 'actual_signed_block_agrees')
    for x,y in zip(a['nodes'],r['nodes'],strict=True):
        ck(x['j']==y['j'] and x['coordinate']==y['coordinate'] and x['weight']==y['weight'],
           'all_four_actual_historical_nodes_identical')
        ck(arb(x['weighted_value']).overlaps(arb(y['weighted_value'])), 'each_signed_node_agrees')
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
    ck(fd == arb(2)**(-1023) and sd == arb(2)**(-1003),
       'exact_binary_radius_granularity_difference')
    full_parent = arb(p['parent_level'])
    for b in r['parent_level_bounds']:
        ck(full_parent.contains(arb(b)), 'full_owner_parent_contains_independent_endpoint')
    ck(p['parent_sign'] == r['parent_sign'] == -1 and
       p['parent_straddle_excluded'] and r['parent_straddle_excluded'],
       'complete_conditional_parent_sign_and_straddle_agree')
    lo, hi = map(arb, p['actual_shift47_return_band'])
    rlo, rhi = map(arb, r['same_original_v_band'])
    ck(0 < lo < rlo < rhi < hi < 1, 'same_original_pair_common_side_both_computations')
    ck(p['necessary_gap_log_lower'] == r['necessary_gap_log_lower'],
       'same_stronger_inherited_original_gap_barrier')
    for data in (s, p, r):
        ck(not data.get('Lean_acceptance_claimed', False) and
           not data.get('physical_realization_verified', False) and
           not data.get('original_pair_excluded', False), 'no_unproved_acceptance_or_root_exclusion')
    next_lo, next_hi = lo/(1-lo), hi/(1-hi)
    ck(0 < next_lo < next_hi, 'next_same_original_shift48_band_positive')
    safeL,safeU = Q('0.02548165855415'),Q('81.218411690004')
    ck(ab(safeL)<next_lo<next_hi<ab(safeU), 'safe_next_same_root_rectangle')
    rnl,rnh=map(arb,r['next_shift48_root_band'])
    ck(next_lo<rnl<rnh<next_hi, 'independent_next_original_band_contained')
    u, H, P47, P13, D47, D13 = sy.symbols('u H P47 P13 D47 D13')
    v = u/(1+u)
    A47 = lambda x: (1403143+3643538*H)*x+29675+77057*H
    A48 = (1432818+3720595*H)*u+29675+77057*H
    tt47 = (3643538*v+77057)/A47(v)
    tt48 = (3720595*u+77057)/A48
    ck(sy.cancel(tt47-tt48) == 0 and sy.cancel(sy.diff(tt48,u)+1/A48**2) == 0,
       'next_shift48_exact_t_chart_and_negative_orientation')
    x47 = (P47*v+P13)/(D47*v+D13)
    x48 = ((P47+P13)*u+P13)/((D47+D13)*u+D13)
    ck(sy.cancel(x47-x48) == 0, 'next_chart_uses_same_literal_original_physical_roots')
    ck(sy.cancel((1-v)/v-1/u) == 0, 'exact_shift48_without_fake_reciprocal_depth')
    ck(sy.cancel((1+u)*A47(v)-A48) == 0, 'next_full_physical_denominator_transport')
    ns = [(3720595, 77057), (1432818, 29675), (854959, 17707), (577859, 11968),
          (277100, 5739), (23659, 490), (16851, 349), (6808, 141), (3235, 67),
          (338, 7), (193, 4), (145, 3), (48, 1), (1, 0), (0, 1)]
    oldns = json.loads((ROOT/'r671/shift47_return.json').read_text())['numerator_chain']
    for (a0,b0),(a1,b1) in zip(oldns[:-2], ns[:-2]):
        ck((a1,b1) == (a0+b0,b0), 'all_original_affine_coefficients_rebased_by_one_shift')
    out = {'scope': 'finite-source comparison and exact next chart proposal; no complete new supplier bound',
        'program_sha256': sha(Path(__file__)),
        'input_sha256': {p0: sha(HERE/p0) for p0 in
            ('acquired_nodes.json', 'refined_source.json', 'fixed_parent_level.json',
             'review/independent_four_difference.py', 'review/independent_four_difference.json')},
        'other_nineteen_strings_byte_exact': True, 'all_twenty_allowances_retained': True,
        'owner_contains_independent': True,
        'finite_radius_extra_exact': '2^-1023', 'complete_radius_extra_exact': '2^-1003',
        'next_coordinate': 'v=u47/(1-u47)=1/(V14-48)',
        'next_same_original_band': [st(next_lo.lower()), st(next_hi.upper())],
        'next_physical_orientation': -1,
        'next_safe_band': [str(safeL),str(safeU)],
        'next_A_affine': [[1432818,3720595],[29675,77057]],
        'next_numerator_chain': ns,
        'next_supplier_complete_bound_proved': False,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
        'verified_metric_delta': 0, 'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('next_coordinate', 'next_same_original_band',
        'finite_radius_extra_exact', 'complete_radius_extra_exact', 'total_assertions')}, indent=2))


if __name__ == '__main__': main()
