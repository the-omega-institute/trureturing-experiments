"""Post-seal comparison of complete conditional historical-node enclosures.

Finite arithmetic checks do not identify the infinite physical source or
prove mixed-grid quadrature, reciprocity or the actual two-root suppliers.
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
SEAL = '19ff73f80e1c217cabbd168f3469fa7bc549bfa7d14efaa7d9899b867886d6f6'
KEY = 'omitted_r641_cutoff_increment'
C = Counter()


def ck(v, label):
    assert v, label
    C[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(v):
    v = Q(v)
    return arb(v.numerator)/v.denominator


def main():
    ctx.prec = 60000
    paths = ('r684/review/independent_r684.py', 'r684/review/independent_r684.json',
        'r684/acquire_difference_nodes.py', 'r684/acquired_nodes.json',
        'r684/refined_source.json', 'r684/fixed_parent_level.json',
        'r682/refined_source.json', 'r519/input.json', 'r611/native_child.json',
        'r664/twenty_eight_integral_return.json', 'r683/shift53_return.json')
    pins = {p: sha(ROOT/p) for p in paths}
    ind, acq, src, own, old, inp, native, barrier, prior = map(read,
        (paths[1], paths[3], paths[4], paths[5], *paths[6:]))
    ck(pins[paths[0]] == ind['program_sha256'] == SEAL, 'independent_source_seal_unchanged')
    ck(ind['owner_r684_outputs_read'] is False, 'independent_before_current_producer_read')
    for d in (acq, src, own):
        ck(d['program_sha256'] == pins[paths[2]], 'producer_source_bound')
    ck(src['acquisition_sha256'] == pins[paths[3]], 'acquisition_bound')
    ck(own['new_complete_source_sha256'] == pins[paths[4]], 'current_source_bound')
    ck(src['previous_source_sha256'] == pins[paths[6]], 'predecessor_source_bound')
    ck(src['input_sha256'] == acq['input_sha256'] == pins[paths[7]], 'original_input_bound')
    for d in (ind, own):
        for p, h in d['dependency_sha256'].items():
            ck(sha(ROOT/p) == h, 'every_consumed_dependency_current')
    ck((acq['old_bits'], acq['new_bits'], acq['old_last_j'], acq['j']) ==
       (480, 488, -29672, -29669), 'prescribed_actual_historical_block')
    ck(acq['new_signed_nodes'] == src['new_signed_nodes'] == own['new_signed_nodes'] == 3
       and len(acq['nodes']) == 3, 'three_new_nodes_without_duplicate')
    ck(acq['coordinates'] == [str(Q(j,90)) for j in ind['grid_js']] == [str(Q(j,90)) for j in [-29671,-29670,-29669]], 'actual_historical_coordinates')
    ck(acq['weight'] == ind['weight'] == '1/360', 'current_weight_once')
    ck([n['j'] for n in acq['nodes']] == [n['j'] for n in ind['nodes']] == [-29671,-29670,-29669],
       'literal_three_individual_nodes')
    for ownnode, independent in zip(acq['nodes'], ind['nodes'], strict=True):
        ck(ownnode['coordinate'] == independent['coordinate'], 'individual_exact_coordinate')
        ck(arb(ownnode['weighted_value']).overlaps(arb(independent['scalar'])) and
           arb(ownnode['seven_jet_value']).overlaps(arb(independent['nested_jet'])),
           'individual_nodes_independently_reproduced')
    ck(arb(acq['weighted_value']) < 0, 'actual_negative_node_sum_retained')

    ck(acq['remaining_indices'] == ind['remaining_historical_indices'] == 'j>-29669',
       'strict_remainder_excludes_acquired_node')
    for a, b in [('weighted_value', 'correction'), ('weighted_value', 'nested_jet_correction'),
                 ('seven_jet_value', 'correction'), ('old_complete_tail', 'old_tail'),
                 ('new_complete_tail', 'new_tail')]:
        ck(arb(acq[a]).overlaps(arb(ind[b])), 'independent_directed_enclosures_overlap')
    ck(acq['C2'] == ind['C2'] and acq['C3'] == ind['C3'] and
       acq['complete_rational_mean'] == ind['rational_mean'], 'exact_prefix_budgets_and_mean')
    ck(src['replacement_component'] == ind['key'] == KEY, 'only_prescribed_component_replaced')
    ck(len(src['error_components']) == len(ind['error_components']) ==
       len(old['error_components']) == 20, 'all_twenty_allowances')
    for k, v in old['error_components'].items():
        ck(arb(src['error_components'][k]) > 0 and arb(ind['error_components'][k]) > 0,
           'every_complete_analytic_allowance_positive')
        if k != KEY:
            ck(src['error_components'][k] == ind['error_components'][k] == v,
               'nineteen_other_strings_byte_exact')
        else:
            ck(arb(src['error_components'][k]).overlaps(arb(ind['error_components'][k])),
               'updated_complete_tail_overlap')
    for k in ('reconstructed_R630_parts', 'reconstruction_stages',
              'reverse_conversion_explicit_radius', 'full_infinite_source_tail_retained',
              'literal_N_changed', 'fixed_T0_changed', 'old_coarse_complete_source_unioned_into_fine'):
        ck(src[k] == old[k], 'inherited_finite_and_reverse_conversion_data_preserved')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'] and
       arb(src['reverse_conversion_explicit_radius']) > 0, 'both_reverse_conversion_debits_retained')
    ck((src['K_bits'], src['B_bits'], src['h'], src['strip_half_width']) ==
       (496, 512, '1/360', '3*pi/8'), 'original_complete_source_geometry')
    for k in ('finite_grid', 'complete_source'):
        ck(arb(src[k]).contains(arb(ind[k])), 'producer_contains_complete_independent_enclosure')
    ck(arb(old['complete_source']).contains(arb(src['complete_source'])), 'source_strictly_nested')
    ck(arb(src['analytic_radius']).overlaps(arb(ind['analytic_radius'])), 'complete_analytic_sum_overlap')
    ol, ou = map(arb, own['parent_level_bounds'])
    il, iu = map(arb, ind['parent_level_bounds'])
    ck(ol < il < iu < ou < 0, 'full_conditional_parent_negative_and_nested')
    ck(arb(own['parent_level']).contains(il.union(iu)), 'serialized_parent_contains_independent')
    for ok, ik in [('actual_shift53_return_band', 'same_original_v_band'),
                   ('licensed_next_shift54_band', 'next_shift54_root_band'),
                   ('actual_original_t_band', 'same_original_t_band')]:
        l, u = map(arb, own[ok]); a, b = map(arb, ind[ik])
        ck(l < a < b < u, 'complete_root_bands_nested')
    ck(own['necessary_gap_log_lower'] == ind['necessary_gap_log_lower'] ==
       prior['retained_necessary_gap_log_lower'] == barrier['necessary_gap_log_lower'],
       'stronger_inherited_gap_barrier_byte_exact')
    ck(own['parent_sign'] == ind['parent_sign'] == -1 and
       own['parent_straddle_excluded'] and ind['parent_straddle_excluded'], 'same_conditional_parent_verdict')
    ck(own['actual_same_root_side_of_parent'] == ind['same_original_side_of_parent'] == -1,
       'both_original_roots_below_parent')
    for k in ('both_original_equations_retained', 'all_twenty_allowances_retained'):
        ck(own[k] is True and ind[k] is True, 'positive_scope_flags_agree')
    for k in ('literal_N_changed', 'fixed_T0_changed', 'physical_realization_verified',
              'original_pair_excluded', 'Lean_acceptance_claimed'):
        ck(own[k] is False and ind[k] is False, 'no_physical_or_Lean_overclaim')
    ck(own['verified_metric_delta'] == ind['verified_metric_delta'] == 0, 'no_verified_metric_gain')
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q); U1 = (U0*q0+1)//q
    B = 5*q+q0; H = Q(34*q+7*q0, B)
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D53, P53 = 147505885*q+30322353*q0, 147505885*U0+30322353*U1
    D, p = D53+D13, P53+P13
    parent = Q(p, D); w = Q(30891427, 150274198)
    ck(parent == (U0+U1*w)/(q+q0*w) and parent != w, 'physical_X_distinct_from_native_coordinate')
    ck(P53*D13-P13*D53 == -1 and p*D53 % D == 1, 'negative_chart_and_full_parent_inverse')
    ha = (1000*parent+1)/(2001*parent+2)
    ck(len(str(D)) == own['parent_physical_denominator_digits'] == ind['physical_denominator_digits'] == 1464,
       'full_physical_denominator')
    ck(len(str(ha.denominator)) == own['parent_original_H_denominator_digits'] == ind['original_H_denominator_digits'] == 4099,
       'full_original_H_argument_denominator')
    phys = lambda z: Q(P53*z+P13, D53*z+D13)
    for i in range(1, 9):
        for j in range(i+1, 10):
            l, u = Q(i, 10), Q(j, 10)
            gap = phys(l)-phys(u)
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1, 2) <= N*gap < 1, 'literal_original_physical_N')
            ck(u-l == gap*(D53*l+D13)*(D53*u+D13), 'physical_gap_both_full_denominators')
            ck(1/(4*N*(u-l)) == 1/(4*N*gap*(D53*l+D13)*(D53*u+D13)), 'physical_tail_full_denominators')
    ac, bc = 1581193+4105880*H, 29675+77057*H
    ac54 = 1610868+4182937*H
    ck(4105880*bc-77057*ac == -1, 'original_t_exact_determinant_not_H')
    tlo, thi = map(arb, own['actual_original_t_band'])
    tzero, tone = ab(Q(77057,1)/bc), ab(Q(4105880+77057,1)/(ac+bc))
    ck(tone < tlo < thi < tzero, 'same_original_physical_band_strictly_inside_branch')
    for v in (Q(0),Q(1,17),Q(1),Q(23,7)):
        t=(4105880*v+77057)/(ac*v+bc)
        ck(ac*t-4105880 == 1/(ac*v+bc) > 0, 'exact_inverse_denominator_positive_identity')
        ck((77057-bc*t)/(ac*t-4105880) == v, 'literal_t_inverse_matches_original_denominator')
    for z in [Q(1, 20), Q(1, 5), Q(1), Q(7, 3), Q(8)]:
        v = z/(1+z)
        ck(54+1/z == 53+1/v, 'exact_legal_shift54_return')
        ck(phys(v) == Q((P53+P13)*z+P13, (D53+D13)*z+D13), 'same_physical_point_after_return')
        ck((4105880*v+77057)/(ac*v+bc) == (4182937*z+77057)/(ac54*z+bc), 'same_supplier_argument_after_return')
    ck(4182937*bc-77057*ac54 == -1, 'next_supplier_negative_derivative')
    ck(own['next_shift54_native_parent'] == str(Q(31460501, 153042511)), 'next_parent_native_coordinate')
    ck(arb('-4.59191244299244e-294') < ol < ou < arb('-6.12180160496887e-296'), 'outward_parent_decimal_support')
    vl, vu = map(arb, own['actual_shift53_return_band'])
    nl, nu = map(arb, own['licensed_next_shift54_band'])
    ck(arb('.05171522830423') < vl < vu < arb('.84505838524792') < 1, 'outward_same_original_root_band')
    ck(arb('.05453554654447') < nl < nu < arb('5.45404400618944'), 'outward_next_return_band')
    ck(arb(own['parent_straddle_log_window_lower']) > arb('5.35465769369629e4094') and
       arb(own['parent_straddle_log_magnitude_upper']) < 681, 'outward_straddle_log_readings')
    ck(arb(own['necessary_gap_log_lower']) > arb('3.57218044054884e4094'), 'retained_stronger_gap_decimal')
    for point in (parent, phys(Q('.05171522830423')), phys(Q('.84505838524792'))):
        ck(2001*point+2 != 0 and (1000*point+1)*(2001*point+2) > 0, 'original_H_domain_and_F_positive_prefactor')
    for path, digest in pins.items():
        ck(sha(ROOT/path) == digest, 'fixed_comparison_input_unchanged')
    out = {'scope': 'post-seal finite comparison; infinite physical premises and Lean remain unverified',
        'program_sha256': sha(Path(__file__)), 'dependency_sha256': pins,
        'independent_source_seal': SEAL, 'producer_source_sha256': pins[paths[2]],
        'producer_parent_contains_independent': True, 'producer_bands_contain_independent': True,
        'nineteen_other_strings_byte_exact': True, 'physical_N_and_denominators_retained': True,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(C), 'total_assertions': sum(C.values())}
    (HERE/'comparison_three_difference.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('program_sha256', 'producer_source_sha256', 'total_assertions')}, indent=2))


if __name__ == '__main__': main()
