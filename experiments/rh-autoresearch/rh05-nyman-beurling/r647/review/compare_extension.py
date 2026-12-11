"""Complete owner-node audit and independent remaining-tail obstruction.

The independent first program/result is a prerequisite. All infinite-source
and original-pair claims remain conditional and no Lean acceptance is made.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
ctx.prec = 60000


def ck(v, tag):
    assert v, tag
    COUNT[tag] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(x, n=180): return x.str(n, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def remaining_geometry(src, ind):
    """Recompute the raw-carrier floor and unacquired two-coset geometry."""
    inp, sm, sup, native = map(read, ('r519/input.json', 'r519/smooth.json',
        'r558/joint_supplier.json', 'r611/native_child.json'))
    obs = read('r647/enclosure_obstruction.json')
    ck(obs['program_sha256'] == sha(ROOT/'r647/enclosure_obstruction.py'),
       'actual_completed_owner_obstruction_program')
    ck(obs['source_sha256'] == sha(ROOT/'r647/refined_source.json') and
       obs['parent_result_sha256'] == sha(ROOT/'r647/fixed_parent_level.json'),
       'obstruction_bound_to_same_completed_source_and_physical_parent')
    center = native['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    p0 = int(Q(*map(int, center['r']))*q)
    p1 = (p0*q0+1)//q
    parent = Q(412425*p0+84781*p1, 412425*q+84781*q0)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    dx = ab(parent-yc)
    Y = arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(x).upper() for x in sm['Green_error_components']), arb(0)).upper())
    transport = abs(dx)*(arb(31)/2-abs(dx).log())
    # Use the independent first result's entire carrier, dropping ONLY the
    # optional complete-source serialization hull. Its actual finite_grid
    # serialization and all20 debits still remain.
    analytic = sum((arb(x).upper() for x in ind['error_components'].values()), arb(0))
    raw = smooth-arb(ind['finite_grid'])-arb(0, analytic.upper())+Y*dx+arb(0, green)+arb(0, transport.upper())
    E = arb(ind['error_components']['second_odd_left']).upper()
    rawfloor = min(-raw.lower(), raw.upper())-2*E
    ck(rawfloor > arb('3.11e-291'),
       'remaining_second_odd_only_obstruction_survives_removing_complete_serialization_hull')
    ck(rawfloor.overlaps(arb(obs['second_odd_only_unserialized_carrier_floor'])),
       'independent_raw_carrier_obstruction_agrees')
    r641, r643 = read('r641/refined_source.json'), read('r643/refined_source.json')
    ck((r641['h'], r641['left'], r643['h'], r643['first_odd_j']) ==
       ('1/90', 30156, '1/180', -60311), 'actual_two_coset_provenance')
    ck(4*(-r641['left']) == -120624 and 2*r643['first_odd_j'] == -120622,
       'inherited_current_grid_coset_endpoints')
    ck(Q(1, 90)/4 == Q(1, 180)/2 == Q(1, 360),
       'both_cosets_have_full_current_lattice_weight')
    bank = list(range(-121344, -120625, 2))
    base = [j for j in bank if j % 4 == 0]
    odd = [j for j in bank if j % 4 == 2]
    ck(len(bank) == 360 and len(base) == len(odd) == 180,
       'next_360_even_nodes_split_into_two_180_node_cosets')
    ck(base == list(range(-121344, -120627, 4)) and
       odd == list(range(-121342, -120625, 4)), 'exact_next_two_coset_ranges')
    ck(base[-1]+4 == -120624 and odd[-1]+4 == -120622,
       'both_new_cosets_attach_without_omission_or_overlap')
    ck(not set(bank).intersection(x['j'] for x in src['added_nodes']),
       'next_even_bank_disjoint_from_all_current_new_odd_nodes')
    spec = spec_from_file_location('ind647_geometry_prefix', ROOT/'r643/review/independent_half_grid.py')
    prefix = module_from_spec(spec)
    spec.loader.exec_module(prefix)
    A, S = int(inp['A']), int(inp['S'])
    C2, C3 = map(ab, prefix.prefix_budget(Q(A, S), 2**488))
    mu = arb(1)/(6*arb(S)**2)
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    L = lambda t: mu*t/2+C2*t*t/(2*arb(1).exp())+abs(aa)*C3*t**3/18
    oldradii = []
    newradii = []
    for key, oldfirst, newfirst in (('left', -120624, -121344),
                                    ('odd_left', -120622, -121342)):
        before = L((arb(oldfirst)/360).exp())/4
        after = L((arb(newfirst)/360).exp())/4
        ck(arb(src['error_components'][key]).contains(before),
           'independent_complete_old_quarter_weight_coset_tail')
        ck(after < (-arb(2)).exp()*before,
           'each_complete_next_coset_tail_contracts_after_two_log_units')
        oldradii.append(arb(src['error_components'][key]))
        newradii.append(after)
    oldsum, newsum = sum(oldradii, arb(0)), sum(newradii, arb(0))
    ck(newsum.overlaps(arb(obs['next_two_component_new_radius'])),
       'independent_next_complete_two_coset_tail_agrees')
    lo = arb(obs['complete_parent_endpoints'][0])
    margin = lo+oldsum-newsum
    ck(margin > arb('1.59589e-291'), 'zero_signed_next_bank_has_positive_pre_rounding_margin')
    ck(margin.overlaps(arb(obs['next_zero_signed_block_lower_endpoint_margin'])),
       'independent_next_zero_signed_margin_agrees')
    for j in bank:
        ck(j % 2 == 0 and 0 < 2**488*(arb(j)/360).exp() < 1024,
           'every_next_even_node_uses_literal_full_K')
    ck(obs['next_added_bank'] == [-121344, -120626, 2, 360] and
       obs['next_base_coset'] == [-121344, -120628, 4, 180] and
       obs['next_first_odd_coset'] == [-121342, -120626, 4, 180],
       'actual_owner_next_bank_exactly_matches_independent_geometry')
    ck(obs['next_signed_bank_acquired'] is False,
       'geometry_and_zero_signed_model_are_not_actual_acquisition')
    return {'obstruction_program_sha256': sha(ROOT/'r647/enclosure_obstruction.py'),
        'obstruction_result_sha256': sha(ROOT/'r647/enclosure_obstruction.json'),
        'independent_raw_carrier_second_odd_only_floor': st(rawfloor),
        'next_even_bank': [-121344, -120626, 2, 360],
        'next_two_coset_complete_tail': st(newsum),
        'next_zero_signed_bank_pre_rounding_margin': st(margin),
        'next_signed_bank_acquired': False}


def main():
    ind = read('r647/review/independent_extension.json')
    src, phy = read('r647/refined_source.json'), read('r647/fixed_parent_level.json')
    old, prior = read('r645/refined_source.json'), read('r646/eighteen_integral_return.json')
    ck(ind['program_sha256'] == sha(HERE/'independent_extension.py'),
       'completed_independent_program_bound')
    ck(ind['owner_r647_artifacts_read'] is False, 'independent_first_result_has_no_owner_input')
    ck(src['program_sha256'] == phy['program_sha256'] == sha(ROOT/'r647/odd_left_extension.py'),
       'both_completed_owner_outputs_bound_to_actual_program')
    ck(src['previous_source_sha256'] == ind['old_source_sha256'] == sha(ROOT/'r645/refined_source.json'),
       'same_fixed_inherited_source')
    ck(phy['source_sha256'] == sha(ROOT/'r647/refined_source.json'), 'same_completed_source_consumer')
    for path, digest in src['dependency_sha256'].items():
        ck(sha(ROOT/path) == digest, 'every_actual_owner_numeric_dependency_bound')
    for path, digest in phy['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest, 'every_actual_owner_physical_supplier_bound')
    for path, digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest, 'unchanged_complete_ninth_return_supplier')
    for key in ('K_bits', 'B_bits', 'h', 'new_signed_nodes'):
        ck(src[key] == ind[key], 'same_literal_cutoffs_spacing_and_count')
    ck((src['first_added_odd_j'], src['last_added_odd_j']) ==
       (ind['first_j'], ind['last_j']) == (-121343, -120625), 'exact_same_added_bank')
    ck(src['first_retained_odd_j'] == -121343 and src['last_retained_odd_j'] == 2351,
       'complete_extended_odd_bank_endpoints')
    ck(len(src['added_nodes']) == len(ind['node_values']) == 360, 'all_360_nodes_audited')
    independent_sum, owner_sum = arb(0), arb(0)
    for k, (a, b) in enumerate(zip(src['added_nodes'], ind['node_values'])):
        ck(a['j'] == b['j'] == -121343+2*k, 'every_node_exact_index_once')
        x, y = arb(a['full_K_weighted_value']), arb(b['independent_full_K_weighted_value'])
        ck(x.overlaps(y), 'every_paired_node_agrees_with_independent_literal_scalar_full_K_jet')
        ck(y.contains(x), 'every_paired_node_enclosed_by_independent_scalar_enclosure')
        ck(arb(a['finite_n_tail_radius']) == 0, 'every_node_is_full_K_with_no_adaptive_tail')
        ck(y.rad() < arb('1e-600'), 'every_independent_node_radius_far_below_physical_scale')
        independent_sum += y
        owner_sum += x
    ck(independent_sum.overlaps(arb(ind['signed_extension'])), 'all_independent_signed_nodes_sum')
    ck(owner_sum.overlaps(arb(src['signed_added_block'])), 'all_owner_signed_nodes_sum')
    ck(arb(src['signed_added_block']).overlaps(arb(ind['signed_extension'])),
       'complete_independent_signed_block_agrees')
    ck(arb(src['finite_grid']).overlaps(arb(ind['finite_grid'])), 'complete_finite_carriers_agree')
    ck(arb(src['finite_grid']).rad() >= arb(old['finite_grid']).rad(),
       'actual_serialized_inherited_finite_radius_preserved')
    ck(src['reverse_conversion_explicit_radius'] == ind['reverse_conversion_explicit_radius'] ==
       old['reverse_conversion_explicit_radius'], 'all_inherited_reverse_conversion_uncertainty_retained')
    ck(set(src['error_components']) == set(ind['error_components']) == set(old['error_components']) and
       len(src['error_components']) == 20, 'complete_twenty_component_bank')
    for key, value in src['error_components'].items():
        ck(arb(value) > 0 and arb(value).overlaps(arb(ind['error_components'][key])),
           'every_independent_analytic_debit_agrees')
        if key != 'second_odd_left':
            ck(value == old['error_components'][key], 'other_nineteen_analytic_strings_byte_exact')
    ck(src['error_components']['source'] == old['error_components']['source'],
       'full_infinite_source_tail_not_reduced')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and
       src['full_infinite_source_tail_retained'] is True, 'new_source_only_and_full_source_tail')
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    rebuilt = arb(src['finite_grid'])+arb(0, analytic.upper())
    complete = rebuilt.union(arb(src['complete_source']))
    ck(arb(src['analytic_radius']).contains(analytic), 'serialized_analytic_upper_radius_complete')
    ck(arb(old['complete_source']).contains(complete), 'complete_extended_source_nested_in_old')
    for key in ('same_T0_parent_level_bounds', 'actual_J_band'):
        for a, b in zip(ind[key], phy[key]):
            ck(arb(a).overlaps(arb(b)), 'independent_full_physical_level_and_J_band_agree')
    ck(arb(ind['parent_straddle_log_window_lower']).overlaps(arb(phy['parent_straddle_log_window_lower'])),
       'complete_original_parent_straddle_window_agrees')
    ck(phy['parent_level_separated'] is False and phy['parent_straddle_excluded'] is False and
       phy['parent_endpoint_root_excluded'] is False and ind['parent_sign'] == 0,
       'zero_containment_and_unresolved_parent_not_hidden')
    ck(phy['complete_integral_terms'] == 18 and phy['raw_offsets'] == 8,
       'full_ninth_return_has_eighteen_integrals_and_eight_offsets')
    ck(phy['inherited_gap_log_lower'] == ind['inherited_gap_log_lower'] == prior['necessary_gap_log_lower'],
       'unchanged_original_gap_barrier')
    for key in ('original_pair_excluded', 'physical_realization_verified', 'Lean_acceptance_claimed',
                'fixed_T0_changed', 'literal_N_changed'):
        ck(phy[key] is False, 'original_physical_and_formal_boundaries_preserved')
    lo, hi = map(arb, phy['same_T0_parent_level_bounds'])
    center, radius = (lo+hi)/2, (hi-lo)/2
    threshold = (radius-abs(center))/2
    ck(lo < 0 < hi and center > 0 and threshold > 0,
       'complete_serialized_physical_radius_including_every_allowance')
    E = arb(src['error_components']['second_odd_left'])
    floor = -lo-2*E
    ck(lo+2*E < 0 < hi-2*E,
       'even_complete_favorable_signed_remaining_left_refinement_cannot_separate_either_sign')
    ck(floor > arb('3.12040384263124e-291'), 'strict_remaining_left_refinement_obstruction_margin')
    ck(arb(src['finite_grid']).rad() < threshold,
       'actual_serialized_finite_radius_also_below_single_component_threshold')
    eligible, obstructed = [], []
    for key, value in src['error_components'].items():
        if arb(value) < threshold:
            obstructed.append(key)
        else:
            ck(arb(value) > threshold, 'every_single_component_classification_directed')
            eligible.append(key)
    ck(len(eligible) == 7 and len(obstructed) == 13, 'all_twenty_singleton_radius_decisions')
    ck('second_odd_left' in obstructed, 'new_left_omission_no_longer_singleton_candidate')
    ck(arb(old['error_components']['second_odd_left']) > threshold > E,
       'actual_acquisition_crossed_the_new_remaining_tail_threshold')
    geometry = remaining_geometry(src, ind)
    out = {'scope': 'finite supporting audit; complete independent-radius obstruction only',
        'program_sha256': sha(Path(__file__)),
        'independent_program_sha256': sha(HERE/'independent_extension.py'),
        'independent_first_result_sha256': sha(HERE/'independent_extension.json'),
        'owner_program_sha256': sha(ROOT/'r647/odd_left_extension.py'),
        'owner_source_sha256': sha(ROOT/'r647/refined_source.json'),
        'owner_consumer_sha256': sha(ROOT/'r647/fixed_parent_level.json'),
        'all_360_full_K_nodes_checked': True,
        'complete_serialized_physical_center': st(center),
        'complete_serialized_physical_radius': st(radius),
        'single_component_signed_refinement_threshold': st(threshold),
        'remaining_second_odd_left_radius': st(E),
        'remaining_second_odd_left_refinement_obstruction_margin': st(floor),
        'remaining_second_odd_left_alone_obstructed': True,
        'single_component_candidates_not_excluded_by_radius_model': eligible,
        'single_component_radius_obstructed': obstructed,
        'candidate_radius_does_not_establish_actual_separation': True,
        'original_pair_excluded': False, 'physical_realization_verified': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'remaining_geometry': geometry,
        'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    (HERE/'compare_extension.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({key: out[key] for key in ('all_360_full_K_nodes_checked',
        'single_component_signed_refinement_threshold',
        'remaining_second_odd_left_refinement_obstruction_margin',
        'single_component_candidates_not_excluded_by_radius_model', 'total_assertions')}, indent=2))


if __name__ == '__main__':
    main()
