"""Compare separately sealed R596 implementations and outward result claims."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ROUND, ROOT = HERE.parent, HERE.parents[1]
C = Counter()
SEALED_SOURCE = '7bd2eced0daa4c422838829543ad7f0f08344ae9e5c56ea0665a409aed3c365f'
SEALED_RESULT = '34452c457fd266789d4a8e662feec7edc66b2e3957d6d8685884d003160932e4'
SEALED_CANONICAL = '999efb3513fe47c1e542cefbd0c18af7fc320d66cfb12be8e963b5a9bbe2ed1a'


def ck(p, label):
    assert p, label
    C[label] += 1


def rd(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def canonical(obj):
    obj = dict(obj)
    obj.pop('seconds', None)
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def close(x, y, label, tol='1e-440'):
    ck(abs(arb(x)-arb(y))<arb(tol), label)
def pairclose(xs, ys, label):
    ck(len(xs)==len(ys), label+'_arity')
    for x,y in zip(xs,ys): close(x,y,label)
def outward(bounds, display, label):
    ck(arb(display[0])<arb(bounds[0]), label+'_lower')
    ck(arb(bounds[1])<arb(display[1]), label+'_upper')


def main():
    ctx.prec=60000
    a, b = rd(ROUND/'signed_r596_tail.json'), rd(HERE/'cutoff_review.json')
    ck(sha(HERE/'cutoff_review.py')==SEALED_SOURCE==b['program_sha256'], 'sealed_review_source_unchanged')
    ck(sha(HERE/'cutoff_review.json')==SEALED_RESULT, 'sealed_exact_review_result_unchanged')
    ck(canonical(b)==SEALED_CANONICAL, 'sealed_canonical_review_result_unchanged')
    ck(a['program_sha256']==sha(ROUND/'signed_r596_tail.py'), 'producer_source_matches_result')
    for obj in [a,b]:
        for p,digest in obj['dependency_sha256'].items():
            ck(sha(ROOT/p)==digest, 'fixed_actual_input_closure')
    for ka,kb in [('old_bits','old_K_bits'),('new_bits','new_K_bits'),
                  ('already_acquired_j','last_already_acquired_j'),('first_head_j','first_strict_omitted_j'),
                  ('last_head_j','last_head_j'),('first_strict_remaining_j','first_uncomputed_j'),
                  ('head_terms','heads'),('historical_spacing','actual_coordinate_spacing'),
                  ('weight','actual_weight'),('prefix_C2','C2'),('prefix_C3','C3'),('mean','mu'),('D','coefficient')]:
        ck(a[ka]==b[kb], 'independent_exact_parameters_agree')
    ck([a[k] for k in ['already_acquired_j','first_head_j','last_head_j','first_strict_remaining_j']]==
       [-26031,-26030,-25999,-25998], 'current_acquired_and_strict_remainder_endpoints')
    stage=rd(ROOT/'r692/acquired_nodes.json')
    ck(stage['new_complete_tail']==a['old_complete_cap']==b['old_complete_cap'], 'current_R692_residual_reused_once')
    ck(len(a['nodes'])==len(b['rows'])==32, 'exactly_thirty_two_new_nodes')
    for p,q in zip(a['nodes'],b['rows']):
        ck(p['j']==q['j'], 'independent_directed_node_indices')
        close(p['value'],q['weighted_value'],'independent_paired_scalar_node_values','1e-650')
    for ka,kb in [('signed_head','signed_head'),('integral_remainder','complete_integral_remainder'),
                  ('geometric_remainder','complete_geometric_remainder'),
                  ('strict_next_node_ratio','complete_after_head_ratio'),('point_width_ratio','width_ratio')]:
        close(a[ka],b[kb],'independent_complete_formulas',
              '1e-170' if ka in ['strict_next_node_ratio','point_width_ratio'] else '1e-440')
    pairclose(a['complete_signed_tail_bounds'],b['complete_tail_bounds'],'complete_signed_R596_tail')
    pairclose(a['complete_parent_level_bounds'],b['parent_bounds'],'complete_physical_u1_level')
    pairclose(a['previous_parent_level_bounds'],b['previous_parent_bounds'],'complete_previous_R731_level')
    ck(a['all_twenty_original_components']==b['all_twenty_original_components'], 'all_twenty_occurrences_exact')
    ck(a['nine_untargeted_components']==b['other_nine_exact_strings'], 'nine_untargeted_allowances_byte_exact')
    keys=['left','omitted_r632_cutoff_increment','omitted_r608_cutoff_increment',
          'omitted_r602_cutoff_increment','omitted_r641_cutoff_increment','omitted_r593_cutoff_increment','omitted_r611_cutoff_increment','omitted_r588_cutoff_increment','omitted_r605_cutoff_increment','omitted_r606_cutoff_increment']
    for i,k in enumerate(keys):
        center,radius=a['retained_ten_signed_occurrences'][k]
        close(center,b['retained_ten_signed_centers'][i],'ten_inherited_signed_centers')
        close(radius,b['retained_ten_signed_radii'][i],'ten_inherited_complete_radii')
    ck(a['finite_radius_retained']==b['finite_serialized_radius_retained'], 'entire_finite_radius_retained')
    ck(a['reverse_conversion_explicit_radius_retained']==b['reverse_conversion_explicit_radius_retained'], 'reverse_conversion_radius_retained')
    src=rd(ROOT/'r696/refined_source.json')
    ck(a['finite_grid_sha256']==hashlib.sha256(src['finite_grid'].encode()).hexdigest(), 'unchanged_full_finite_carrier')
    ck([r['v'] for r in a['anchor_rows']]==['19/32','7/12'], 'distinct_previous_and_current_anchors')
    for produced in a['anchor_rows']:
        checked=next(r for r in b['anchors'] if r['v']==produced['v'])
        pairclose([produced['level_lower'],produced['level_upper']],checked['bounds'],'both_original_chart_anchors_agree')
        close(produced['uniform_left_upper'],checked['uniform_left_upper'],'both_complete_uniform_screen_bounds_agree')
        ck(produced['denominator_digits']==checked['denominator_digits'], 'each_anchor_literal_denominator_sizes_agree')
    selected=next(r for r in a['anchor_rows'] if r['v']=='7/12')
    reviewed=next(r for r in b['anchors'] if r['v']=='7/12')
    pairclose([selected['level_lower'],selected['level_upper']],reviewed['bounds'],'same_actual_seven_twelfths_level')
    close(selected['physical_displacement'],reviewed['distance'],'exact_full_denominator_displacement')
    close(selected['uniform_left_upper'],reviewed['uniform_left_upper'],'complete_left_window_screen')
    ck(selected['denominator_digits']==reviewed['denominator_digits']==[1464,4099], 'both_full_physical_denominators')
    ck(a['chosen_v']=='7/12' and a['conditional_original_root_band']==b['selected_original_root_band']=='0<l<h<7/12', 'conditional_original_root_band_agreement')
    for key in ['both_original_equations_retained','literal_N','both_anchored_errors_retained',
                'retained_gap_barrier','shift61_used','original_pair_excluded','Lean_acceptance_claimed']:
        ck(a[key]==b[key], 'original_target_and_evidence_boundaries_agree')
    ck(a['literal_N']=='ceil(1/(2Delta))' and not a['shift61_used'] and not a['original_pair_excluded'] and
       not a['Lean_acceptance_claimed'] and not a['physical_source_realization_verified'] and
       not b['physical_realization_verified'] and a['verified_milestone_delta']==0, 'uncompiled_infinite_physical_bridge_explicit')
    displays={'tail':['3.0376698400252004e-300','3.0376698400252008e-300'],
              'u1':['-3.056443743795804e-295','-1.932365548940835e-295'],
              'seven_twelfths':['-1.200560964573042e-295','-7.648276971807344e-297'],
              'uniform_upper':'-7.647276971807344e-297',
              'geometric_upper':'1.806157196634047e-316'}
    for v in [a['complete_signed_tail_bounds'],b['complete_tail_bounds']]: outward(v,displays['tail'],'outward_signed_tail_display')
    for v in [a['complete_parent_level_bounds'],b['parent_bounds']]: outward(v,displays['u1'],'outward_physical_point_display')
    for v in [[selected['level_lower'],selected['level_upper']],reviewed['bounds']]: outward(v,displays['seven_twelfths'],'outward_actual_anchor_display')
    for v in [selected['uniform_left_upper'],reviewed['uniform_left_upper']]: ck(arb(v)<arb(displays['uniform_upper']),'outward_complete_screen_display')
    for v in [a['geometric_remainder'],b['complete_geometric_remainder']]: ck(0<arb(v)<arb(displays['geometric_upper']),'outward_complete_radius_display')
    ck(arb(displays['uniform_upper'])<0, 'strict_negative_uniform_screen')
    ck(0<arb(a['complete_signed_tail_bounds'][0]) and b['complete_tail_sign']==1, 'complete_positive_tail_with_unknown_remainder_sign')
    out={'scope':'separately sealed R596 directed finite suppliers and conditional complete source consumer',
         'sealed_review_source_sha256':SEALED_SOURCE,'sealed_precomparison_result_sha256':SEALED_RESULT,
         'sealed_canonical_review_sha256':SEALED_CANONICAL,'current_review_result_sha256':sha(HERE/'cutoff_review.json'),
         'producer_source_sha256':sha(ROUND/'signed_r596_tail.py'),'producer_result_sha256':sha(ROUND/'signed_r596_tail.json'),
         'comparison_source_sha256':sha(Path(__file__)),'checks':dict(C),'total_checks':sum(C.values()),
         'safe_outward_displays':displays,'draft_final_claim_accepted':True,
         'required_conditions':'original-prefix bounds, physical-source reconstruction, complete Bernoulli modulus and smooth slopes; original roots y,z belong to the same convex W for the root-band consequence',
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'total_checks':sum(C.values()),'safe_outward_displays':displays},indent=2))


if __name__=='__main__': main()
