"""Compare separately sealed R593 implementations and outward result claims."""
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
SEALED_SOURCE = '8cf1d6a3ddc3346f4f4d6e7e69decaad52d46ef0c7385282e6cf85ed9f371af6'
SEALED_RESULT = '6e3c40acd3b542c0bcacae510791945e6e4a8a9096e2ea42897b2da396889378'
SEALED_CANONICAL = '1182e917c459a43348ff6212ff4c888fcfba3ac6f09bd2cb934eb5a899715ff1'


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
    a, b = rd(ROUND/'signed_r593_tail.json'), rd(HERE/'cutoff_review.json')
    ck(sha(HERE/'cutoff_review.py')==SEALED_SOURCE==b['program_sha256'], 'sealed_review_source_unchanged')
    ck(canonical(b)==SEALED_CANONICAL, 'sealed_canonical_review_result_unchanged')
    ck(a['program_sha256']==sha(ROUND/'signed_r593_tail.py'), 'producer_source_matches_result')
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
       [-25524,-25523,-25492,-25491], 'current_acquired_and_strict_remainder_endpoints')
    stage=rd(ROOT/'r654/refined_source.json')['stages'][a['component']]
    ck(stage['complete_residual']==a['old_complete_cap']==b['old_complete_cap'], 'current_R654_residual_reused_once')
    ck(len(a['nodes'])==len(b['rows'])==32, 'exactly_thirty_two_new_nodes')
    for p,q in zip(a['nodes'],b['rows']):
        ck(p['j']==q['j'], 'independent_directed_node_indices')
        close(p['value'],q['weighted_value'],'independent_paired_scalar_node_values','1e-650')
    for ka,kb in [('signed_head','signed_head'),('integral_remainder','complete_integral_remainder'),
                  ('geometric_remainder','complete_geometric_remainder'),
                  ('strict_next_node_ratio','complete_after_head_ratio'),('point_width_ratio','width_ratio')]:
        close(a[ka],b[kb],'independent_complete_formulas',
              '1e-170' if ka in ['strict_next_node_ratio','point_width_ratio'] else '1e-440')
    pairclose(a['complete_signed_tail_bounds'],b['complete_tail_bounds'],'complete_signed_R593_tail')
    pairclose(a['complete_parent_level_bounds'],b['parent_bounds'],'complete_physical_u1_level')
    pairclose(a['previous_parent_level_bounds'],b['previous_parent_bounds'],'complete_previous_R726_level')
    ck(a['all_twenty_original_components']==b['all_twenty_original_components'], 'all_twenty_occurrences_exact')
    ck(a['fourteen_untargeted_components']==b['other_fourteen_exact_strings'], 'fourteen_untargeted_allowances_byte_exact')
    keys=['left','omitted_r632_cutoff_increment','omitted_r608_cutoff_increment',
          'omitted_r602_cutoff_increment','omitted_r641_cutoff_increment']
    for i,k in enumerate(keys):
        center,radius=a['retained_five_signed_occurrences'][k]
        close(center,b['retained_five_signed_centers'][i],'five_inherited_signed_centers')
        close(radius,b['retained_five_signed_radii'][i],'five_inherited_complete_radii')
    ck(a['finite_radius_retained']==b['finite_serialized_radius_retained'], 'entire_finite_radius_retained')
    ck(a['reverse_conversion_explicit_radius_retained']==b['reverse_conversion_explicit_radius_retained'], 'reverse_conversion_radius_retained')
    src=rd(ROOT/'r696/refined_source.json')
    ck(a['finite_grid_sha256']==hashlib.sha256(src['finite_grid'].encode()).hexdigest(), 'unchanged_full_finite_carrier')
    selected=next(r for r in a['anchor_rows'] if r['v']=='2/3')
    reviewed=next(r for r in b['anchors'] if r['v']=='2/3')
    pairclose([selected['level_lower'],selected['level_upper']],reviewed['bounds'],'same_actual_two_thirds_level')
    close(selected['physical_displacement'],reviewed['distance'],'exact_full_denominator_displacement')
    close(selected['uniform_left_upper'],reviewed['uniform_left_upper'],'complete_left_window_screen')
    ck(selected['denominator_digits']==reviewed['denominator_digits']==[1464,4099], 'both_full_physical_denominators')
    ck(a['chosen_v']=='2/3' and a['conditional_original_root_band']==b['selected_original_root_band']=='0<l<h<2/3', 'conditional_original_root_band_agreement')
    for key in ['both_original_equations_retained','literal_N','both_anchored_errors_retained',
                'retained_gap_barrier','shift61_used','original_pair_excluded','Lean_acceptance_claimed']:
        ck(a[key]==b[key], 'original_target_and_evidence_boundaries_agree')
    ck(a['literal_N']=='ceil(1/(2Delta))' and not a['shift61_used'] and not a['original_pair_excluded'] and
       not a['Lean_acceptance_claimed'] and not a['physical_source_realization_verified'] and
       not b['physical_realization_verified'] and a['verified_milestone_delta']==0, 'uncompiled_infinite_physical_bridge_explicit')
    displays={'tail':['-7.860022063943079e-300','-7.860022063943077e-300'],
              'u1':['-3.636646539979161e-295','-1.352037642543862e-295'],
              'two_thirds':['-2.333022834298844e-295','-4.841393686354558e-297'],
              'uniform_upper':'-4.840393686354558e-297',
              'geometric_upper':'1.140492151109431e-317'}
    for v in [a['complete_signed_tail_bounds'],b['complete_tail_bounds']]: outward(v,displays['tail'],'outward_signed_tail_display')
    for v in [a['complete_parent_level_bounds'],b['parent_bounds']]: outward(v,displays['u1'],'outward_physical_point_display')
    for v in [[selected['level_lower'],selected['level_upper']],reviewed['bounds']]: outward(v,displays['two_thirds'],'outward_actual_anchor_display')
    for v in [selected['uniform_left_upper'],reviewed['uniform_left_upper']]: ck(arb(v)<arb(displays['uniform_upper']),'outward_complete_screen_display')
    for v in [a['geometric_remainder'],b['complete_geometric_remainder']]: ck(0<arb(v)<arb(displays['geometric_upper']),'outward_complete_radius_display')
    ck(arb(displays['uniform_upper'])<0, 'strict_negative_uniform_screen')
    out={'scope':'separately sealed R593 directed finite suppliers and conditional complete source consumer',
         'sealed_review_source_sha256':SEALED_SOURCE,'sealed_precomparison_result_sha256':SEALED_RESULT,
         'sealed_canonical_review_sha256':SEALED_CANONICAL,'current_review_result_sha256':sha(HERE/'cutoff_review.json'),
         'producer_source_sha256':sha(ROUND/'signed_r593_tail.py'),'producer_result_sha256':sha(ROUND/'signed_r593_tail.json'),
         'comparison_source_sha256':sha(Path(__file__)),'checks':dict(C),'total_checks':sum(C.values()),
         'safe_outward_displays':displays,'draft_final_claim_accepted':True,
         'required_conditions':'original-prefix bounds, physical-source reconstruction, complete Bernoulli modulus and smooth slopes',
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'total_checks':sum(C.values()),'safe_outward_displays':displays},indent=2))


if __name__=='__main__': main()
