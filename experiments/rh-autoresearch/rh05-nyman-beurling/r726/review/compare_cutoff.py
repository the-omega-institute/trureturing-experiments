"""Compare separately sealed R641 implementations and outward claims.

The numerical checks are finite support, not a formal source-realization proof.
"""
from pathlib import Path
import hashlib,json,sys
from collections import Counter
from flint import arb,ctx
assert sys.version_info>=(3,12)
HERE=Path(__file__).resolve().parent
ROUND=HERE.parent
ROOT=ROUND.parent
C=Counter()
SEALED_SOURCE='3faf52692dcd94c44f2aaeb68dd7cec45175acc2f24ca00a45eddc50ae211b69'
SEALED_RESULT='becbe5c9d7975b4df684a2802cddec56aca7ad38828e8d5332cd50a8aa182ffe'
STABLE_REVIEW='6a148a5c0d407ee5da13892f00df222c7efaa6241d023bd5033f117a068b8ea1'
def ck(x,label):
    assert x,label
    C[label]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads(p.read_text())
def stable(d):
    d=dict(d);d.pop('seconds',None)
    return hashlib.sha256(json.dumps(d,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def close(x,y,label,tol='1e-440'):
    ck(abs(arb(x)-arb(y))<arb(tol),label)
def pairclose(xs,ys,label):
    ck(len(xs)==len(ys),label+'_arity')
    for x,y in zip(xs,ys):close(x,y,label)
def outward(bounds,display,label):
    ck(arb(display[0])<arb(bounds[0]),label+'_lower')
    ck(arb(bounds[1])<arb(display[1]),label+'_upper')
def main():
    ctx.prec=60000
    a,b=rd(ROUND/'signed_r641_tail.json'),rd(HERE/'cutoff_review.json')
    ck(sha(HERE/'cutoff_review.py')==SEALED_SOURCE==b['program_sha256'],'sealed_independent_source_unchanged')
    ck(stable(b)==STABLE_REVIEW,'sealed_canonical_review_result_unchanged')
    ck(a['program_sha256']==sha(ROUND/'signed_r641_tail.py'),'producer_source_matches_result')
    for d in [a,b]:
        for p,h in d['dependency_sha256'].items():ck(sha(ROOT/p)==h,'all_current_dependency_hashes_fixed')
    for ka,kb in [('old_bits','old_K_bits'),('new_bits','new_K_bits'),('already_acquired_j','last_already_acquired_j'),('first_head_j','first_strict_omitted_j'),('last_head_j','last_head_j'),('first_strict_remaining_j','first_uncomputed_j'),('head_terms','heads'),('historical_spacing','actual_coordinate_spacing'),('weight','actual_weight'),('stale_requested_endpoint','stale_requested_endpoint'),('prefix_C2','C2'),('prefix_C3','C3'),('mean','mu'),('D','coefficient')]:
        ck(a[ka]==b[kb],'exact_parameters_and_prefix_constants_agree')
    ck(a['acquisition_chain']==[[-29705,-29672],[-29672,-29669],[-29669,-29663],[-29663,-29659]],'corrected_contiguous_acquisition_chain')
    ck(a['already_acquired_j']==-29659 and a['first_head_j']==-29658 and a['last_head_j']==-29627 and a['first_strict_remaining_j']==-29626,'actual_latest_head_and_strict_remainder_endpoints')
    stage653=rd(ROOT/'r653/refined_source.json')['stages']['omitted_r641_cutoff_increment']
    stage684=rd(ROOT/'r684/acquired_nodes.json');stage690=rd(ROOT/'r690/acquired_nodes.json')
    stage694=next(z for z in rd(ROOT/'r694/acquired_nodes.json')['stages'] if z['component']=='omitted_r641_cutoff_increment')
    ck([[stage653['old_last_j'],stage653['last_j']],[stage684['old_last_j'],stage684['j']],[stage690['old_last_j'],stage690['j']],[stage694['old_last_j'],stage694['j']]]==a['acquisition_chain'],'acquisition_chain_matches_each_literal_historical_stage')
    ck(b['stale_requested_head_already_acquired'],'original_requested_head_rejected_as_duplicate')
    ck(len(a['nodes'])==len(b['rows'])==32,'exactly_thirty_two_independent_nodes')
    for p,q in zip(a['nodes'],b['rows']):
        ck(p['j']==q['j'],'directed_node_index_agreement')
        close(p['value'],q['weighted_value'],'independent_paired_scalar_signed_node','1e-650')
    for ka,kb in [('signed_head','signed_head'),('integral_remainder','complete_integral_remainder'),('geometric_remainder','complete_geometric_remainder'),('strict_next_node_ratio','complete_after_head_ratio'),('point_width_ratio','width_ratio')]:
        close(a[ka],b[kb],'complete_numerical_formula_agreement','1e-170' if ka in ['strict_next_node_ratio','point_width_ratio'] else '1e-440')
    pairclose(a['complete_signed_tail_bounds'],b['complete_tail_bounds'],'complete_signed_tail_agreement')
    pairclose(a['complete_parent_level_bounds'],b['parent_bounds'],'complete_u1_physical_level_agreement')
    pairclose(a['previous_parent_level_bounds'],b['previous_parent_bounds'],'previous_R721_complete_level_agreement')
    ck(a['all_twenty_original_components']==b['all_twenty_original_components'],'all_twenty_original_allowance_strings_exact')
    ck(a['fifteen_untargeted_components']==b['other_fifteen_exact_strings'],'all_fifteen_untargeted_allowance_strings_exact')
    keys=['left','omitted_r632_cutoff_increment','omitted_r608_cutoff_increment','omitted_r602_cutoff_increment']
    for i,k in enumerate(keys):
        p,q=a['retained_signed_occurrences'][k]
        close(p,b['retained_four_signed_centers'][i],'each_prior_signed_center_retained')
        close(q,b['retained_four_signed_radii'][i],'each_prior_complete_radius_retained')
    ck(a['finite_radius_retained']==b['finite_serialized_radius_retained'],'full_serialized_finite_radius_string_exact')
    ck(a['reverse_conversion_explicit_radius_retained']==b['reverse_conversion_explicit_radius_retained'],'reverse_conversion_radius_string_exact')
    src=rd(ROOT/'r696/refined_source.json')
    ck(a['finite_grid_sha256']==hashlib.sha256(src['finite_grid'].encode()).hexdigest(),'unchanged_full_finite_grid_hash')
    chosen=next(x for x in a['anchor_rows'] if x['v']=='4/5')
    pairclose([chosen['level_lower'],chosen['level_upper']],b['four_fifths_bounds'],'independent_actual_four_fifths_enclosure_agreement')
    close(chosen['uniform_left_upper'],b['uniform_left_screen_upper'],'complete_left_window_screen_agreement')
    close(chosen['physical_displacement'],b['four_fifths_displacement'],'full_physical_displacement_agreement')
    ck(chosen['denominator_digits']==b['physical_denominator_digits'],'both_full_physical_denominator_digit_lengths_agree')
    for k in ['both_original_equations_retained','literal_N','both_anchored_errors_retained','retained_gap_barrier','shift61_used','original_pair_excluded','Lean_acceptance_claimed']:
        ck(a[k]==b[k],'unchanged_literal_target_and_evidence_limits')
    ck(a['literal_N']=='ceil(1/(2Delta))' and not a['shift61_used'] and not a['original_pair_excluded'] and not a['Lean_acceptance_claimed'],'no_gap_chart_or_acceptance_substitution')
    strong=next(x for x in a['anchor_rows'] if x['v']=='3/4')
    br=b['three_quarters_anchor']
    pairclose([strong['level_lower'],strong['level_upper']],br['bounds'],'three_quarters_independent_actual_level_agreement')
    close(strong['uniform_left_upper'],br['uniform_left_upper'],'three_quarters_complete_left_window_screen_agreement')
    close(strong['physical_displacement'],br['displacement'],'three_quarters_exact_displacement_agreement')
    ck(strong['denominator_digits']==br['denominator_digits']==[1464,4099],'three_quarters_both_full_denominator_lengths')
    ck(a['chosen_v']=='3/4' and a['conditional_original_root_band']==b['selected_original_root_band']=='0<l<h<3/4','stronger_conditional_original_root_band')
    ck(a['verified_milestone_delta']==0 and not a['physical_source_realization_verified'] and not b['physical_realization_verified'],'uncompiled_source_bridge_explicit')
    displays={'tail':['-1.865908195696666e-299','-1.242988086427978e-299'],
              'u1':['-4.052363509184297e-295','-9.364778737800047e-296'],
              'four_fifths':['-3.397903464631632e-295','-2.820178292273394e-296'],
              'uniform_upper':'-2.820078292273394e-296',
              'three_quarters':['-3.180930274116659e-295','-6.504463871236628e-297'],
              'strong_uniform_upper':'-6.503463871236628e-297'}
    for d in [a['complete_signed_tail_bounds'],b['complete_tail_bounds']]:outward(d,displays['tail'],'outward_display_complete_tail')
    for d in [a['complete_parent_level_bounds'],b['parent_bounds']]:outward(d,displays['u1'],'outward_display_complete_u1')
    for d in [[chosen['level_lower'],chosen['level_upper']],b['four_fifths_bounds']]:outward(d,displays['four_fifths'],'outward_display_four_fifths')
    for d in [chosen['uniform_left_upper'],b['uniform_left_screen_upper']]:ck(arb(d)<arb(displays['uniform_upper']),'outward_display_uniform_left_screen')
    ck(arb(displays['uniform_upper'])<0,'strict_negative_complete_uniform_screen')
    for bb in [[strong['level_lower'],strong['level_upper']],br['bounds']]:outward(bb,displays['three_quarters'],'outward_display_three_quarters')
    for up in [strong['uniform_left_upper'],br['uniform_left_upper']]:ck(arb(up)<arb(displays['strong_uniform_upper']),'outward_display_stronger_uniform_screen')
    ck(arb(displays['strong_uniform_upper'])<0,'strict_negative_stronger_uniform_screen')
    out={'scope':'comparison of independently implemented finite R641 suppliers with conditional analytic source premises',
         'sealed_precomparison_review_source_sha256':SEALED_SOURCE,'sealed_precomparison_review_result_sha256':SEALED_RESULT,
         'canonical_sealed_review_hash':STABLE_REVIEW,'current_review_result_sha256':sha(HERE/'cutoff_review.json'),
         'producer_source_sha256':sha(ROUND/'signed_r641_tail.py'),'producer_result_sha256':sha(ROUND/'signed_r641_tail.json'),
         'comparison_source_sha256':sha(Path(__file__)),'checks':dict(C),'total_checks':sum(C.values()),'safe_outward_displays':displays,
         'draft_final_claim_accepted':True,'required_final_condition':'inherited physical-source reconstruction, complete Bernoulli modulus, original-prefix budgets and smooth-slope premises',
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0,
         'earlier_four_fifths_review_source_sha256':'8e4ac38db847cedac85dce152b5185337b1859ee9c414c3f3227aa3bc1a2ba9d',
         'earlier_four_fifths_review_result_sha256':'1a25773e68b609404e3cf102dedbac9e8c08fc6679a3bd3d725c2a48bf11c3c1'}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'total_checks':sum(C.values()),'draft_final_claim_accepted':True,'outward_displays':displays},indent=2))
if __name__=='__main__':main()
