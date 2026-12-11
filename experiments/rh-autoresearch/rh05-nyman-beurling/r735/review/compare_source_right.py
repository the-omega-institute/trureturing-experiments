"""Compare sealed independent scalar acquisition with the paired acquisition."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
COUNT=Counter()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):
    assert x,k
    COUNT[k]+=1
def main():
    ctx.prec=60000
    rp=HERE/'source_right_review.json';pp=HERE.parent/'signed_composite_right.json'
    ck(sha(HERE/'source_right_review.py')=='08c560c01a06230a229facb70c12f1e5c5b26709f33dd21dc3ba5f7b9495f36c','independent_program_sealed_before_producer_read')
    ck(sha(rp)=='1727bd66ee9c2366fdf70acb027427ce2921d7d5da0622883eaf0177b4fe6271','independent_results_sealed_before_producer_read')
    p,r=json.loads(pp.read_text()),json.loads(rp.read_text())
    ck(p['program_sha256']==sha(HERE.parent/'signed_composite_right.py'),'producer_program_matches_result')
    for k,v in p['dependency_sha256'].items():
        ck(sha(HERE.parents[1]/k)==v,'current_producer_input_hash')
        if k in r['dependency_sha256']:ck(v==r['dependency_sha256'][k],'shared_original_inputs_match')
    for k,v in r['dependency_sha256'].items():
        ck(sha(HERE.parents[1]/k)==v,'current_review_input_hash')
    ck(p['prefix_C2']==r['C2'] and p['prefix_C3']==r['C3'] and p['mean']==r['mean'] and p['D']==r['coefficient'],'exact_prefix_budget_mean_coefficient_agreement')
    ck(p['spacing']==p['weight']==r['spacing']==r['weight']=='1/360','same_actual_mesh_and_weight')
    ck(p['already_acquired_j']==r['last_previously_acquired_j']==-120774 and p['first_head_j']==r['first_new_j']==-120773 and p['last_head_j']==r['last_new_j']==-120710 and p['first_strict_remaining_j']==r['first_uncomputed_j']==-120709,'strict_acquired_and_remainder_index_agreement')
    ck(p['head_terms']==len(r['rows'])==64 and p['prior_head_terms']==32 and p['total_head_terms']==96, 'old_plus_new_head_partition')
    ck(arb(p['previous_signed_head']).overlaps(arb(r['previous_signed_head'])), 'prior_signed_head_retained')
    ck(arb(p['new_signed_head']).overlaps(arb(r['fresh_signed_head'])), 'new_signed_head_matches_independent_scalar')
    maximum=arb(0)
    for x,y in zip(p['nodes'],r['rows'],strict=True):
        ck(x['j']==y['j'] and x['coordinate']==y['coordinate'] and x['weight']==y['weight'],'literal_each_node_identity')
        a,b=arb(x['value']),arb(y['value']);diff=abs(a-b).upper();maximum=max(maximum,diff)
        ck(a.overlaps(b) and diff<arb('1e-790'),'each_paired_jet_scalar_value_agrees')
    for a,b in [('signed_head','signed_head'),('integral_remainder','integral_remainder'),('geometric_remainder','geometric_remainder'),('selected_complete_remainder','chosen_remainder'),('strict_next_node_ratio','ratio'),('new_composite_radius','new_composite_radius')]:
        x,y=arb(p[a]),arb(r[b]);ck(x.overlaps(y),'complete_scalar_quantity_overlap')
    ck(abs(arb(p['serialization_surcharge'])-arb(r['serialization_surcharge']))<arb('1e-480'),
       'independently_rounded_surcharges_agree_at_required_absolute_precision')
    ck(arb(p['point_width_ratio']).overlaps(arb(r['width_ratio'])),'complete_interval_width_ratio_agrees')
    ck(arb(p['integral_remainder'])<arb(p['geometric_remainder']) and p['selected_remainder_method']=='integral','actual_integral_cap_is_stronger')
    ck(p['complete_tail_sign']==r['tail_sign']==0,'complete_tail_sign_unresolved')
    for x,y in zip(p['complete_signed_tail_bounds'],r['tail_bounds'],strict=True):ck(abs(arb(x)-arb(y))<arb('1e-470'),'complete_tail_endpoint_agreement')
    ck(p['three_other_composite_components']==r['retained_three_composite_strings'],'every_untouched_composite_string_identical')
    ck(p['retained_twelve_signed_occurrences']==r['retained_twelve_signed_occurrences'],'all_twelve_previous_signed_suppliers_identical')
    ck(p['seven_untouched_components']==r['retained_seven_original_allowances'],'seven_other_original_allowances_identical')
    for x,y in zip(p['complete_parent_level_bounds'],r['parent_bounds'],strict=True):ck(abs(arb(x)-arb(y))<arb('1e-470'),'complete_physical_reference_endpoint_agreement')
    for row in r['anchors']:
        matches=[z for z in p['anchor_rows'] if z['v']==row['v']]
        if not matches: continue
        other=matches[0]
        ck(arb(row['distance']).overlaps(arb(other['physical_displacement'])),'full_denominator_distance_agrees')
        ck(row['denominator_digits']==other['denominator_digits'],'literal_denominator_digit_counts_agree')
        for x,y in zip(row['bounds'],[other['level_lower'],other['level_upper']],strict=True):ck(abs(arb(x)-arb(y))<arb('1e-470'),'complete_anchor_endpoint_agreement')
        ck(abs(arb(row['uniform_left_upper'])-arb(other['uniform_left_upper']))<arb('1e-470'),'entire_uniform_screen_agrees')
    # Reconstruct the unselected 11/20 anchor from the pinned chart and physical suppliers.
    root=HERE.parents[1]
    inp=json.loads((root/'r519/input.json').read_text())
    native=json.loads((root/'r611/native_child.json').read_text())['centers'][-1]
    sm=json.loads((root/'r519/smooth.json').read_text())
    phy=json.loads((root/'r558/joint_supplier.json').read_text())
    q,q0=int(native['q']),int(native['qprev'])
    U0=Q(*map(int,native['r']))*q
    ck(U0.denominator==1, 'unselected_anchor_literal_chart_integer')
    U0=int(U0);U1,rem=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and P*E-R0*D==-1 and D>0 and E>0, 'unselected_anchor_full_chart_determinant')
    x=lambda v:(P*v+R0)/(D*v+E)
    ab=lambda z:arb(Q(z).numerator)/Q(z).denominator
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    v=Q(11,20);ds=ab(x(v)-x(Q(1)))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    coord=arb(sm['original_window_coordinate'])+Y*ab(x(v)-yc)
    ck(-1<coord<1 and 0<ds<arb(1)/2, 'unselected_anchor_same_window_and_modulus_domain')
    Ub=arb(p['complete_parent_level_bounds'][1])+(Y+1+5/Y)*ds+ds*(arb(3)/2-ds.log())
    scalar11=next(z for z in r['anchors'] if z['v']=='11/20')
    ck(abs(Ub-arb(scalar11['bounds'][1]))<arb('1e-470'), 'unselected_anchor_upper_matches_independent_scalar')
    gain=(2*arb(p['selected_complete_remainder']).upper()).upper()
    ideal_lower=(Ub.lower()-gain).lower()
    ck(ideal_lower>arb('4.137e-297'), 'right_only_refinement_cannot_reach_11_over_20_with_fixed_other_suppliers')
    saturation={'anchor':'11/20','current_complete_upper':Ub.str(180,more=True),
                'maximum_possible_RIGHT_only_upper_gain':gain.str(180,more=True),
                'ideal_RIGHT_only_upper_lower_bound':ideal_lower.str(180,more=True),
                'scope':'fixed other complete suppliers; certificate obstruction, not positivity of F'}
    for a,b in [('finite_radius_retained','finite_serialized_radius_retained'),('reverse_conversion_explicit_radius_retained','reverse_conversion_explicit_radius_retained'),('retained_gap_barrier','retained_gap_barrier')]:ck(p[a]==r[b],'entire_inherited_error_and_gap_strings_identical')
    ck(p['conditional_original_root_band']==r['selected_original_root_band']=='0<l<h<5/9','conditional_root_band_agreement')
    ck(p['actual_roots_in_W_required'] and r['actual_root_W_membership_still_required'],'actual_root_W_membership_is_premise')
    ck(not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and not p['original_pair_excluded'] and not r['original_pair_excluded'],'no_kernel_or_pair_exclusion_overclaim')
    out={'scope':'comparison after independent result sealing','program_sha256':sha(Path(__file__)),'producer_sha256':sha(pp),'review_sha256':sha(rp),'maximum_node_absolute_discrepancy_upper':maximum.str(180,more=True),'RIGHT_only_refinement_limit':saturation,'complete_signed_RIGHT_tail_sign_resolved':False,'conditional_root_band':'0<l<h<5/9','checks':dict(COUNT),'total_checks':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
