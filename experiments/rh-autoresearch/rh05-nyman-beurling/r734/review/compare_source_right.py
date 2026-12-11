"""Compare sealed independent scalar acquisition with the paired acquisition."""
from collections import Counter
from pathlib import Path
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
    ck(sha(HERE/'source_right_review.py')=='c7573c5171178ffa345b4166197fe795bb3b76e25a141c9a1110d8786e6a56b7','independent_program_sealed_before_producer_read')
    ck(sha(rp)=='916a02002330dd06b16b2e57066da10acddb2b9b9fcc3cb1c21eaa754ecd49c2','independent_results_sealed_before_producer_read')
    p,r=json.loads(pp.read_text()),json.loads(rp.read_text())
    ck(p['program_sha256']==sha(HERE.parent/'signed_composite_right.py'),'producer_program_matches_result')
    for k,v in p['dependency_sha256'].items():
        ck(sha(HERE.parents[1]/k)==v,'current_producer_input_hash')
        if k in r['dependency_sha256']:ck(v==r['dependency_sha256'][k],'shared_original_inputs_match')
    for k,v in r['dependency_sha256'].items():
        ck(sha(HERE.parents[1]/k)==v,'current_review_input_hash')
    ck(p['prefix_C2']==r['C2'] and p['prefix_C3']==r['C3'] and p['mean']==r['mean'] and p['D']==r['coefficient'],'exact_prefix_budget_mean_coefficient_agreement')
    ck(p['spacing']==p['weight']==r['spacing']==r['weight']=='1/360','same_actual_mesh_and_weight')
    ck(p['already_acquired_j']==r['last_previously_acquired_j']==-120806 and p['first_head_j']==r['first_new_j']==-120805 and p['last_head_j']==r['last_new_j']==-120774 and p['first_strict_remaining_j']==r['first_uncomputed_j']==-120773,'strict_acquired_and_remainder_index_agreement')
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
        other=next(z for z in p['anchor_rows'] if z['v']==row['v'])
        ck(arb(row['distance']).overlaps(arb(other['physical_displacement'])),'full_denominator_distance_agrees')
        ck(row['denominator_digits']==other['denominator_digits'],'literal_denominator_digit_counts_agree')
        for x,y in zip(row['bounds'],[other['level_lower'],other['level_upper']],strict=True):ck(abs(arb(x)-arb(y))<arb('1e-470'),'complete_anchor_endpoint_agreement')
        ck(abs(arb(row['uniform_left_upper'])-arb(other['uniform_left_upper']))<arb('1e-470'),'entire_uniform_screen_agrees')
    for a,b in [('finite_radius_retained','finite_serialized_radius_retained'),('reverse_conversion_explicit_radius_retained','reverse_conversion_explicit_radius_retained'),('retained_gap_barrier','retained_gap_barrier')]:ck(p[a]==r[b],'entire_inherited_error_and_gap_strings_identical')
    ck(p['conditional_original_root_band']==r['selected_original_root_band']=='0<l<h<9/16','conditional_root_band_agreement')
    ck(p['actual_roots_in_W_required'] and r['actual_root_W_membership_still_required'],'actual_root_W_membership_is_premise')
    ck(not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and not p['original_pair_excluded'] and not r['original_pair_excluded'],'no_kernel_or_pair_exclusion_overclaim')
    out={'scope':'comparison after independent result sealing','program_sha256':sha(Path(__file__)),'producer_sha256':sha(pp),'review_sha256':sha(rp),'maximum_node_absolute_discrepancy_upper':maximum.str(180,more=True),'complete_signed_RIGHT_tail_sign_resolved':False,'conditional_root_band':'0<l<h<9/16','checks':dict(COUNT),'total_checks':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
