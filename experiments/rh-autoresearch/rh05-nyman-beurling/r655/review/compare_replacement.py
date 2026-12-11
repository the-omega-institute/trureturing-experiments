"""Compare independently acquired R596 nodes and unchanged physical consumers."""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x,n=180):return x.str(n,more=True)
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def load(name,p):
    s=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    ctx.prec=60000
    own=read('r655/precise_R596.json')
    ownsrc=read('r655/refined_source.json')
    ownlevel=read('r655/fixed_parent_level.json')
    ind=read('r655/review/independent_reacquisition.json')
    indsource=read('r655/review/independent_source.json')
    old=read('r596/refined_source.json')
    latest=read('r654/refined_source.json')
    baseline=read('r630/refined_source.json')
    ownrows={(r['stage'],r['j']):r for r in own['nodes']}
    oldrows={(r['stage'],r['j']):r for r in old['selected_nodes']}
    ck(len(ownrows)==len(own['nodes'])==len(ind['nodes'])==600,'both_literal_600_node_acquisitions')
    maxdiff=arb(0)
    for r in ind['nodes']:
        key=r['stage'],r['j']
        o=ownrows[key]
        a,b=arb(o['unweighted_value']),arb(r['unweighted_value'])
        ck(o['coordinate']==r['coordinate'] and o['current_weight']==r['current_weight']=='1/360',
           'all_actual_coordinates_and_current_weights_agree')
        ck(a.contains(b),'paired_node_contains_independent_scalar_node')
        ck(arb(oldrows[key]['value']).contains(b),'original_saved_node_contains_reacquired_node')
        diff=abs(a-b)
        ck(diff<arb('1e-550'),'every_independent_node_agrees_to_absolute_precision')
        maxdiff=max(maxdiff,diff.upper())
    oc,ic=arb(own['correction']),arb(ind['original_correction'])
    ck(oc.contains(ic),'owner_correction_contains_independent_total')
    ck(abs(oc-ic)<arb('1e-550'),'complete_original_weighted_functional_agrees')
    ck(own['inherited_factor']=='1/4' and ownsrc['replacement_current_weight']=='1/4',
       'both_exact_current_component_factors_retained')
    ck(ownsrc['signed_added_block']=='0' and ownsrc['new_indices_added']==0 and ownsrc['new_signed_nodes']==0,
       'precision_repair_adds_no_new_source_functional')
    ck(not ownsrc['source_center_shift_is_a_physical_perturbation'],
       'source_midpoint_reconstruction_is_not_a_physical_perturbation')
    saved=baseline['reconstructed_parts']
    ck(len(saved)==28,'exact_twenty_eight_original_finite_components')
    for k,v in saved.items():
        if k=='R596_correction':continue
        ck(indsource['other_r630_components_byte_exact'][k]==v,'independent_other_27_component_strings_byte_exact')
        ck(arb(ownsrc['reconstructed_R630_parts'][k]).contains(arb(v)),
           'owner_other_27_outward_serialized_component_balls_preserved')
    for k,v in latest['error_components'].items():
        ck(ownsrc['error_components'][k]==indsource['source']['error_components'][k]==v,
           'all_twenty_analytic_strings_unchanged')
    ck(ownsrc['reverse_conversion_explicit_radius']==latest['reverse_conversion_explicit_radius']==
       indsource['source']['reverse_conversion_explicit_radius'],'same_reverse_conversion_allowance')
    a,b=arb(ownsrc['finite_grid']),arb(indsource['source']['finite_grid'])
    ck(a.overlaps(b) and abs(a.mid()-b.mid())<arb('1e-550'),'complete_rebuilt_source_centers_agree')
    ck(abs(a.rad()-b.rad())<arb('1e-300'),'complete_finite_source_radii_agree')
    ck(arb(ownsrc['complete_source']).overlaps(arb(indsource['source']['complete_source'])),
       'complete_analytic_and_finite_sources_agree')
    physical=load('ind655_owner_literal_consumer','r653/review/independent_historical.py')
    physical.COUNT=Counter()
    exact=physical.consume(ownsrc)
    for x,y in zip(exact['level_bounds'],ownlevel['level_bounds']):
        ck(abs(arb(x)-arb(y))<arb('1e-460'),'independent_literal_owner_physical_level_agrees')
    for x,y in zip(indsource['consumer']['level_bounds'],ownlevel['level_bounds']):
        ck(abs(arb(x)-arb(y))<arb('1e-460'),'separately_reconstructed_physical_level_agrees')
    for x,y in zip(exact['actual_V11_band'],ownlevel['actual_V11_band']):
        ck(abs(arb(x)-arb(y))<arb('1e-175'),'independent_same_original_root_band_agrees')
    ck(exact['physical_denominator_digits']==ownlevel['physical_denominator_digits']==1462 and
       exact['original_H_denominator_digits']==ownlevel['original_H_denominator_digits']==4097,
       'both_literal_physical_denominator_sizes_preserved')
    ck(exact['inherited_gap_log_lower']==ownlevel['inherited_gap_log_lower'],
       'complete_inherited_physical_gap_bound_unchanged')
    ck(exact['sign']==ownlevel['sign']=='positive' and exact['parent_endpoint_and_straddle_conditionally_excluded'],
       'conditional_positive_parent_and_straddle_exclusion_only')
    ck(not exact['original_pair_excluded'] and not ownlevel['original_pair_excluded'] and
       not ownlevel['physical_realization_verified'] and not ownlevel['Lean_acceptance_claimed'],
       'claim_ceiling_retains_original_pair_and_formal_obligations')
    lo,hi=map(arb,exact['actual_V11_band'])
    ck(arb(5)/3<lo<hi<2,'current_same_root_band_above_five_thirds_below_two')
    # V12=1/(V11-1), so the new chart reverses the negative orientation.
    L,U=1/(hi-1),1/(lo-1)
    ck(1<L<U<arb(3)/2,'next_reciprocal_chart_lies_in_one_to_three_halves')
    ck(L<arb(4)/3<U,'next_proposed_parent_four_thirds_is_in_complete_band')
    ck(1+1/Q(4,3)==Q(7,4),'next_parent_returns_to_original_V11_seven_fourths')
    native=read('r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev'])
    u0=int(Q(*map(int,native['r']))*q)
    u1=(u0*q0+1)//q
    d9,p9=39554*q+8131*q0,39554*u0+8131*u1
    d10,p10=372871*q+76650*q0,372871*u0+76650*u1
    ck((p10+p9)*d10-p10*(d10+d9)==1,'next_actual_physical_mobius_chart_has_positive_orientation')
    w=Q(76650*7+8131*4,372871*7+39554*4)
    ck(w==Q(569074,2768313),'next_candidate_original_native_w_coordinate')
    for i in range(1,20):
        v=Q(17,10)+Q(i,1000)
        t=1/(v-1)
        ck(1+1/t==v and -1/(v-1)**2<0,'exact_reciprocal_inverse_and_negative_derivative')
    out={'scope':'independent finite comparisons; physical positivity remains conditional and uncompiled',
         'program_sha256':sha(Path(__file__)),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r655/precise_R596.json','r655/refined_source.json',
           'r655/fixed_parent_level.json','r655/review/independent_reacquisition.json',
           'r655/review/independent_source.json','r653/review/independent_historical.py',
           'r596/refined_source.json','r630/refined_source.json','r654/refined_source.json')},
         'all_600_node_pairs_checked':True,'max_complete_node_difference_bound':st(maxdiff),
         'owner_acquisition_assertions':own['total_assertions'],
         'owner_cumulative_source_assertions':ownsrc['total_assertions'],
         'owner_cumulative_consumer_assertions':ownlevel['total_assertions'],
         'independent_acquisition_assertions':ind['total_assertions'],
         'independent_reconstruction_consumer_assertions':indsource['total_assertions'],
         'conditional_level_bounds':exact['level_bounds'],
         'conditional_V11_band':exact['actual_V11_band'],
         'next_V12_band':[st(L.lower()),st(U.upper())],
         'next_physical_orientation':'positive',
         'next_parent_V12':'4/3','next_parent_V11':'7/4',
         'next_parent_native_w':'569074/2768313',
         'assertions':dict(COUNT),'total_comparison_assertions':sum(COUNT.values()),
         'fresh_literal_owner_consumer_assertions':dict(physical.COUNT),
         'fresh_literal_owner_consumer_assertion_total':sum(physical.COUNT.values()),
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('max_complete_node_difference_bound','next_V12_band',
        'total_comparison_assertions','fresh_literal_owner_consumer_assertion_total')},indent=2),flush=True)

if __name__=='__main__':main()
