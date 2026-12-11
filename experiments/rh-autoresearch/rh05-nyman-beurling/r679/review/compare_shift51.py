"""Compare sealed independent shift51 evidence with the complete producer result.

This is a shared-Arb, same-family numerical audit, not Lean acceptance.
The entire root bands and physical uncertainties remain conditional inputs.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROUND=HERE.parent;ROOT=ROUND.parent
COUNT=Counter()
SEALED='6b0d20a8644384c326ef6b8e927d70727c3348225befc675962ae0e6b23f3683'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,key):
    assert x,key
    COUNT[key]+=1
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    own=HERE/'independent_shift51.py';producer=ROUND/'shift51_return.py'
    i=json.loads((HERE/'independent_shift51.json').read_text())
    p=json.loads((ROUND/'shift51_return.json').read_text())
    ck(sha(own)==SEALED==i['program_sha256'],'independent_program_sealed_before_producer_read')
    ck(sha(producer)==p['program_sha256'],'producer_result_binds_current_source')
    for data in (i,p):
        for path,h in data['dependency_sha256'].items():ck(sha(ROOT/path)==h,'all_actual_input_hashes_bound')
    spec=spec_from_file_location('sealed_shift51',own);mod=module_from_spec(spec);spec.loader.exec_module(mod)
    ck(list(map(tuple,p['numerator_chain']))==mod.NS==list(map(tuple,i['numerator_pairs'])),'all_fifteen_numerator_pairs_match')
    ck(p['actual_shifted_return_band']==i['actual_root_v_band'],'complete_root_endpoint_serializations_match')
    ck(p['sharp_joint_lambda_coefficient']==i['sharp_joint_lambda_coefficient'],'sharp_actual_joint_coefficient_matches')
    for key in ('integral_terms','raw_offsets','physical_orientation','all_twenty_allowances_retained','literal_N_changed','fixed_T0_changed','physical_realization_verified','original_pair_excluded','Lean_acceptance_claimed','verified_metric_delta'):
        ck(p[key]==i[key],'all_conditional_scope_fields_preserved')
    ck(p['next_parent_native_w']==i['next_parent_native_w']=='29753279/144737572','same_actual_native_parent')
    ck(p['K51_derivative_error_bound']==i['derivative_error_bound']==2**44,'derivative_ceiling_is_two_to44')
    exact=2*Q(99,25)**2+Q(99,25)*2**42+11*Q(99,25)+Q(1,2)+4*28
    ck(Q(p['complete_K51_derivative_debit'])==Q(i['complete_derivative_debit'])==exact<2**44,'exact_complete_derivative_majorant')
    ck(arb(p['literal_N_tail_upper']).overlaps(arb(i['literal_N_tail_upper'])),'literal_physical_N_tail_matches')
    src=json.loads((ROOT/'r678/refined_source.json').read_text())
    ck(i['all_twenty_error_components']==src['error_components'],'all_twenty_analytic_strings_preserved_exactly')
    ck(hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()==p['error_components_sha256'],'producer_same_all_twenty_map_hash')
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-4,None]
    high=[None,1,None,1,None,1,None,1,None,1,None,0,None,1]
    C=arb.pi()**2/48;c=1-(2*arb.pi()).log()+arb.const_euler()
    pairs=mod.pairs(mod.L,mod.U);factors=[e/d**2 for d,e in pairs]
    costs=[]
    for j,((d,e),lo,hi) in enumerate(zip(pairs,low,high)):
        ck(0<d<e,'complete_ordered_pair')
        if lo is not None:ck(ab(d).log()+1-c-ab(e)>lo,'actual_g_lower_for_tighter_debit')
        if hi is not None:
            if j==13:ck(-c<1,'last_g_upper_from_global_log_inequality')
            else:ck(ab(e).log()+1-c-ab(d)<hi,'actual_g_upper_for_tighter_debit')
        if j<13:ck(3*d>e,'one_sign_complete_kernel')
        else:ck(3*d<e,'last_whole_rectangle_needs_kernel_split')
        cost=8*C*ab(e)**2+(-lo if j%2==0 else hi)
        costs.append(cost)
        ck(cost<=arb(i['costs'][j]),'tighter_cost_is_within_independent_integer_budget')
    debit=ab(factors[0])*costs[0]
    for f,cost in zip(factors[1:],costs[1:]):debit=ab(f)*(debit+cost)
    ck(debit.overlaps(arb(p['finite_joint_debit'])),'producer_tighter_oriented_debit_independently_recomputed')
    ck(debit<arb(i['complete_integer_debit']),'integer_budget_is_conservative')
    for x,y in zip(costs[1:],p['secant_costs_2_through_14']):ck(x.overlaps(arb(y)),'every_complete_recursive_cost_matches')
    ck(arb(p['necessary_gap_log_lower']).overlaps(arb(i['current_necessary_gap_log_lower'])),'displayed_gap_enclosures_consistent')
    ck(arb(p['retained_necessary_gap_log_lower'])>arb(p['necessary_gap_log_lower']),'stronger_inherited_barrier_retained')
    for a,b in zip(p['parent_level_bounds'],i['next_parent_level']):ck(a==b,'same_complete_parent_endpoint_balls')
    ck(p['parent_level_contains_zero'] and i['next_parent_contains_zero'],'no_terminal_parent_sign_or_next_branch')
    ck(p['parent_physical_denominator_digits']==i['parent_physical_denominator_digits']==1464,'full_physical_x_denominator')
    ck(p['parent_original_H_denominator_digits']==i['parent_original_H_denominator_digits']==4099,'full_original_H_denominator')
    proposal=i['prospective_signed_acquisition']
    ck(proposal['node_count']==1 and proposal['first_j']==proposal['last_j']==-27568,'one_actual_historical_node_requested_only')
    ck(not proposal['actual_signed_nodes_acquired'],'unsigned_proposal_not_signed_evidence')
    ck(arb(proposal['zero_signed_shift_upper'])<0,'prospective_radius_saving_exceeds_full_positive_parent_upper')
    ck(arb(proposal['full_parent_upper']).overlaps(arb(p['single_radius_separation_threshold'])),'full_parent_upper_threshold_used_once')
    # Actual interval correspondence; no assertion that enclosure equals actual interval.
    for a in range(1,15):
        l=mod.L+(mod.U-mod.L)*Q(a,30)
        for b in range(a+1,16):
            u=mod.L+(mod.U-mod.L)*Q(b,30)
            sy,sz=51+1/u,51+1/l
            ck(sy<sz and 1/(sz-51)==l and 1/(sy-51)==u,'exact_same_root_supplier_interval_map')
            ck(51+1/u<=51+1/((l+u)/2)<=51+1/l,'actual_interval_map_monotone_and_onto')
    import sympy as sy
    d,e=sy.symbols('d e',positive=True)
    split=sy.Rational(29,27)*e**3+2*d**3-e*d**2
    complete=(d*d+d*e+e*e)+d*d+split/(e-d)
    ck(sy.cancel(complete-sy.Rational(56,27)*e**3/(e-d))==0,
       'complete_centered_endpoints_prove_56_not_oracle_58_correction')
    ck(sy.cancel(2*split/(e-d)-complete)!=0,'doubling_split_is_not_complete_centered_debit')
    out={'scope' :'same-family comparison; no physical realization, original-pair exclusion or Lean acceptance',
        'program_sha256':sha(Path(__file__)),'sealed_independent_source_sha256':SEALED,
        'producer_source_sha256':sha(producer),'producer_result_sha256':sha(ROUND/'shift51_return.json'),
        'independent_result_sha256':sha(HERE/'independent_shift51.json'),
        'tighter_oriented_debit':st(debit),'independent_integer_debit':i['complete_integer_debit'],
        'conditional_scope_preserved':True,'actual_interval_not_full_safe_rectangle':True,
        'all_twenty_allowances_retained':True,'signed_node_acquired':False,
        'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'comparison_shift51.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'source':out['program_sha256'],'debit':out['tighter_oriented_debit'],'checks':out['total_assertions']},indent=2))
if __name__=='__main__':main()
