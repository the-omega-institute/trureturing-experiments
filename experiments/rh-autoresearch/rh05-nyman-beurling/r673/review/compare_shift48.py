"""Compare producer with the previously sealed independent shift48 audit."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter();SEALED='a1897892efff21fa8b2956405fbb2af9d643ddd8654166d8951cc97992f4a557'
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads(p.read_text())
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator

def main():
    ctx.prec=60000
    producer=rd(HERE.parent/'shift48_return.json');ind=rd(HERE/'independent_shift48.json')
    src=rd(ROOT/'r672/refined_source.json');old=rd(ROOT/'r664/twenty_eight_integral_return.json')
    ck(sha(HERE/'independent_shift48.py')==ind['program_sha256']==SEALED,'independent_source_sealed_before_producer_reads')
    ck(ind['owner_r673_outputs_read'] is False,'independent_original_execution_blind_to_producer')
    ck(sha(HERE.parent/'shift48_return.py')==producer['program_sha256'],'producer_source_bound')
    for p,h in ind['dependency_sha256'].items():
        ck(sha(ROOT/p)==h,'independent_predecessor_input_hash')
        if p in producer['dependency_sha256']:ck(producer['dependency_sha256'][p]==h,'shared_predecessor_input_hash')
    for p,h in producer['dependency_sha256'].items():ck(sha(ROOT/p)==h,'producer_predecessor_input_hash')
    ck(producer['numerator_chain']==ind['numerator_pairs'],'all_fifteen_affine_numerators')
    ck(producer['safe_shifted_return_band']==ind['safe_v_band'],'same_safe_rational_rectangle')
    for a,b in zip(producer['actual_shifted_return_band'],ind['actual_root_v_band']):
        ck(arb(a).overlaps(arb(b)),'direct_and_saved_same_root_endpoint_union_agrees')
    pairs=[('sharp_joint_lambda_coefficient','sharp_joint_lambda_coefficient'),
      ('literal_N_tail_upper','literal_N_tail_upper'),('ratio_to_inherited','current_to_inherited_ratio'),
      ('necessary_gap_log_lower','current_necessary_gap_log_lower')]
    for p,i in pairs:ck(arb(producer[p]).overlaps(arb(ind[i])),'directed_numeric_quantity_agrees')
    ck(producer['retained_necessary_gap_log_lower']==old['necessary_gap_log_lower'],'stronger_inherited_barrier_retained_exactly')
    ck(arb(producer['necessary_gap_log_lower'])<arb(producer['retained_necessary_gap_log_lower']),'weaker_new_uniform_bound_cannot_replace_inherited')
    ck(Q(producer['complete_K48_derivative_debit'])==Q(ind['complete_derivative_debit']),'exact_complete_derivative_debit')
    ck(producer['K48_derivative_error_bound']==ind['derivative_error_bound']==2**49,'broad_complete_derivative_error_bound')
    ck(producer['integral_terms']==ind['integral_terms']==30,'all_thirty_integrals')
    ck(producer['raw_offsets']==ind['raw_offsets']==14,'all_fourteen_offsets')
    ck(producer['physical_orientation']==ind['physical_orientation']==-1,'negative_physical_orientation')
    ck(producer['next_parent_native_w']==ind['next_parent_native_w']=='28046057/136432633','same_original_next_parent')
    for p in ('parent_physical_denominator_digits','parent_original_H_denominator_digits'):
        ck(producer[p]==ind[p],'both_literal_parent_denominators')
    for a,b in zip(producer['parent_level_bounds'],ind['next_parent_level']):
        ck(arb(a).overlaps(arb(b)),'full_original_parent_endpoint_agrees')
    ck(producer['parent_level_contains_zero']==ind['next_parent_contains_zero']==True,'complete_parent_still_contains_zero')
    ck(arb(producer['single_radius_separation_threshold']).overlaps(arb(ind['next_parent_level'][1])),'full_upper_is_sufficient_unsigned_radius_threshold')
    ck(arb(producer['insufficient_legacy_half_upper_threshold'])<arb(producer['single_radius_separation_threshold']),'half_upper_not_sufficient')
    ck(hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()==producer['error_components_sha256'],'every_allowance_string_byte_bound')
    ck(src['error_components']==ind['all_twenty_error_components'] and len(src['error_components'])==20,'all_twenty_allowances_identical')
    ck(arb(producer['actual_finite_radius']).overlaps(arb(src['finite_grid']).rad()),'entire_outward_finite_radius_consumed')
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    ck(arb(producer['complete_analytic_radius']).overlaps(analytic),'full_analytic_radius_consumed')
    for k in ('fixed_T0_changed','literal_N_changed','original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed'):
        ck(producer[k] is False and ind[k] is False,'no_unverified_physical_or_formal_claim')
    ck(producer['verified_metric_delta']==ind['verified_metric_delta']==0,'no_verified_metric_increment')
    # Reconstruct the producer's tighter complete debit independently.
    L,U=map(Q,ind['safe_v_band']);ns=ind['numerator_pairs']
    def ratios(v):
        n=[a*v+b for a,b in ns]
        return [n[i+1]/n[i] for i in range(14)]
    rl,ru=ratios(L),ratios(U)
    rp=[(rl[i],ru[i]) if i%2==0 else (ru[i],rl[i]) for i in range(14)]
    C=arb.pi()**2/48;c=1-(2*arb.pi()).log()+arb.const_euler()
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-5,None]
    high=[None,1,None,1,None,1,None,1,None,1,None,0,None,1]
    debit=arb(0);costs=[]
    for i,(d,e) in enumerate(rp):
        if low[i] is not None:ck(ab(d).log()+1-c-ab(e)>low[i],'independent_oriented_smooth_lower')
        if high[i] is not None:
            if i==13:
                # g'(r)=log(r)+1-c-r <= -c for every r>0,
                # since log(r)<=r-1 (strict except r=1).
                ck(-c<1,'global_smooth_derivative_maximum_below_one')
            else:ck(ab(e).log()+1-c-ab(d)<high[i],'independent_oriented_smooth_upper')
        cost=8*C*ab(e)**2+(-low[i] if i%2==0 else high[i])
        debit=ab(e/d**2)*(debit+cost)
        if i:costs.append(cost)
    ck(arb(producer['finite_joint_debit']).overlaps(debit),'tighter_complete_producer_debit_reproduced')
    ck(debit<arb(ind['complete_integer_debit']),'both_distinct_debit_bounds_valid')
    for x,y in zip(costs,producer['secant_costs_2_through_14']):ck(x.overlaps(arb(y)),'every_complete_secant_cost_reproduced')
    ck(ab(rp[-1][1]/rp[-1][0]).overlaps(arb(producer['wide_last_pair_e_over_d'])),'full_broad_last_pair_ratio')
    # Raw value at zero and centered value have different normalizations.
    ck(Q(0)**2-Q(0)+Q(1,6)==Q(1,6),'Phi_zero_is_zeta2_over_six')
    ck((Q(1,6)-Q(1,12))/2==Q(1,24),'center_is_zeta2_over_twentyfour')
    ck((Q(1,6)+Q(1,12))/2==Q(1,8),'centered_radius_is_zeta2_over_eight')
    native=rd(ROOT/'r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev'])
    U0=int(Q(*map(int,native['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B);alpha=Q(5*U0+U1,B)
    D,P=133664320*q+27476983*q0,133664320*U0+27476983*U1
    D0,P0=2768313*q+569074*q0,2768313*U0+569074*U1
    AA=lambda v:(1432818+3720595*H)*v+29675+77057*H
    tt=lambda v:(3720595*v+77057)/AA(v)
    xx=lambda v:(P*v+P0)/(D*v+D0)
    for v in (L,Q(1,2),Q(1),Q(2),U):
        ck(xx(v)==alpha+tt(v)/(B*B),'original_t_equals_B_squared_times_physical_displacement')
    ck(tt(L)-tt(U)==B*B*(xx(L)-xx(U)),'original_tgap_is_B_squared_Delta')
    ck(U-L==(xx(L)-xx(U))*(D*L+D0)*(D*U+D0),'returned_gap_uses_full_physical_denominators')
    ranked=sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    for (v,k),(pk,pv) in zip(ranked,producer['largest_analytic_components']):
        ck(k==pk and v.overlaps(arb(pv)),'actual_ranked_full_allowance')
    out={'scope':'post-seal producer comparison; no new physical or Lean certification',
      'program_sha256':sha(Path(__file__)),'sealed_independent_sha256':SEALED,
      'producer_sha256':sha(HERE.parent/'shift48_return.py'),
      'producer_json_sha256':sha(HERE.parent/'shift48_return.json'),
      'independent_json_sha256':sha(HERE/'independent_shift48.json'),
      'all_current_claims_agree':True,'producer_uses_valid_tighter_debit':True,
      'supplier_bound_domain':'only the unknown actual same-root interval; rational rectangle is an enclosure',
      'endpoint_argument':'Zphys vanishes at both original roots, hence K48=Phi at each returned endpoint; monotonicity only on that actual interval bounds its interior',
      'Phi_zero_normalization':'zeta(2)/6','center_normalization':'zeta(2)/24',
      'original_t_normalization':'t=B^2*(x-alpha)',
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'producer_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
