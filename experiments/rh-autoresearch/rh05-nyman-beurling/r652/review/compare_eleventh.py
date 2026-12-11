"""Independent comparison of conditional eleventh returns and future two-tail plan.

No source nodes are acquired. Finite controls do not prove physical realization,
reciprocity, original-pair exclusion or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def budget(phase,limit):
    aa,ss=phase.numerator,phase.denominator
    prev,cur=0,1;den=[1];digits=[]
    while aa:
        digit,r=divmod(ss,aa);digits.append(digit)
        prev,cur=cur,digit*cur+prev;den.append(cur);ss,aa=aa,r
    boundary=next(i for i,q in enumerate(den) if q>limit)
    scale=2**160
    def up(x):
        x=Q(x);return Q((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    c2=up(Q(limit,6*phase.denominator**2));c3=Q(0)
    for i in range(boundary):
        q,qn=den[i:i+2];copies=min(digits[i]-int(i==0),limit//q);cd=q*q//4
        c2+=copies*up(Q(1,6*q)+Q(cd,q*qn))
        c3+=copies*up(Q(1,8*q*q)+Q(cd,2*q*qn))
    return c2,c3

def main():
    ctx.prec=60000
    own=read('r652/twenty_two_integral_return.json');ind=read('r652/review/independent_eleventh.json')
    src=read('r651/refined_source.json');inp=read('r519/input.json')
    for result,program in [(own,'r652/twenty_two_integral_return.py'),(ind,'r652/review/independent_eleventh.py')]:
        ck(result['program_sha256']==sha(ROOT/program),'executed_program_hash')
        for p,h in result['supplier_sha256'].items():ck(sha(ROOT/p)==h,'current_supplier_hash')
    ck(ind['owner_r652_artifacts_read'] is False,'review_completed_before_owner_access')
    ck(own['supplier_sha256']==ind['supplier_sha256'],'same_literal_sources_and_suppliers')
    digest=hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()
    ck(digest==own['error_components_sha256'],'all_twenty_debit_strings_hash')
    ck(len(src['error_components'])==20,'twenty_debit_inventory')
    for v in src['error_components'].values():ck(arb(v)>0,'positive_analytic_debits')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'literal_infinite_tail_and_no_coarse_union')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(488,504,'1/360','3*pi/8'),'literal_source_cutoffs')
    for k in ['safe_V11_band','all_twenty_allowances_retained','literal_N_changed','fixed_T0_changed','integral_terms','raw_offsets','original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed']:
        ck(own[k]==ind[k],'matching_exact_result_scope')
    ck(own['physical_orientation']==-1 and own['verified_metric_delta']==0,'no_uncompiled_metric_gain_and_negative_orientation')
    ck(ind['intermediate_signed_errors_cancelled']==9 and own['integral_terms']==22 and own['raw_offsets']==10,'complete_return_inventory')
    scalar=[('sharp_joint_lambda_coefficient','sharp_joint_lambda_coefficient'),('finite_joint_debit','finite_joint_debit'),
      ('necessary_gap_log_lower','necessary_gap_log_lower'),('gain_over_inherited','gain_over_inherited'),
      ('literal_N_tail_upper','literal_N_tail_upper'),('parent_straddle_log_window_lower','parent_straddle_log_window_lower'),
      ('single_radius_separation_threshold','independent_radius_separation_threshold')]
    exact_strings=True
    for a,b in scalar:
        ck(arb(own[a]).overlaps(arb(ind[b])),'directed_scalar_overlap');exact_strings &= own[a]==ind[b]
    for a,b in zip(own['actual_V11_band'],ind['actual_V11_band']):
        ck(arb(a).overlaps(arb(b)),'both_same_original_root_band_endpoints');exact_strings &= a==b
    for a,b in zip(own['parent_level_bounds'],ind['same_T0_parent_level_bounds']):
        ck(arb(a).overlaps(arb(b)),'both_complete_parent_level_endpoints');exact_strings &= a==b
    ck(exact_strings,'all_compared_scalar_serializations_identical')
    for a,b in [('K10_derivative_error_bound','derivative_error_bound'),('complete_K10_derivative_debit','derivative_error_budget'),
      ('parent_physical_denominator_digits','next_parent_physical_denominator_digits'),('parent_original_H_denominator_digits','next_parent_original_H_denominator_digits'),
      ('next_parent_V11','next_parent_V11'),('next_parent_native_w','next_parent_native_w'),('parent_modular_inverse','next_parent_modular_inverse')]:
        ck(own[a]==ind[b],'matching_exact_integer_and_parent_result')
    ck(own['parent_level_contains_zero'] and ind['same_T0_parent_level_contains_zero'],'unresolved_parent_level')
    ck(own['parent_physical_denominator_digits']==1462 and own['parent_original_H_denominator_digits']==4097,'full_denominator_sizes')
    ck(own['assertions']['actual_K10_decreases_between_same_roots']==1 and ind['assertions']['actual_K10_decreases_between_same_roots']==1,'same_root_supplier_domain_only')
    ck(ind['assertions']['negative_secant_leading_sign']==1,'actual_S10_has_negative_lambda_coefficient')
    ck(own['assertions']['ordered_pair_with_signed_kernel']==10 and ind['assertions']['complete_ordered_fixed_sign_kernel_pairs']==10,'ten_signed_kernel_pairs')
    finite=arb(src['finite_grid']);analytic=sum((arb(v).upper()for v in src['error_components'].values()),arb(0))
    ck(finite.rad().overlaps(arb(own['actual_finite_radius'])),'serialized_finite_radius_preserved')
    ck(analytic.overlaps(arb(own['complete_analytic_radius'])),'complete_analytic_radius')
    threshold=arb(ind['independent_radius_separation_threshold'])
    ranked=sorted(((arb(v).upper(),k)for k,v in src['error_components'].items()),key=lambda x:float(x[0]),reverse=True)
    top2=ranked[0][0]+ranked[1][0]
    ck(ranked[0][0]<threshold<top2,'exact_single_analytic_obstruction_and_two_tail_potential')
    for v,k in ranked:ck(v<threshold,'each_analytic_component_insufficient_alone')
    ck(own['components_insufficient_singly_in_independent_radius_model']==20,'all_twenty_analytic_components_insufficient_alone')
    ck(finite.rad()>threshold,'inherited_finite_radius_cannot_be_silently_discarded')
    phase=Q(int(inp['A']),int(inp['S']));aphys=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    r640=read('r640/refined_source.json');r641=read('r641/refined_source.json')
    expected=[('omitted_new_cutoff_increment',408,416,r640['stages']['omitted_new_cutoff_increment']['last_j']),
              ('omitted_r641_cutoff_increment',480,488,r641['last_j'])]
    ck([k for k,ob,nb,j in expected]==[k for v,k in ranked[:2]],'two_actual_largest_analytic_tails')
    proposals=[];residual=arb(0);nodes=0
    for key,ob,nb,last in expected:
        C2,C3=map(ab,budget(phase,2**nb));n0=arb(2**ob+1)
        mean=Q(2**nb-2**ob,12*phase.denominator**2)
        ck(mean>0,'positive_rational_mean_retained')
        pref=C2+ab(mean)+abs(aphys)*C3/(3*n0)
        def tail(j):
            tt=(arb(j)/90).exp()
            return pref*(-n0*tt).exp()*(tt*tt+2*tt/n0+2/n0**2)/4
        ck(tail(last).overlaps(arb(src['error_components'][key])),'current_complete_quarter_weighted_tail_reconstructed')
        end=last
        while not tail(end)<arb('1e-294'):end+=1
        ck(tail(end)<arb('1e-294')<tail(end-1),'minimal_complete_tail_endpoint')
        for j in range(last+1,end+1):ck(n0*(arb(j)/90).exp()>3,'all_proposed_nodes_in_monotone_domain')
        residual+=tail(end).upper();nodes+=end-last
        proposals.append({'debit':key,'old_bits':ob,'new_bits':nb,'old_last_j':last,'first_j':last+1,'last_j':end,'nodes':end-last,
          'source_spacing':'1/90','actual_weight':'1/360','complete_residual_upper':st(tail(end).upper()),'previous_endpoint_tail':st(tail(end-1).upper())})
    ck(top2-residual>threshold,'potential_threshold_margin_after_complete_tail_replacement')
    for path,digest in own['proposal_dependency_sha256'].items():
        ck(digest==sha(ROOT/path),'actual_proposal_dependency_hash')
    ck(len(own['next_two_historical_banks'])==2,'two_complete_future_banks')
    for actual,expected in zip(own['next_two_historical_banks'],proposals):
        for key in ('debit','old_bits','new_bits','first_j','last_j','nodes','actual_weight'):
            ck(actual[key]==expected[key],'matching_literal_future_bank_field')
        ck(actual['coordinate_spacing']==expected['source_spacing']=='1/90','same_historical_grid_coordinate')
        ck(actual['complete_residual_upper']==expected['complete_residual_upper'],'identical_independent_complete_future_tail')
    ck(nodes==39,'exact_thirtynine_future_nodes')
    ck(own['assertions']['minus_Phi_secant_positive_leading_coefficient']==1,'normalized_minus_S10_positive_leading_sign')
    out={'scope':'finite comparison and proposed same-source two-tail acquisition, no acquired nodes','program_sha256':sha(Path(__file__)),
      'owner_program_sha256':own['program_sha256'],'independent_program_sha256':ind['program_sha256'],
      'owner_result_sha256':sha(ROOT/'r652/twenty_two_integral_return.json'),'independent_result_sha256':sha(ROOT/'r652/review/independent_eleventh.json'),
      'actual_source_sha256':sha(ROOT/'r651/refined_source.json'),'all_twenty_debit_strings_sha256':digest,
      'actual_serialized_finite_radius':st(finite.rad()),'all_compared_scalar_serializations_identical':exact_strings,
      'same_root_supplier_domain_only':True,'complete_integral_terms':22,'complete_raw_offsets':10,'cancelled_internal_signed_errors':9,
      'single_analytic_component_obstruction_margin':st(threshold-ranked[0][0]),'two_analytic_components_sum':st(top2),
      'next_two_historical_banks':proposals,'proposed_nodes_total':nodes,'complete_proposed_residual_total_upper':st(residual.upper()),
      'two_component_best_case_threshold_margin':st(top2-residual-threshold),'actual_nodes_acquired':0,'actual_sign_separation_claimed':False,
      'inherited_finite_uncertainty_must_be_retained':True,'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'compare_eleventh.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k]for k in ['next_two_historical_banks','proposed_nodes_total','complete_proposed_residual_total_upper','two_component_best_case_threshold_margin','single_analytic_component_obstruction_margin','total_assertions']},indent=2),flush=True)
if __name__=='__main__':main()
