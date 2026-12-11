"""Compare independently completed tenth returns and a future finite-bank plan.

No source node is acquired here. Infinite realization, original-pair exclusion
and Lean acceptance remain unproved. The scalar-radius diagnostic is limited
to the existing additive independent-error model.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()


def ck(v,label):
    assert v,label
    COUNTS[label]+=1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(v):
    v=Q(v)
    return arb(v.numerator)/v.denominator
def st(v): return v.str(170,more=True)


def independent_budget(phase,limit):
    """Compute the inherited midpoint dyadic budget without importing its code."""
    old,current=0,1
    aa,ss=phase.numerator,phase.denominator
    denominators=[1]
    digits=[]
    while aa:
        digit,remainder=divmod(ss,aa)
        digits.append(digit)
        old,current=current,digit*current+old
        denominators.append(current)
        ss,aa=aa,remainder
    boundary=next(i for i,q in enumerate(denominators) if q>limit)
    scale=2**160
    def up(v):
        v=Q(v)
        return Q((v.numerator*scale+v.denominator-1)//v.denominator,scale)
    c2=up(Q(limit,6*phase.denominator**2))
    c3=Q(0)
    for i in range(boundary):
        q,qn=denominators[i:i+2]
        copies=min(digits[i]-int(i==0),limit//q)
        centered_distance=q*q//4
        c2+=copies*up(Q(1,6*q)+Q(centered_distance,q*qn))
        c3+=copies*up(Q(1,8*q*q)+Q(centered_distance,2*q*qn))
    return c2,c3


def main():
    ctx.prec=60000
    owner=read('r649/twenty_integral_return.json')
    independent=read('r649/review/independent_tenth.json')
    source=read('r648/refined_source.json')
    previous=read('r647/refined_source.json')
    inp=read('r519/input.json')
    programs={'owner':'r649/twenty_integral_return.py',
              'independent':'r649/review/independent_tenth.py'}
    for key,result in [('owner',owner),('independent',independent)]:
        ck(result['program_sha256']==sha(ROOT/programs[key]),'executed_program_hash_binding')
        for path,digest in result['supplier_sha256'].items():
            ck(sha(ROOT/path)==digest,'all_actual_dependency_sha_bindings')
    ck(independent['owner_r649_artifacts_read'] is False,'review_completed_before_owner_access')
    for path,digest in independent['supplier_sha256'].items():
        ck(owner['supplier_sha256'][path]==digest,'identical_original_input_and_supplier_hashes')
    digest=hashlib.sha256(json.dumps(source['error_components'],sort_keys=True).encode()).hexdigest()
    ck(digest==owner['error_components_sha256'],'all_twenty_unchanged_debit_strings_hash')
    ck(len(source['error_components'])==20,'exactly_twenty_complete_analytic_debits')
    debit_strings={}
    for key,value in source['error_components'].items():
        ck(arb(value)>0,'every_unchanged_analytic_debit_positive')
        debit_strings[key]=hashlib.sha256(value.encode()).hexdigest()
        if key not in ('left','odd_left'):
            ck(value==previous['error_components'][key],'all_eighteen_inherited_debits_byte_exact')
    ck(source['reverse_conversion_explicit_radius']==previous['reverse_conversion_explicit_radius'],
       'actual_reverse_conversion_metadata_preserved')
    ck(arb(source['finite_grid']).rad()>=arb(previous['finite_grid']).rad(),
       'actual_inherited_serialized_finite_radius_preserved')
    analytic=sum((arb(v).upper() for v in source['error_components'].values()),arb(0))
    complete=(arb(source['finite_grid'])+arb(0,analytic.upper())).union(arb(source['complete_source']))
    ck(analytic.overlaps(arb(owner['complete_analytic_radius'])),'full_analytic_radius')
    ck(source['full_infinite_source_tail_retained'] and
       source['old_coarse_complete_source_unioned_into_fine'] is False,
       'full_infinite_tail_without_obsolete_source_union')
    ck((source['K_bits'],source['B_bits'],source['h'],source['strip_half_width'])==
       (488,504,'1/360','3*pi/8'),'unchanged_literal_source_parameters')
    for k in ['safe_Z_band','integral_terms','raw_offsets','all_twenty_allowances_retained',
              'literal_N_changed','original_pair_excluded','physical_realization_verified',
              'Lean_acceptance_claimed']:
        ck(owner[k]==independent[k],'matching_result_scope_and_boundaries')
    for k in ['original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed',
              'fixed_T0_changed','literal_N_changed']:
        ck(owner[k] is False,'no_false_completion_or_changed_target')
    ck(owner['verified_metric_delta']==0,'no_uncompiled_metric_gain')
    ck(owner['integral_terms']==20 and owner['raw_offsets']==9 and
       independent['intermediate_signed_errors_cancelled']==8,'complete_return_inventory')
    scalar_pairs=[('sharp_joint_lambda_coefficient','sharp_joint_lambda_coefficient'),
                  ('finite_joint_debit','finite_joint_debit'),
                  ('necessary_gap_log_lower','necessary_gap_log_lower'),
                  ('gain_over_inherited','gain_over_inherited'),
                  ('literal_N_tail_upper','new_literal_N_tail_upper'),
                  ('parent_straddle_log_window_lower','parent_straddle_log_window_lower'),
                  ('actual_finite_radius','actual_serialized_finite_radius'),
                  ('single_radius_separation_threshold','independent_radius_separation_threshold'),
                  ('largest_three_debits','three_largest_analytic_component_sum'),
                  ('three_component_obstruction_margin','three_component_obstruction_margin')]
    for left,right in scalar_pairs:
        ck(arb(owner[left]).overlaps(arb(independent[right])),'matching_directed_scalar_conclusion')
    for left,right in zip(owner['actual_Z_band'],independent['actual_Z_band']):
        ck(arb(left).overlaps(arb(right)),'both_same_root_band_endpoints')
    for left,right in zip(owner['same_T0_parent_level_bounds'],independent['same_T0_parent_level_bounds']):
        ck(arb(left).overlaps(arb(right)),'both_complete_parent_level_endpoints')
    ck(owner['parent_level_contains_zero'] is True and
       independent['same_T0_parent_level_contains_zero'] is True,'next_parent_unresolved')
    integer_pairs=[('K9_derivative_error_bound','derivative_error_bound'),
                   ('complete_K9_derivative_debit','derivative_error_budget'),
                   ('parent_physical_denominator_digits','next_parent_physical_denominator_digits'),
                   ('parent_original_H_denominator_digits','next_parent_original_H_denominator_digits')]
    for left,right in integer_pairs:
        ck(owner[left]==independent[right],'matching_exact_integer_conclusion')
    ck(owner['parent_physical_denominator_digits']==1461 and
       owner['parent_original_H_denominator_digits']==4096,'both_full_physical_denominator_sizes')
    for left,right in [('next_actual_parent_Z','next_parent_Z'),
                       ('next_actual_parent_native_w','next_parent_native_w'),
                       ('next_parent_modular_inverse_native','next_parent_modular_inverse')]:
        ck(owner[left]==independent[right],'same_literal_next_parent')
    ck(owner['assertions']['actual_K9_strictly_increases_between_same_roots']==1 and
       independent['assertions']['actual_K9_strictly_increases_between_same_roots']==1,
       'supplier_monotonicity_domain_is_same_root_interval')
    ck(owner['assertions']['centered_integral_kernel_has_fixed_sign']==9,
       'nine_centered_integral_kernels_keep_signed_cancellation')

    lo,hi=map(arb,owner['same_T0_parent_level_bounds'])
    threshold=min(-lo,hi)/2
    ranked=sorted(((arb(v).upper(),k) for k,v in source['error_components'].items()),
                  key=lambda x:float(x[0]),reverse=True)
    top3=sum((v for v,k in ranked[:3]),arb(0))
    top4=sum((v for v,k in ranked[:4]),arb(0))
    ck(top3<threshold<top4,'minimal_four_analytic_components_in_scalar_radius_model')
    ck(arb(source['finite_grid']).rad()<ranked[2][0],
       'actual_finite_radius_cannot_invalidate_top_three_obstruction')
    ck(arb(owner['largest_four_debits']).overlaps(top4),'complete_four_largest_debit_sum')
    ck(owner['proposal_dependency_sha256']==sha(ROOT/'r563/denominator_discrepancy.py'),
       'proposal_actual_discrepancy_source_hash')
    phase=Q(int(inp['A']),int(inp['S']))
    aphys=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    expected=[('omitted_r632_cutoff_increment',472,480,-29159),
              ('omitted_r593_cutoff_increment',416,424,-25533),
              ('omitted_r608_cutoff_increment',456,464,-28099),
              ('omitted_r602_cutoff_increment',432,440,-26553)]
    ck([x[0] for x in expected]==[k for v,k in ranked[:4]],'proposed_four_actual_largest_debits')
    ck(len(owner['next_four_historical_banks'])==4,'four_proposed_complete_historical_banks')
    proposal=[]
    total_residual=arb(0)
    total_nodes=0
    for actual,(key,ob,nb,last) in zip(owner['next_four_historical_banks'],expected):
        ck((actual['debit'],actual['old_bits'],actual['new_bits'],actual['first_j'])==
           (key,ob,nb,last+1),'literal_historical_stage_and_first_omitted_node')
        ck(actual['source_spacing']=='1/90' and actual['actual_weight']=='1/360',
           'historical_spacing_and_current_lattice_weight')
        ck(Q(1,360)/Q(1,90)==Q(1,4),'quarter_weight_comes_from_actual_spacing_ratio')
        C2,C3=map(ab,independent_budget(phase,2**nb))
        n0=arb(2**ob+1)
        rational_mean=Q(2**nb-2**ob,12*phase.denominator**2)
        ck(rational_mean>0,'rational_mean_not_dropped')
        prefactor=C2+ab(rational_mean)+abs(aphys)*C3/(3*n0)
        def tail(j):
            T=(arb(j)/90).exp()
            return prefactor*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(tail(last).overlaps(arb(source['error_components'][key])),
           'independent_reconstruction_of_current_complete_quarter_tail')
        end=last+1
        while not tail(end)<arb('1e-292'):end+=1
        ck(end==actual['last_j'] and end-last==actual['nodes'],
           'independent_minimal_residual_endpoint_and_node_count')
        ck(tail(end)<arb('1e-292')<tail(end-1),'strict_per_stage_complete_residual_target')
        ck(tail(end).upper().overlaps(arb(actual['complete_residual_upper'])),
           'matching_complete_proposed_residual_upper')
        for j in range(last+1,end+1):
            ck(n0*(arb(j)/90).exp()>3,'every_proposed_node_in_inherited_monotonicity_domain')
        total_residual+=tail(end).upper()
        total_nodes+=end-last
        proposal.append({'debit':key,'first_j':last+1,'last_j':end,'nodes':end-last,
                         'old_bits':ob,'new_bits':nb,'spacing':'1/90','weight':'1/360',
                         'rational_mean':str(rational_mean),'complete_residual_upper':st(tail(end).upper())})
    ck(total_nodes==26,'exact_proposed_twenty_six_actual_nodes')
    ck(total_residual<arb('4e-292'),'four_complete_proposed_residuals_total')
    ck(top4-total_residual>threshold,'best_case_scalar_refinement_threshold_is_cleared')
    ck(not any(k in owner for k in ['acquired_nodes','new_signed_nodes','acquired_signed_block']),
       'proposed_banks_are_not_claimed_as_acquired')
    out={'scope':'finite comparison of two conditional twenty-integral returns and future bank proposal',
         'program_sha256':sha(Path(__file__)),
         'owner_program_sha256':owner['program_sha256'],
         'independent_program_sha256':independent['program_sha256'],
         'owner_result_sha256':sha(ROOT/'r649/twenty_integral_return.json'),
         'independent_result_sha256':sha(ROOT/'r649/review/independent_tenth.json'),
         'actual_source_sha256':sha(ROOT/'r648/refined_source.json'),
         'all_twenty_debit_strings_sha256':digest,'individual_debit_string_sha256':debit_strings,
         'complete_effective_source':st(complete),'actual_serialized_finite_radius':st(arb(source['finite_grid']).rad()),
         'same_root_derivative_domain_only':True,'original_N_retained':True,
         'three_component_scalar_obstruction_margin':st(threshold-top3),
         'next_four_historical_banks':proposal,'proposed_nodes_total':total_nodes,
         'complete_proposed_residuals_total_upper':st(total_residual.upper()),
         'four_component_best_case_threshold_margin':st(top4-total_residual-threshold),
         'actual_nodes_acquired':0,'actual_sign_separation_claimed':False,
         'inherited_finite_uncertainty_must_be_retained':True,
         'physical_realization_verified':False,'original_pair_excluded':False,
         'Lean_acceptance_claimed':False,'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'compare_tenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['proposed_nodes_total','complete_proposed_residuals_total_upper',
          'four_component_best_case_threshold_margin','three_component_scalar_obstruction_margin',
          'total_assertions']},indent=2),flush=True)


if __name__=='__main__':main()
