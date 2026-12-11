"""Bind independent ninth-return support and check the next finite acquisition.

The acquisition is only a plan. Signed new values, infinite reconstruction,
original-pair exclusion and Lean acceptance remain unverified.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()


def ck(v,label):
    assert v,label
    COUNTS[label]+=1


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads((ROOT/path).read_text())
def st(x):return x.str(160,more=True)


def main():
    ctx.prec=60000
    owner=read('r646/eighteen_integral_return.json')
    independent=read('r646/review/independent_ninth.json')
    src=read('r645/refined_source.json')
    op=ROOT/'r646/eighteen_integral_return.py'
    ip=HERE/'independent_ninth.py'
    ck(owner['program_sha256']==sha(op),'executed_owner_source_hash')
    ck(independent['program_sha256']==sha(ip),'executed_independent_source_hash')
    ck(independent['owner_r646_artifacts_read'] is False,
       'independent_first_executed_result_precedes_owner_access')
    ck(len(owner['supplier_sha256'])==len(independent['supplier_sha256'])==6,
       'all_six_supplier_inputs_present')
    ck(owner['supplier_sha256']==independent['supplier_sha256'],
       'same_complete_six_supplier_dictionary')
    for path,digest in owner['supplier_sha256'].items():
        ck(sha(ROOT/path)==digest,'every_actual_supplier_hash')
    ck(owner['input_sha256']==src['input_sha256']==
       owner['supplier_sha256']['r519/input.json'],'same_literal_original_input')
    digest=hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()
    ck(owner['error_components_sha256']==digest,'all_twenty_exact_error_strings_bound')
    ck(len(src['error_components'])==20,'all_twenty_error_components_present')
    for value in src['error_components'].values():ck(arb(value)>0,'every_analytic_debit_positive')
    mapping={'sharp_joint_lambda_coefficient':'sharp_joint_lambda_coefficient',
       'finite_joint_debit':'finite_joint_debit','necessary_gap_log_lower':'necessary_gap_log_lower',
       'gain_over_inherited':'gain_over_inherited','literal_N_tail_upper':'new_literal_N_tail_upper',
       'parent_straddle_log_window_lower':'parent_straddle_log_window_lower'}
    for key,other in mapping.items():
        ck(arb(owner[key]).overlaps(arb(independent[other])),
           'independent_complete_numerical_value_agrees')
    for key in ('actual_J_band','same_T0_parent_level_bounds'):
        for a,b in zip(owner[key],independent[key]):
            ck(arb(a).overlaps(arb(b)),'both_independent_endpoint_values_agree')
    ck(owner['safe_J_band']==independent['safe_J_band'],'same_outward_rational_rectangle')
    equal={'next_actual_parent_J':'next_parent_J','next_actual_parent_native_w':'next_parent_native_w',
       'parent_physical_denominator_digits':'next_parent_physical_denominator_digits',
       'parent_original_H_denominator_digits':'next_parent_original_H_denominator_digits',
       'K8_derivative_error_bound':'derivative_error_bound',
       'complete_K8_derivative_debit':'derivative_error_budget',
       'parent_level_contains_zero':'same_T0_parent_level_contains_zero'}
    for key,other in equal.items():ck(owner[key]==independent[other],'complete_structural_results_agree')
    for key in ('all_twenty_allowances_retained','literal_N_changed',
                'original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed'):
        ck(owner[key]==independent[key],'same_exact_claim_boundary')
    ck(owner['fixed_T0_changed'] is False and owner['verified_metric_delta']==0,
       'same_level_and_no_unearned_milestone')
    ck(owner['integral_terms']==18 and owner['raw_offsets']==8 and
       independent['intermediate_signed_errors_cancelled']==7,
       'complete_eighteen_integral_eight_offset_even_parity_return')
    ck(owner['total_assertions']==sum(owner['assertions'].values()) and
       independent['total_assertions']==sum(independent['assertions'].values()),
       'both_executed_assertion_totals')
    a,b=map(arb,independent['same_T0_parent_level_bounds'])
    center=(a+b)/2
    radius=(b-a)/2
    threshold=(radius-abs(center))/2
    ck(arb(owner['single_radius_separation_threshold']).overlaps(threshold),
       'complete_serialized_physical_radius_threshold_agrees')
    finite=arb(src['finite_grid']).rad()
    raw=arb(src['raw_finite_radius'])
    ck(finite>=raw and arb(owner['actual_finite_radius']).overlaps(finite),
       'serialized_finite_radius_retained_instead_of_smaller_raw_metadata')
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    prethreshold=(finite+analytic-abs(center))/2
    ck(prethreshold<threshold,'pre_serialization_and_complete_physical_radius_are_distinct')
    left=arb(src['error_components']['second_odd_left'])
    ck(left>threshold>finite,'only_largest_debit_can_pass_single_radius_diagnostic')
    for key,value in src['error_components'].items():
        if key!='second_odd_left':
            ck(arb(value)<threshold,'every_other_nineteen_single_analytic_debits_obstructed')
    ck(owner['single_component_signed_refinement_obstructed'] is False,
       'no_blanket_single_component_obstruction')
    first,last,step,count=owner['next_omitted_odd_bank']
    nodes=list(range(first,last+1,step))
    ck((first,last,step,count)==(-121343,-120625,2,360) and len(nodes)==count,
       'complete_next_360_node_bank')
    ck(all(j%2 and j<-120623 for j in nodes),
       'every_acquired_node_belongs_to_actual_omitted_second_odd_tail')
    ck(nodes[-1]+2==-120623 and nodes[0]-2==-121345,
       'no_gap_at_old_boundary_and_complete_new_omitted_halfline')
    ck(Q(-120623-first,360)==2,'new_boundary_is_two_log_units_left')
    ck(all(v-u==2 for u,v in zip(nodes,nodes[1:])),
       'all_following_intervals_are_disjoint_and_adjacent')
    # L(T)=a1*T+a2*T^2+a3*T^3 has nonnegative coefficients.
    # The following intervals bound the complete remaining odd halfline by
    # L(exp(first/360))/2. Every monomial contracts by at most exp(-2).
    for degree in (1,2,3):
        ck(degree==1 or (-arb(2*degree)).exp()<(-arb(2)).exp(),
           'every_nonnegative_left_primitive_monomial_contracts')
    residual=(-arb(2)).exp()*left
    budget=left-threshold
    ck(residual<arb('0.676e-291')<budget and budget>arb('0.888e-291'),
       'complete_residual_clears_conservative_single_component_budget')
    ck(arb(owner['next_complete_left_tail_universal_upper']).overlaps(residual) and
       arb(owner['next_best_case_left_tail_threshold']).overlaps(budget),
       'owner_complete_residual_and_budget_agree')
    ck(arb(2)**488*(arb(last)/360).exp()<1024,
       'all_selected_nodes_require_full_K_not_an_unjustified_adaptive_cutoff')
    # A scalar countermodel shows why unioning the obsolete coarse interval
    # would retain its old radius after signed source information is acquired.
    old_interval=arb(0,4);new_interval=arb(1,1)
    ck(old_interval.union(new_interval).rad()>new_interval.rad(),
       'obsolete_old_source_union_can_destroy_a_valid_refinement')
    # Source-tail and nineteen other obligations remain outside the selected
    # replacement. No grid has been interlaced, so there is no factor 1/2.
    ck(src['error_components']['source']==read('r643/refined_source.json')['error_components']['source'],
       'full_infinite_source_tail_stays_byte_exact')
    oldrad=Q(3,7);newnode=Q(2,13)
    ck(oldrad+newnode>oldrad/2+newnode,
       'countermodel_forbidden_halving_of_inherited_finite_radius')
    # Exact FTC composition: Jk'(r)=r^k Phi(1/r). At r=1/J the
    # boundary source is Phi(J), and never Phi(1/J).
    J=s.symbols('J',positive=True)
    for m in range(1,10):
        I1=lambda r:r**(m+2)/(m+2)
        I2=lambda r:r**(m+3)/(m+3)
        integral_part=6*J**3*I2(1/J)-2*J**2*I1(1/J)
        expected=18*J**2*I2(1/J)-4*J*I1(1/J)-4*J**(-m)/J
        wrong=18*J**2*I2(1/J)-4*J*I1(1/J)-4*J**m/J
        ck(s.cancel(s.diff(integral_part,J)-expected)==0,
           'exact_integrand_boundary_is_Phi_of_J')
        ck(s.cancel((s.diff(integral_part,J)-wrong).subs(J,s.Rational(21,10)))!=0,
           'counterexample_to_oracle_Phi_of_reciprocal_J_objection')
    for test in [arb(owner['necessary_gap_log_lower'])>arb('1.46846794351976e4091'),
                 arb(owner['literal_N_tail_upper'])<arb('4.864e-2920'),
                 a>arb('-8.20318873761363e-291'),b<arb('4.79968119501380e-290'),
                 arb(owner['parent_straddle_log_window_lower'])>arb('1.46957676614999e4092'),
                 residual<arb('6.75380999461513e-292'),budget>arb('8.88833724366153e-292'),
                 arb(owner['gain_over_inherited'])>arb('2.10049182855437')]:
        ck(test,'printed_outward_bound_is_directed_and_valid')
    result={'scope':'independent comparison and conditional next-acquisition plan',
       'program_sha256':sha(Path(__file__)),
       'executed_source_sha256':{str(op.relative_to(ROOT)):sha(op),str(ip.relative_to(ROOT)):sha(ip)},
       'executed_result_sha256':{'r646/eighteen_integral_return.json':sha(ROOT/'r646/eighteen_integral_return.json'),
                                'r646/review/independent_ninth.json':sha(HERE/'independent_ninth.json')},
       'supplier_sha256':owner['supplier_sha256'],'error_components_sha256':digest,
       'complete_physical_radius_threshold':st(threshold),
       'pre_serialization_radius_threshold':st(prethreshold),'serialized_finite_radius':st(finite),
       'raw_finite_radius_metadata':st(raw),'next_bank':[first,last,step,count],
       'universal_complete_residual':st(residual),'conservative_reduction_budget':st(budget),
       'new_source_serialization_only':True,'old_source_union_required':False,
       'all_other_nineteen_debits_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
       'new_signed_values_acquired':False,'physical_realization_verified':False,
       'original_pair_excluded':False,'Lean_acceptance_claimed':False,
       'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'compare_ninth.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['complete_physical_radius_threshold',
       'universal_complete_residual','conservative_reduction_budget','total_assertions']},indent=2))


if __name__=='__main__':main()
