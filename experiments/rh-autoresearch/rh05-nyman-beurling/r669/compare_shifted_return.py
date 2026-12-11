"""Compare sealed complete-return evidence and propose one actual historical node.

No signed value is acquired. All infinite physical bridges remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SEALED='b6d2413f4b6e93f355fca7a90c38f6dca246258649d68044aa9762c3497c94ab'
C=Counter()
def ck(value,key):
    assert value,key
    C[key]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def st(v):return v.str(180,more=True)
def ab(v):
    v=Q(v);return arb(v.numerator)/v.denominator

def main():
    ctx.prec=60000
    paths=('shifted_return.py','shifted_return.json',
           'review/independent_shifted_return.py','review/independent_shifted_return.json',
           'review/check_next_difference_proposal.py','review/next_difference_proposal.json')
    own,rev=[json.loads((HERE/p).read_text()) for p in (paths[1],paths[3])]
    ck(own['program_sha256']==sha(HERE/paths[0]),'current_owner_program_bound')
    ck(rev['program_sha256']==SEALED==sha(HERE/paths[2]),'sealed_independent_program_bound')
    ck(rev['owner_r669_outputs_read'] is False,'independent_outputs_blind_before_sealing')
    for data in (own,rev):
        for path,digest in data['dependency_sha256'].items():
            ck(sha(ROOT/path)==digest,'fixed_input_bytes_bound')
    for path,digest in own['dependency_sha256'].items():
        ck(rev['dependency_sha256'][path]==digest,'same_complete_inputs')
    src=read('r668/refined_source.json');old=read('r667/refined_source.json')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for k,v in src['error_components'].items():
        ck(v==old['error_components'][k] and arb(v)>0,'twenty_positive_strings_unchanged')
    for k in ('finite_grid','reconstructed_R630_parts','reverse_conversion_explicit_radius'):
        ck(src[k]==old[k],'same_actual_finite_and_reverse_conversion_leaves')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],
       'actual_reverse_conversion_leaf_present')
    for av,bv in zip(own['actual_shifted_return_band'],rev['actual_root_v_band']):
        ck(arb(av).overlaps(arb(bv)),'same_direct_original_root_band')
    for k in ('sharp_joint_lambda_coefficient','literal_N_tail_upper'):
        ck(arb(own[k]).overlaps(arb(rev[k])),'same_geometric_coefficient_and_physical_N_tail')
    ck(arb(own['finite_joint_debit'])<arb(rev['complete_integer_debit']),
       'independent_integer_debit_validly_larger')
    ck(arb(own['necessary_gap_log_lower']).overlaps(arb(rev['current_necessary_gap_log_lower'])),
       'same_directed_complete_new_gap_bound')
    ck(arb(own['necessary_gap_log_lower'])>arb('1.92441435894061e4093'),
       'safe_common_current_lower_bound')
    ck(arb(own['retained_necessary_gap_log_lower']).overlaps(arb(rev['inherited_necessary_gap_log_lower'])) and
       arb(own['retained_necessary_gap_log_lower'])>arb('3.57218044054884e4094'),
       'stronger_inherited_barrier_retained')
    ck(arb(own['necessary_gap_log_lower'])<arb(own['retained_necessary_gap_log_lower']),
       'legal_new_depth_not_claimed_as_uniform_gain')
    ck(own['numerator_chain']==rev['numerator_pairs'],'all_fifteen_actual_affine_numerators')
    ck(rev['whole_rectangle_signchange']==[False]*13+[True],'only_last_complete_kernel_changes_sign')
    ck(own['complete_K14_derivative_debit']==rev['complete_derivative_debit']=='589338232508027/2' and
       own['K14_derivative_error_bound']==rev['derivative_error_bound']==2**49,
       'same_complete_actual_derivative_bound')
    for data in (own,rev):
        ck((data['integral_terms'],data['raw_offsets'],data['physical_orientation'])==(30,14,-1),
           'complete_negative_physical_return')
        ck(not any(data[k] for k in ('literal_N_changed','fixed_T0_changed','physical_realization_verified',
                                  'original_pair_excluded','Lean_acceptance_claimed')),
           'all_physical_and_Lean_boundaries_explicit')
    ck(own['next_parent_native_w']==rev['next_parent_native_w']=='26907909/130896007',
       'same_next_interior_native_parent')
    lo,hi=map(arb,own['parent_level_bounds'])
    ck(lo<0<hi and own['parent_level_contains_zero'],'complete_next_parent_remains_unresolved')
    ck((own['parent_physical_denominator_digits'],own['parent_original_H_denominator_digits'])==(1464,4098),
       'both_full_original_denominator_sizes')
    # Complete historical K440-to-K448 difference tail, including the mean and
    # the finite Abel terminal term; no future signed value is evaluated.
    ctx.prec=4096
    inp=read('r519/input.json');phase=Q(int(inp['A']),int(inp['S']))
    aa=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    spec=spec_from_file_location('r669_prefix_bound',ROOT/'r563/denominator_discrepancy.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    budget=mod.budget(phase,2**448)
    stage=read('r651/refined_source.json')['stages']['omitted_r605_cutoff_increment']
    ck((stage['old_bits'],stage['new_bits'],stage['last_j'])==(440,448,-27056),
       'actual_acquired_historical_boundary')
    ck(str(budget['C2'])==stage['C2'] and str(budget['C3'])==stage['C3'],
       'recomputed_complete_prefix_budgets')
    c2,c3=ab(budget['C2']),ab(budget['C3']);n0=arb(2**440+1)
    mean=arb(2**448-2**440)/(12*arb(phase.denominator)**2)
    def tail(j):
        t=(arb(j)/90).exp()
        ck(n0*t>3,'complete_decreasing_historical_tail_domain')
        return (c2+mean+abs(aa)*c3/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)/4
    old_tail=arb(src['error_components']['omitted_r605_cutoff_increment'])
    ck(old_tail.contains(tail(-27056)),'actual_saved_complete_quarter_weight_tail')
    new_tail=tail(-27055);threshold=arb(own['single_radius_separation_threshold'])
    reduction=old_tail-new_tail
    ck(new_tail<arb('3.80065805647887e-295'),'safe_complete_new_tail')
    ck(reduction>threshold>0,'potential_single_node_reduction_exceeds_scalar_threshold')
    nominal_upper=hi-old_tail+new_tail
    ck(nominal_upper<0,'zero_shift_prospective_upper_negative_not_a_signed_claim')
    ck(Q(-27055,90)==Q(-108220,360) and Q(1,360)/Q(1,90)==Q(1,4),
       'historical_coordinates_and_quarter_density_distinct')
    proposal={'replace_only':'omitted_r605_cutoff_increment','old_bits':440,'new_bits':448,
      'old_last_j':-27056,'first_j':-27055,'last_j':-27055,'nodes':1,
      'coordinate':'-27055/90','weight':'1/360','strict_remaining_indices':'j>-27055, coordinate j/90',
      'new_complete_residual':st(new_tail),'potential_radius_reduction':st(reduction),
      'single_radius_threshold':st(threshold),'zero_signed_shift_prospective_upper':st(nominal_upper),
      'future_signed_source_block_lower_sufficient_before_new_serialization':st(nominal_upper.upper()),
      'future_signed_node_acquired':False,'other_nineteen_allowances_unchanged':True,
      'complete_source_cutoffs_retained':[496,512]}
    unsigned=json.loads((HERE/'review/next_difference_proposal.json').read_text())
    ck(unsigned['program_sha256']==sha(HERE/'review/check_next_difference_proposal.py')==
       '1f9e4e71461779f29e3d1808dab5a352cf6504dff2bd5f0e1ef09be0dd02a9af',
       'independent_unsigned_proposal_checker_bound')
    ck((unsigned['grid_j'],unsigned['old_bits'],unsigned['new_bits'],unsigned['old_last_j'])==
       (-27055,440,448,-27056),'same_single_actual_historical_node')
    ck(Q(unsigned['coordinate'])==Q(-27055,90) and unsigned['actual_weight']=='1/360',
       'same_historical_coordinate_and_current_weight')
    for ours,theirs in ((new_tail,unsigned['new_tail']),
                        (reduction,unsigned['potential_radius_reduction']),
                        (threshold,unsigned['scalar_threshold'])):
        ck(ours.overlaps(arb(theirs)),'same_complete_independent_proposal_bounds')
    ck(not unsigned['signed_value_acquired'] and not unsigned['original_pair_excluded'] and
       not unsigned['Lean_acceptance_claimed'],'unsigned_proposal_scope_retained')
    out={'scope':'conditional finite comparison and one unacquired historical node proposal',
      'program_sha256':sha(Path(__file__)),
      'dependency_sha256':{p:sha(HERE/p) for p in paths},
      'source_sha256':sha(ROOT/'r668/refined_source.json'),
      'historical_stage_sha256':sha(ROOT/'r651/refined_source.json'),
      'prefix_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
      'safe_current_gap_log_lower':'1.92441435894061e4093','retained_gap_log_lower':'3.57218044054884e4094',
      'next_parent_native_w':own['next_parent_native_w'],'parent_level_contains_zero':True,
      'proposal':proposal,'original_pair_excluded':False,'physical_realization_verified':False,
      'Lean_acceptance_claimed':False,'verified_metric_delta':0,'assertions':dict(C),
      'total_assertions':sum(C.values()),
      'total_executed_overlapping_assertions':own['total_assertions']+rev['total_assertions']+unsigned['total_assertions']+sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('proposal','total_assertions','total_executed_overlapping_assertions')},indent=2))
if __name__=='__main__':main()
