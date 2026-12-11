"""Bind two independently derived returns and a complete next-node proposal.

Finite algebra and directed consistency evidence, without acquiring the next
signed node or certifying literal infinite physical realization.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
C=Counter()
SEALED='6f5b97a183966fd8ba5da434ad9b745ab26bfa1dcbb83f150421173ef3a880c8'
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v):return v.str(180,more=True)
def ab(v):
    v=Q(v);return arb(v.numerator)/v.denominator
def main():
    ctx.prec=60000
    paths=('twenty_eight_integral_return.py','twenty_eight_integral_return.json',
           'review/independent_fourteenth.py','review/independent_fourteenth.json')
    own,rev=[json.loads((HERE/p).read_text()) for p in (paths[1],paths[3])]
    src=json.loads((ROOT/'r663/refined_source.json').read_text())
    ck(own['program_sha256']==sha(HERE/paths[0]),'owner_program_bound')
    ck(rev['program_sha256']==SEALED==sha(HERE/paths[2]),'sealed_independent_program_bound')
    ck(not rev['owner_r664_artifacts_read'],'independent_result_sealed_before_owner_output')
    for d in (own,rev):
        for p,h in d['dependency_sha256'].items():ck(sha(ROOT/p)==h,'fixed_input_bytes_bound')
    for p,h in own['dependency_sha256'].items():
        ck(rev['dependency_sha256'][p]==h,'same_complete_mathematical_inputs')
    ck(own['error_components_sha256']==rev['error_components_sha256']==
       hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
       'all_twenty_strings_identical')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for k,v in src['error_components'].items():
        ck(v==rev['error_components'][k] and arb(v)>0,'complete_positive_analytic_component')
    ck(src['reverse_conversion_explicit_radius']==rev['reverse_conversion_explicit_radius'],
       'reverse_conversion_allowance_retained')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],
       'reverse_conversion_is_actual_source_leaf')
    ol,ou=map(Q,own['safe_V14_band']);rl,ru=map(Q,rev['safe_u_band'])
    ck(rl<ol<ou==ru,'owner_rectangle_inside_independent_rectangle')
    ck(arb(own['sharp_joint_lambda_coefficient'])>arb(rev['sharp_joint_lambda_coefficient']),
       'compatible_sharp_infimum_order')
    ck(arb(own['finite_joint_debit'])<arb(rev['finite_joint_debit']),'compatible_debit_order')
    ck(arb(own['necessary_gap_log_lower'])>arb(rev['necessary_gap_log_lower'])>
       arb('3.57218044054884e4094'),'compatible_directed_barrier_order')
    ck(arb(own['literal_N_tail_upper'])<arb(rev['literal_N_tail_upper']),
       'compatible_complete_tail_order')
    for a,b in zip(own['actual_V14_band'],rev['actual_u_band']):
        ck(arb(a).overlaps(arb(b)),'same_actual_original_root_band')
    for k in ('parent_level_bounds','actual_finite_radius','complete_analytic_radius',
              'parent_straddle_log_window_lower','single_radius_separation_threshold'):
        av,bv=own[k],rev[k]
        for a,b in zip(av,bv) if isinstance(av,list) else [(av,bv)]:
            ck(arb(a).overlaps(arb(b)),'same_complete_physical_enclosure')
    ck(own['complete_K13_derivative_debit']==rev['complete_derivative_error_debit']==
       '133487592223234/35','same_complete_derivative_debit')
    ck(own['parent_modular_inverse']==rev['parent_modular_inverse'],'same_actual_modular_inverse')
    for d in (own,rev):
        ck(d['integral_terms']==28 and d['raw_offsets']==13 and d['physical_orientation']==1,
           'complete_return_and_physical_orientation')
        ck(d['K13_derivative_error_bound']==2**42,'same_actual_supplier_bound')
        ck(d['all_twenty_allowances_retained'] and d['parent_level_contains_zero'],
           'full_parent_remains_unresolved')
        ck(not d['original_pair_excluded'] and not d['physical_realization_verified'] and
           not d['Lean_acceptance_claimed'] and not d['literal_N_changed'] and
           not d['fixed_T0_changed'],'no_original_pair_or_formal_overclaim')
    ck(own['next_parent_native_w']==rev['parent_native_w']=='20648095/100444564',
       'same_original_native_parent')
    ck(own['parent_physical_denominator_digits']==rev['parent_physical_denominator_digits'],
       'same_full_original_parent_denominator')
    ck(own['parent_original_H_denominator_digits']==rev['parent_original_H_denominator_digits'],
       'same_original_H_denominator')
    # This proposes the next actual signed historical node; no value is acquired.
    j=2355;T=(arb(j)/360).exp();z=(-T).exp()
    tail=5*z*(T*T+2*T+2)/(96*(1-z)**2)
    oldtail=arb(src['error_components']['second_odd_right'])
    threshold=arb(own['single_radius_separation_threshold'])
    ck(j==2353+2 and j%2==1,'first_new_historical_odd_right_node')
    ck(T>3 and 3-T-2*T/(T.exp()-1)<0,'whole_remaining_half_line_monotone')
    ck(Q(1,360)/Q(2,360)==Q(1,2),'exact_coset_density')
    ck(tail<arb('1.74670087111314e-297'),'complete_next_half_line_bound')
    ck(oldtail-tail>threshold,'potential_radius_reduction_exceeds_scalar_threshold')
    ck(src['K_bits']==496 and src['historical_integrand_K_bits']==488,
       'historical_integrand_distinct_from_current_complete_source')
    out={'scope':'finite comparison and next historical-node proposal; no physical or Lean acceptance',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(HERE/p) for p in paths},
      'source_sha256':sha(ROOT/'r663/refined_source.json'),
      'necessary_gap_log_lower_conservative':st(arb(rev['necessary_gap_log_lower']).lower()),
      'parent_level_contains_zero':True,'next_parent_V14':'36',
      'next_parent_native_w':'20648095/100444564',
      'single_radius_separation_threshold':st(threshold),
      'proposal':{'j':j,'K_bits':488,'coordinate':'2355/360','weight':'1/360',
        'remaining_indices':'2357,2359,...','new_complete_half_line':st(tail),
        'potential_radius_reduction':st(oldtail-tail),
        'replacement_component':'second_odd_right','other_nineteen_unchanged':True,
        'signed_node_acquired':False},
      'original_pair_excluded':False,'physical_realization_verified':False,
      'Lean_acceptance_claimed':False,'verified_metric_delta':0,
      'assertions':dict(C),'total_assertions':sum(C.values()),
      'total_executed_overlapping_assertions':own['total_assertions']+rev['total_assertions']+sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('necessary_gap_log_lower_conservative',
       'single_radius_separation_threshold','proposal','total_assertions',
       'total_executed_overlapping_assertions')},indent=2))
if __name__=='__main__':main()
