"""Compare sealed finite return audits and propose one historical left bank.

The proposed signed values are not acquired. All infinite physical bridges
remain premises, and the inherited stronger log-gap barrier remains intact.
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
SEALED='3d75d0bbf3da728eb66e3c8ec8f7e4ee203a3d57acb1fb9146930be0b3c316aa'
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
    own,rev=[json.loads((HERE/p).read_text()) for p in
        ('thirty_integral_return.json','review/independent_fifteenth.json')]
    src=read('r665/refined_source.json')
    paths=('thirty_integral_return.py','thirty_integral_return.json',
           'review/independent_fifteenth.py','review/independent_fifteenth.json')
    ck(own['program_sha256']==sha(HERE/paths[0]),'current_owner_program_bound')
    ck(rev['program_sha256']==SEALED==sha(HERE/paths[2]),'sealed_independent_program_bound')
    for d in (own,rev):
        for path,digest in d['dependency_sha256'].items():
            ck(sha(ROOT/path)==digest,'fixed_input_bytes_bound')
    for path,digest in own['dependency_sha256'].items():
        ck(rev['dependency_sha256'][path]==digest,'same_complete_inputs')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    digest=hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()
    ck(own['error_components_sha256']==rev['error_components_sha256']==digest,'all_twenty_strings_unchanged')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],'actual_reverse_conversion_leaf_present')
    ck(src['reconstructed_R630_parts']==read('r663/refined_source.json')['reconstructed_R630_parts'],
       'same_precise_R593_R595_R596_finite_leaves')
    for k in ('actual_V15_band','sharp_joint_lambda_coefficient','literal_N_tail_upper','parent_level_bounds'):
        a,b=own[k],rev[k]
        for av,bv in zip(a,b) if isinstance(a,list) else [(a,b)]:
            ck(arb(av).overlaps(arb(bv)),'same_actual_original_pair_and_tail')
    ck(arb(own['finite_joint_debit'])<arb(rev['finite_joint_debit']),'owner_noninteger_debits_sharpen_independent_integer_debits')
    ck(arb(own['necessary_gap_log_lower']).overlaps(arb(rev['current_necessary_gap_log_lower'])),
       'compatible_directed_new_uniform_barriers')
    ck(arb(own['necessary_gap_log_lower'])>arb('1.18516430321318e4093'),'safe_common_new_uniform_barrier')
    ck(arb(own['retained_necessary_gap_log_lower']).overlaps(arb(rev['inherited_necessary_gap_log_lower'])) and
       arb(own['retained_necessary_gap_log_lower'])>arb('3.57218044054884e4094'),
       'stronger_inherited_barrier_preserved')
    ck(arb(own['necessary_gap_log_lower'])<arb(own['retained_necessary_gap_log_lower']),
       'no_false_monotone_gain_claim')
    for d in (own,rev):
        ck((d['integral_terms'],d['raw_offsets'],d['physical_orientation'])==(30,14,-1),'complete_negative_physical_return')
        ck(d['complete_K14_derivative_debit']=='149533581380651/2' and d['K14_derivative_error_bound']==2**47,
           'same_complete_actual_supplier_derivative')
        ck(d['next_parent_V15']=='1' and d['next_parent_native_w']=='21217169/103212877' and
           d['parent_level_contains_zero'],'next_parent_remains_unresolved')
        ck(not any(d[k] for k in ('literal_N_changed','fixed_T0_changed','physical_realization_verified',
                                 'original_pair_excluded','Lean_acceptance_claimed')),
           'no_physical_or_Lean_acceptance_claim')
    # Propose actual signed historical K488 values on only the base coset.
    ctx.prec=4096
    inp=read('r519/input.json')
    phase=Q(int(inp['A']),int(inp['S']));aq=Q(int(inp['a_num']),int(inp['a_den']))
    spec=spec_from_file_location('r666_prefix_bound',ROOT/'r563/denominator_discrepancy.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    budget=mod.budget(phase,2**488)
    c2,c3=ab(budget['C2']),ab(budget['C3']);mu=1/(6*arb(phase.denominator)**2)
    def left(j):
        t=(arb(j)/360).exp()
        return (mu*t/2+c2*t*t/(2*arb(1).exp())+abs(ab(aq))*c3*t**3/18)/4
    oldfirst=-121712
    ck(arb(src['error_components']['left']).contains(left(oldfirst)),'actual_saved_historical_base_coset_left_boundary')
    target=arb('1e-295');first=oldfirst
    while not left(first)<target:first-=4
    ck(first%4==0 and left(first)<target<left(first+4),'minimal_new_complete_coset_endpoint_at_target')
    threshold=arb(own['single_radius_separation_threshold'])
    ck(threshold>0 and arb(src['error_components']['left'])-left(first)>threshold,
       'potential_radius_reduction_crosses_scalar_threshold_without_sign_claim')
    proposal={'K_bits':488,'first_j':first,'last_j':oldfirst-4,'step':4,'nodes':(oldfirst-first)//4,
       'coordinates':'j/360','weight':'1/360','replace_only':'left','acquired_endpoint_excluded_from_remainder':True,
       'remaining_indices':f'j<{first}, j congruent0 mod4','new_complete_coset_tail':st(left(first)),
       'rational_mean':st(mu),'C2':str(budget['C2']),'C3':str(budget['C3']),
       'old_complete_coset_tail':src['error_components']['left'],
       'potential_radius_reduction':st(arb(src['error_components']['left'])-left(first)),
       'signed_nodes_acquired':False,'other_nineteen_strings_unchanged':True,
       'source_cutoffs_retained':[496,512]}
    out={'scope':'finite comparison and unacquired historical-node proposal; no physical or Lean acceptance',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(HERE/p) for p in paths},
      'source_sha256':sha(ROOT/'r665/refined_source.json'),
      'prefix_bound_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
      'safe_new_gap_log_lower':'1.18516430321318e4093','retained_gap_log_lower':'3.57218044054884e4094',
      'stronger_inherited_barrier_retained':True,'parent_V15':'1','parent_native_w':'21217169/103212877',
      'parent_level_contains_zero':True,'single_radius_separation_threshold':st(threshold),'proposal':proposal,
      'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
      'verified_metric_delta':0,'assertions':dict(C),'total_assertions':sum(C.values()),
      'total_executed_overlapping_assertions':own['total_assertions']+rev['total_assertions']+sum(C.values())}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
