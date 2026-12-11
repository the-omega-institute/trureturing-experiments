"""Compare independently acquired signed nodes and retain the actual root chart.

The zero-digit reciprocal cancels by full reciprocity. Finite checks neither
establish that physical premise nor constitute Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SEALED = '535c5bde9249bd038509856ab8304834ffc5b7446736907a3c9bca67b84dcf19'
CHECKS = Counter()
def ck(v,label):
    assert v,label
    CHECKS[label] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((HERE/p).read_text())
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x): return x.str(180,more=True)

def main():
    ctx.prec = 60000
    node,src,own,rev = map(read,('acquired_nodes.json','refined_source.json',
        'fixed_parent_level.json','review/independent_base_coset.json'))
    prior = json.loads((ROOT/'r665/refined_source.json').read_text())
    ck(own['program_sha256'] == src['program_sha256'] == node['program_sha256'] ==
       sha(HERE/'acquire_base_coset.py'),'current_owner_program_bound')
    ck(rev['program_sha256'] == SEALED == sha(HERE/'review/independent_base_coset.py') and
       rev['owner_r667_outputs_read'] is False,'sealed_independent_program_bound')
    for d in (own,rev):
        for p,h in d['dependency_sha256'].items():
            ck(sha(ROOT/p) == h,'fixed_inputs_bound')
            if p in own['dependency_sha256'] and p in rev['dependency_sha256']:
                ck(own['dependency_sha256'][p] == rev['dependency_sha256'][p],
                   'same_current_owner_and_independent_inputs')
    ck(own['new_complete_source_sha256'] == sha(HERE/'refined_source.json') and
       src['acquisition_sha256'] == sha(HERE/'acquired_nodes.json'),
       'complete_source_and_acquisition_bound')
    ck(node['K_bits'] == rev['historical_K_bits'] == 488 and
       src['K_bits'] == rev['source_K_bits'] == 496 and
       src['B_bits'] == rev['source_B_bits'] == 512,
       'historical_integrand_distinct_from_whole_source_cutoff')
    ck(len(node['nodes']) == len(rev['nodes']) == 184,'both_complete_signed_banks')
    for a,b in zip(node['nodes'],rev['nodes']):
        ck((a['j'],a['coordinate'],a['weight']) == (b['j'],b['coordinate'],b['weight']),
           'same_literal_grid_coordinate_and_weight')
        av,bv=arb(a['weighted_value']),arb(b['weighted_value'])
        ck(av.overlaps(bv) and abs(av-bv) < arb('1e-1000'),
           'independent_full_finite_node_values_agree')
    ck(arb(node['signed_added_block']).overlaps(arb(rev['signed_added_block'])) and
       arb(node['signed_added_block']) > 0,'same_actual_positive_signed_block')
    ck(arb(node['new_complete_left_tail']).overlaps(arb(rev['new_complete_coset_tail'])),
       'same_complete_strict_left_coset_tail')
    ck(node['C2'] == rev['C2'] and node['C3'] == rev['C3'],
       'independent_centered_prefix_budgets_agree')
    for key in ('finite_grid','complete_source','analytic_radius'):
        ck(arb(src[key]).overlaps(arb(rev[key])),'complete_source_interval_agreement')
    ck(len(src['error_components']) == len(rev['error_components']) == 20,
       'all_twenty_analytic_allowances')
    for k,v in src['error_components'].items():
        ck(arb(v)>0 and arb(v).overlaps(arb(rev['error_components'][k])),
           'every_complete_positive_analytic_allowance_agrees')
        if k!='left':
            ck(v==rev['error_components'][k]==prior['error_components'][k],
               'nineteen_other_analytic_strings_byte_identical')
    ck(src['reconstructed_R630_parts']==prior['reconstructed_R630_parts'] and
       'baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],
       'actual_precise_finite_leaves_and_reverse_conversion_preserved')
    ck(src['reverse_conversion_explicit_radius']==rev['reverse_conversion_explicit_radius']==
       prior['reverse_conversion_explicit_radius'],'same_reverse_conversion_metadata')
    ck(arb(src['finite_grid']).rad()>=arb(prior['finite_grid']).rad(),
       'inherited_serialized_finite_radius_not_subtracted')
    for key in ('parent_level_bounds','actual_V15_band'):
        for a,b in zip(own[key],rev[key]):
            ck(arb(a).overlaps(arb(b)),'same_parent_and_original_root_enclosures')
    ck(own['parent_sign']==rev['parent_sign']==-1 and
       own['parent_straddle_excluded'] and rev['parent_straddle_excluded'],
       'complete_parent_negativity_and_straddle_exclusion_agree')
    ck(arb(own['parent_level_bounds'][0])>arb('-1.60886365784057e-293') and
       arb(own['parent_level_bounds'][1])<arb('-5.14863648518924e-294'),
       'safe_outward_parent_negative_bounds')
    ck(arb(own['parent_straddle_log_magnitude_upper']) < 677 <
       arb('3.67774131069778e4094') < arb(own['parent_straddle_log_window_lower']),
       'full_original_parent_denominator_straddle_margin')
    vl,vu=map(arb,own['actual_V15_band'])
    ck(0<vl<vu<1 and own['actual_same_root_side_of_parent']==-1 and
       rev['actual_same_root_side_of_parent']=='both_below_1',
       'same_original_pair_entirely_below_parent_one')
    low,high=1/vu,1/vl
    L,U=Q('9.99988355255364'),Q('58.7373609062704')
    ck(ab(L)<low<high<ab(U),'outward_positive_zero_digit_chart')
    v14lo,v14hi=36+low,36+high
    ck(45<v14lo<46<v14hi<95,'translated_prior_chart_contains_parent46')
    for d in (own,rev):
        ck(d['necessary_gap_log_lower']==own['necessary_gap_log_lower'] and
           arb(d['necessary_gap_log_lower'])>arb('3.57218044054884e4094'),
           'same_stronger_inherited_gap_barrier')
        ck(not any(d[k] for k in ('fixed_T0_changed','literal_N_changed',
           'original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed')),
           'no_original_pair_or_Lean_overclaim')
    # With R(r)=Phi0+g(r)-6J2(r)+2rJ1(r), full reciprocity twice gives
    # R(s)+s^3 R(1/s)=0. Keep this as a conditional algebraic cancellation.
    s=sy.symbols('s',positive=True)
    K,Rs,Rinv=sy.symbols('K13_at_36_plus_s R_s R_inverse_s')
    K14_at_inverse=(K-Rs)/s**3
    K15=s**3*(K14_at_inverse-Rinv)
    ck(sy.expand(K15-K+Rs+s**3*Rinv)==0,'complete_zero_digit_composition')
    ck(sy.cancel((K15-K).subs(Rinv,-Rs/s**3))==0,
       'full_reciprocity_cancels_the_redundant_inverse_layer')
    H=sy.symbols('H',positive=True)
    A14=lambda v:(1076718+2795911*H)*v+29675+77057*H
    A13=lambda v:(29675+77057*H)*v+8418+21859*H
    A16=sy.expand(s*A14(1/s))
    ck(sy.expand(A16-A13(36+s))==0,'literal_supplier_coefficient_is_translated')
    t16=(77057*s+2795911)/A16
    ck(sy.cancel(sy.diff(t16,s)-1/A16**2)==0,
       'actual_translated_physical_orientation')
    for x in (L,(L+U)/2,U):
        ck(Q(20648095+569074*x,100444564+2768313*x)==
           Q(569074*(36+x)+161431,2768313*(36+x)+785296),
           'same_native_chart_as_direct_translation')
        v=1/x
        ck(Q(20648095*v+569074,100444564*v+2768313)==
           Q(569074*x+20648095,2768313*x+100444564),
           'literal_positive_zero_digit_coordinate')
    nextw=Q(569074*10+20648095,2768313*10+100444564)
    ck(nextw==Q(26338835,128127694),'next_parent10_equals_prior_parent46')
    ck(569074*100444564-20648095*2768313==1,
       'next_positive_physical_orientation')
    paths=('acquire_base_coset.py','acquired_nodes.json','refined_source.json',
        'fixed_parent_level.json','review/independent_base_coset.py',
        'review/independent_base_coset.json')
    out={'scope':'independent finite comparison and conditional zero-digit simplification',
        'program_sha256':sha(Path(__file__)),
        'dependency_sha256':{p:sha(HERE/p) for p in paths},
        'conditional_parent_sign':-1,'conditional_parent_straddle_excluded':True,
        'same_V15_pair_below_one':True,'next_V16_outward_band':[str(L),str(U)],
        'next_V16_inner_bounds':[st(low.lower()),st(high.upper())],
        'next_V16_equals':'V14-36','next_physical_orientation':1,
        'next_physical_chart':'(P13*s+P14)/(D13*s+D14)',
        'next_native_chart':'(569074*s+20648095)/(2768313*s+100444564)',
        'zero_digit_complete_reciprocity_cancels_inverse_layer':True,
        'next_supplier_simplifies_to':'K13(36+s)',
        'reduced_retained_integral_terms':28,'reduced_retained_raw_offsets':13,
        'formal_uncancelled_integral_terms':32,'formal_uncancelled_raw_offsets':15,
        'new_genuine_reciprocity_depth':False,'new_amplification_claimed':False,
        'next_parent_V16':'10','next_parent_V14':'46','next_parent_native_w':str(nextw),
        'next_parent_evaluated':False,
        'actual_translated_supplier_derivative_error_bound':2**42,
        'both_original_equations_retained':True,'literal_N_changed':False,
        'fixed_T0_changed':False,'original_pair_excluded':False,
        'physical_realization_verified':False,'Lean_acceptance_claimed':False,
        'verified_metric_delta':0,'assertions':dict(CHECKS),
        'total_assertions':sum(CHECKS.values()),
        'total_executed_overlapping_assertions':sum(CHECKS.values())+
            own['total_assertions']+rev['total_assertions']}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
