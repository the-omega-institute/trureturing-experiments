"""Post-seal owner/independent finite comparison and outward result checks."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
NOTE=Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh05-nyman-beurling/notes-r676.md')
CHECK=Counter()
SEAL='e7a02894e12cb8d261bc11b6b504e418eedc0052f6fd69ece7a800e046a4b507'
KEY='omitted_r596_cutoff_increment'

def ck(x,label):
    assert x,label
    CHECK[label]+=1

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator

def main():
    ctx.prec=60000
    paths=('r676/review/independent_single_difference.py','r676/review/independent_single_difference.json',
           'r676/acquire_difference_node.py','r676/acquired_nodes.json','r676/refined_source.json','r676/fixed_parent_level.json',
           'r674/refined_source.json','r519/input.json','r611/native_child.json','r664/twenty_eight_integral_return.json')
    pins={p:sha(ROOT/p) for p in paths}
    ind,acq,src,own,old,inp,native,barrier=[read(p) for p in (paths[1],paths[3],paths[4],paths[5],*paths[6:])]
    ck(pins[paths[0]]==ind['program_sha256']==SEAL,'sealed_independent_source_unchanged')
    ck(ind['owner_r676_outputs_read'] is False,'independent_outputs_produced_before_current_owner_read')
    for d in (acq,src,own):ck(d['program_sha256']==pins[paths[2]],'actual_owner_program_bound')
    ck(src['acquisition_sha256']==pins[paths[3]] and own['new_complete_source_sha256']==pins[paths[4]],'current_acquisition_and_source_bindings')
    ck(src['previous_source_sha256']==pins[paths[6]],'literal_predecessor_source_bound')
    for d in (ind,own):
        for p,h in d['dependency_sha256'].items():ck(sha(ROOT/p)==h,'all_actual_dependency_hashes_current')
    ck(src['input_sha256']==acq['input_sha256']==pins[paths[7]],'literal_original_input_bound')
    ck((acq['old_bits'],acq['new_bits'],acq['old_last_j'],acq['j'])==(424,432,-26035,-26034),'exact_one_historical_node')
    ck(acq['new_signed_nodes']==src['new_signed_nodes']==own['new_signed_nodes']==1 and len(acq['nodes'])==1,'one_actual_node_no_duplicate')
    ck(acq['coordinate']==ind['coordinate']==str(Q(-26034,90)) and acq['weight']==ind['weight']=='1/360','same_historical_coordinate_current_weight_once')
    ck(acq['remaining_indices']==ind['remaining_historical_indices']=='j>-26034','strict_complete_remainder_excludes_acquired_node')
    ck(arb(acq['weighted_value']).overlaps(arb(ind['correction'])),'independent_signed_scalar_node_overlap')
    ck(arb(acq['weighted_value']).overlaps(arb(ind['nested_jet_correction'])),'independent_nested_node_overlap')
    ck(arb(acq['seven_jet_value']).overlaps(arb(ind['correction'])),'owner_flattened_vs_independent_scalar_overlap')
    for a,b in [('new_complete_tail','new_tail'),('old_complete_tail','old_tail')]:
        ck(arb(acq[a]).overlaps(arb(ind[b])),'complete_tail_precise_overlap')
        ck(abs(arb(acq[a])-arb(ind[b]))<arb('1e-460'),'complete_tail_difference_precision')
    ck(acq['C2']==ind['C2'] and acq['C3']==ind['C3'] and acq['complete_rational_mean']==ind['rational_mean'],'independently_recomputed_actual_prefix_budgets_and_mean')
    ck(src['replacement_component']==ind['key']==KEY,'only_prescribed_analytic_component_replaced')
    ck(len(src['error_components'])==len(ind['error_components'])==len(old['error_components'])==20,'all_twenty_allowances')
    for k,v in old['error_components'].items():
        ck(arb(src['error_components'][k])>0 and arb(ind['error_components'][k])>0,'every_analytic_allowance_positive')
        if k!=KEY:ck(src['error_components'][k]==ind['error_components'][k]==v,'nineteen_other_strings_exact')
        else:ck(arb(src['error_components'][k]).overlaps(arb(ind['error_components'][k])),'only_replaced_tail_overlap')
    for k in ('reconstructed_R630_parts','reconstruction_stages','reverse_conversion_explicit_radius',
              'full_infinite_source_tail_retained','literal_N_changed','fixed_T0_changed','old_coarse_complete_source_unioned_into_fine'):
        ck(src[k]==old[k],'all_finite_reverse_leaves_and_scope_flags_exact')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'] and arb(src['reverse_conversion_explicit_radius'])>0,'baseline_and_explicit_reverse_radii_retained')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'K496_B512_and_grid_strip_retained')
    ck(arb(src['finite_grid']).contains(arb(ind['finite_grid'])),'owner_serialized_finite_enclosure_contains_independent')
    ck(arb(src['complete_source']).contains(arb(ind['complete_source'])),'owner_complete_source_contains_independent')
    ck(arb(old['complete_source']).contains(arb(src['complete_source'])),'current_complete_source_nested_inside_predecessor')
    ck(arb(src['analytic_radius']).overlaps(arb(ind['analytic_radius'])),'all_twenty_sum_overlap')
    ol,ou=map(arb,own['parent_level_bounds']);il,iu=map(arb,ind['parent_level_bounds'])
    ck(ol<il<iu<ou<0,'owner_parent_contains_independent_interval_strictly_negative')
    ck(arb(own['parent_level']).contains(il.union(iu)),'serialized_owner_parent_contains_full_independent_interval')
    for ok,ik in [('actual_shift49_return_band','same_original_v_band'),('licensed_next_shift50_band','next_shift50_root_band'),('actual_original_t_band','same_original_t_band')]:
        lo,hi=map(arb,own[ok]);ll,hh=map(arb,ind[ik]);ck(lo<ll<hh<hi,'owner_band_contains_independent_band')
    ck(own['necessary_gap_log_lower']==ind['necessary_gap_log_lower']==barrier['necessary_gap_log_lower'],'stronger_original_gap_barrier_exactly_retained')
    ck(arb(own['necessary_gap_log_lower'])>arb('3.57218044054884e4094'),'displayed_original_gap_bound_outward')
    ck(own['parent_straddle_excluded'] and ind['parent_straddle_excluded'] and own['parent_sign']==ind['parent_sign']==-1,'same_conditional_parent_sign_and_straddle')
    ck(own['parent_contains_zero'] is False and ind['parent_contains_zero'] is False,'parent_avoids_zero')
    ck(own['actual_same_root_side_of_parent']==ind['same_original_side_of_parent']==-1,'same_original_roots_below_one')
    for k in ('both_original_equations_retained','all_twenty_allowances_retained'):ck(own[k] is True and ind[k] is True,'scope_positive_flags_agree')
    for k in ('literal_N_changed','fixed_T0_changed','physical_realization_verified','original_pair_excluded','Lean_acceptance_claimed'):
        ck(own[k] is False and ind[k] is False,'no_scope_or_acceptance_overclaim')
    ck(own['verified_metric_delta']==ind['verified_metric_delta']==0,'no_verified_milestone_gain')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B);D13=2768313*q+569074*q0;P13=2768313*U0+569074*U1
    D49=136432633*q+28046057*q0;P49=136432633*U0+28046057*U1
    D,p=D49+D13,P49+P13;parent=Q(p,D);w=Q(28615131,139200946)
    ck(parent==(U0+U1*w)/(q+q0*w) and parent!=w,'literal_physical_X_not_native_coordinate')
    ck(len(str(D))==own['parent_physical_denominator_digits']==ind['physical_denominator_digits']==1464,'complete_physical_denominator_digits')
    ha=(1000*parent+1)/(2001*parent+2)
    ck(len(str(ha.denominator))==own['parent_original_H_denominator_digits']==ind['original_H_denominator_digits']==4098,'complete_original_H_denominator_digits')
    phys=lambda z:Q(P49*z+P13,D49*z+D13)
    for i in range(1,9):
        for j in range(i+1,10):
            l,u=Q(i,10),Q(j,10);gap=phys(l)-phys(u);N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N_finite_control')
            ck(u-l==gap*(D49*l+D13)*(D49*u+D13),'original_gap_both_full_denominators')
            ck(1/(4*N*(u-l))==1/(4*N*gap*(D49*l+D13)*(D49*u+D13)),'original_N_tail_full_denominators')
    ac,bc=1462493+3797652*H,29675+77057*H;ac50=1492168+3874709*H
    for z in [Q(1,20),Q(1,5),Q(1),Q(7,3),Q(8)]:
        v=z/(1+z)
        ck(50+1/z==49+1/v,'exact_shift50_same_return_relation')
        ck(phys(v)==Q((P49+P13)*z+P13,(D49+D13)*z+D13),'same_actual_physical_chart_after_shift50')
        ck((3797652*v+77057)/(ac*v+bc)==(3874709*z+77057)/(ac50*z+bc),'same_supplier_argument_after_shift50')
    ck(3874709*bc-77057*ac50==-1,'next_shift50_negative_exact_t_derivative')
    ck(own['next_shift50_native_parent']==str(Q(29184205,141969259)),'prospective_next_native_parent_exact')
    # Every newly displayed decimal inequality is checked against directed data.
    ck(arb('-7.24939091822868e-294')<ol and ou<arb('-2.97152912356061e-295'),'note_parent_bounds_outward')
    ck(abs(arb(acq['weighted_value'])-arb('1.912137220419693408160860746935790717218e-298'))<arb('1e-336'),'note_signed_node_rounded_digits')
    ck(abs(arb(acq['old_complete_tail'])-arb('8.44468394177541949664702654669e-295'))<arb('1e-323'),'note_old_tail_rounded_digits')
    ck(abs(arb(acq['new_complete_tail'])-arb('2.78809871479233746877441250734e-295'))<arb('1e-323'),'note_new_tail_rounded_digits')
    ck(abs(arb(src['analytic_radius'])-arb('3.476112231314008649039e-294'))<arb('1e-314'),'note_analytic_radius_rounded_digits')
    ck(abs(arb(src['serialized_finite_radius'])-arb('6.710000292082030062016e-300'))<arb('1e-320'),'note_finite_radius_rounded_digits')
    ck(arb(own['parent_straddle_log_window_lower'])>arb('4.96008913299076e4094') and arb(own['parent_straddle_log_magnitude_upper'])<679,'note_straddle_decimal_bounds')
    vl,vu=map(arb,own['actual_shift49_return_band']);nl,nu=map(arb,own['licensed_next_shift50_band'])
    ck(arb('.03285414984655')<vl<vu<arb('.56408521326390')<1,'note_shift49_rectangle_outward')
    ck(arb('.03397021229149')<nl<nu<arb('1.29402633364988'),'note_shift50_rectangle_outward')
    ck(Q(acq['C2'])==Q(75544758088517303048369697519921950230652802040213,1461501637330902918203684832716283019655932542976),'note_C2_exact')
    ck(Q(acq['C3'])==Q(4713485988880752539608115511065391115500349107843,182687704666362864775460604089535377456991567872),'note_C3_exact')
    note=NOTE.read_text()
    for token in ['Original-pair exclusion and Lean acceptance remain unproved','same-two-root supplier premises','Both boundary','no extension to the whole safe','same-family','not model-diverse']:
        ck(token in note,'note_contains_required_scope_statement')
    # The source-level denominator check must match the actual inversion.
    owner_source=(ROOT/paths[2]).read_text()
    ck("ab(H))*root_t-3797652 > 0" in owner_source,'producer_checks_actual_inverse_denominator')
    for p,h in pins.items():ck(sha(ROOT/p)==h,'all_comparison_inputs_unchanged')
    out={'scope':'post-seal finite comparison and directed outward decimal support; infinite physical premises and Lean remain unverified',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':pins,'note_sha256':sha(NOTE),
         'independent_source_seal':SEAL,'producer_source_sha256':pins[paths[2]],
         'producer_parent_contains_independent':True,'producer_bands_contain_independent':True,
         'nineteen_other_strings_byte_exact':True,'physical_N_and_denominators_retained':True,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(CHECK),'total_assertions':sum(CHECK.values())}
    (HERE/'comparison_single_difference.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','producer_source_sha256','note_sha256','total_assertions')},indent=2))

if __name__=='__main__':main()
