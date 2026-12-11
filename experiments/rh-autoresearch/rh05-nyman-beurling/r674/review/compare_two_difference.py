"""Post-seal comparison of two actual historical nodes and retained boundaries.

The independent implementation and result were sealed before producer access.
Only finite directed arithmetic and exact chart identities are checked here.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,math,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x):return x.str(180,more=True)
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def main():
 ctx.prec=60000
 paths=['r674/review/independent_two_difference.py','r674/review/independent_two_difference.json',
  'r674/acquire_two_differences.py','r674/acquired_nodes.json','r674/refined_source.json',
  'r674/fixed_parent_level.json','r672/refined_source.json','r519/input.json',
  'r611/native_child.json','r664/twenty_eight_integral_return.json','r673/shift48_return.json']
 hashes={p:sha(ROOT/p) for p in paths}
 indep=read(paths[1]);nodes,src,parent,old,inp,native,barrier,prev=map(read,paths[3:])
 ck(hashes[paths[0]]=='59635977adbe7c15a9d6798358bd06fe4faf7777b68a5fa72456c25f501c5853','sealed_independent_program')
 ck(indep['program_sha256']==hashes[paths[0]],'independent_result_binds_sealed_source')
 ck(not indep['owner_r674_outputs_read'],'independent_outputs_computed_before_producer_access')
 ck(indep['dependency_sha256']['r672/refined_source.json']==hashes['r672/refined_source.json'],'same_exact_complete_predecessor')
 key='omitted_r611_cutoff_increment'
 ck(math.gcd(int(inp['A']),int(inp['S']))==1,'actual_phase_denominator_reduced_for_rational_mean')
 ck(nodes['old_bits']==indep['old_bits']==464 and nodes['new_bits']==indep['new_bits']==472,'same_finite_difference_cutoffs')
 ck(nodes['old_last_j']==-28605 and [x['j'] for x in nodes['nodes']]==indep['grid_js']==[-28604,-28603],'exact_nonoverlapping_historical_node_endpoints')
 for a,b in zip(nodes['nodes'],indep['nodes']):
  ck(a['coordinate']==b['coordinate']==str(Q(a['j'],90)),'same_exact_historical_coordinate')
  ck(a['weight']==b['weight']=='1/360','weight_already_included_once')
  ck(arb(a['weighted_value']).overlaps(arb(b['weighted_value'])),'actual_signed_node_agreement')
  ck(abs(arb(a['weighted_value'])-arb(b['weighted_value']))<arb('1e-699'),'actual_signed_node_difference_enclosure')
 ck(arb(nodes['weighted_value']).overlaps(arb(indep['correction'])),'actual_signed_sum_agreement')
 ck(arb(nodes['weighted_value'])>0,'actual_signed_shift_positive_in_source_negative_in_F')
 ck(arb(nodes['new_complete_tail']).overlaps(arb(indep['new_tail'])),'complete_remaining_tail_agreement')
 ck(nodes['C2']==indep['C2'] and nodes['C3']==indep['C3'],'same_exact_all_prefix_budgets')
 ck(nodes['complete_rational_mean']==indep['rational_mean'],'same_complete_positive_rational_mean')
 ck(arb(nodes['complete_rational_mean'])>0,'positive_rational_mean_retained')
 ck(arb(nodes['weighted_value']).abs_upper()+arb(nodes['new_complete_tail'])<arb(old['error_components'][key]),'signed_acquisition_and_full_remaining_tail_nested')
 ck(nodes['remaining_indices']==indep['remaining_historical_indices']=='j>-28603','acquired_endpoint_excluded_from_complete_remainder')
 ck(len(src['error_components'])==len(indep['error_components'])==20,'all_twenty_allowances_retained')
 for k,v in src['error_components'].items():
  ck(arb(v)>0,'each_analytic_allowance_positive')
  if k!=key:ck(v==old['error_components'][k]==indep['error_components'][k],'other_nineteen_strings_byte_identical')
  else:ck(arb(v).overlaps(arb(indep['error_components'][k])),'only_changed_tail_matches')
 for k in ('reconstructed_R630_parts','reconstruction_stages','reverse_conversion_explicit_radius',
           'full_infinite_source_tail_retained','literal_N_changed','fixed_T0_changed','old_coarse_complete_source_unioned_into_fine'):
  ck(src[k]==old[k],'inherited_finite_leaves_and_boundaries_identical')
 ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'] and arb(src['reverse_conversion_explicit_radius'])>0,'full_actual_reverse_conversion_uncertainty')
 ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'full_K496_B512_source_geometry')
 radii={}
 for k,power in [('finite_grid',1023),('complete_source',1003)]:
  a,b=arb(indep[k]),arb(src[k]);difference=b.rad()-a.rad()
  ck(b.contains(a),'producer_ball_contains_independent_ball')
  ck(b.overlaps(a),'producer_ball_overlaps_independent_ball')
  ck(difference==arb(2)**(-power),'exact_serialization_radius_difference')
  radii[k]={'producer_radius':st(b.rad()),'independent_radius':st(a.rad()),'excess_radius':st(difference),'exact_excess':f'2^-{power}','producer_contains_independent':True}
 analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
 effective=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
 independent_effective=(arb(indep['finite_grid'])+arb(0,sum((arb(v).upper() for v in indep['error_components'].values()),arb(0)).upper())).union(arb(indep['complete_source']))
 ck(effective.contains(independent_effective),'effective_complete_source_contains_independent')
 ck(arb(src['finite_grid']).rad()>=arb(old['finite_grid']).rad(),'finite_inherited_radius_not_dropped')
 pball=arb(parent['parent_level']);iball=arb(indep['parent_level_bounds'][0]).union(arb(indep['parent_level_bounds'][1]))
 ck(pball.contains(iball) and pball.overlaps(iball),'complete_physical_parent_contains_independent_parent')
 ck(parent['parent_sign']==indep['parent_sign']==-1 and pball<0,'complete_physical_parent_strictly_negative')
 ck(parent['parent_straddle_excluded'] and indep['parent_straddle_excluded'],'conditional_parent_straddle_excluded_in_both')
 ck(parent['actual_same_root_side_of_parent']==indep['same_original_side_of_parent']==-1,'both_original_roots_same_side')
 ck(arb(parent['actual_shift48_return_band'][0])<arb(indep['same_original_v_band'][0]) and arb(parent['actual_shift48_return_band'][1])>arb(indep['same_original_v_band'][1]),'producer_original_root_band_strictly_contains_independent')
 lo,hi=map(arb,parent['actual_shift48_return_band']);ck(0<lo<hi<1,'actual_same_pair_below_one')
 v49=[lo/(1-lo),hi/(1-hi)]
 ck(v49[0]<arb(indep['next_shift49_root_band'][0]) and v49[1]>arb(indep['next_shift49_root_band'][1]),'producer_next_shift49_band_strictly_contains_independent')
 ck(parent['integral_terms_retained']==30 and parent['raw_offsets_retained']==14,'original_thirty_integrals_fourteen_offsets_retained')
 ck(parent['both_original_equations_retained'] and not parent['literal_N_changed'] and not parent['fixed_T0_changed'],'both_fixed_T0_equations_original_N')
 ck(parent['necessary_gap_log_lower']==indep['necessary_gap_log_lower']==barrier['necessary_gap_log_lower']==prev['retained_necessary_gap_log_lower'],'same_stronger_original_gap_barrier')
 for obj in (indep,parent):
  ck(not obj['physical_realization_verified'] and not obj['original_pair_excluded'] and not obj['Lean_acceptance_claimed'] and obj['verified_metric_delta']==0,'physical_bridge_Lean_and_original_pair_still_unproved')
 cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
 B=5*q+q0;H=Q(34*q+7*q0,B)
 D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
 D48,P48=133664320*q+27476983*q0,133664320*U0+27476983*U1
 D49,P49=D48+D13,P48+P13
 ck(D49==136432633*q+28046057*q0 and P49*D13-P13*D49==-1,'exact_next_chart_negative_orientation')
 a49,b49=1462493+3797652*H,29675+77057*H
 ck(3797652*b49-77057*a49==-1,'exact_next_physical_t_derivative')
 for i in range(1,21):
  v=Q(i,7);u=v/(1+v)
  ck(Q(P49*v+P13,D49*v+D13)==Q(P48*u+P13,D48*u+D13),'same_original_physical_rebase')
  ck((3720595*u+77057)/((1432818+3720595*H)*u+b49)==(3797652*v+77057)/(a49*v+b49),'same_actual_supplier_argument_rebase')
 ck(all(sha(ROOT/p)==h for p,h in hashes.items()),'all_inputs_unchanged_after_comparison')
 out={'scope':'post-seal finite comparison; original infinite physical bridge and pair exclusion remain unproved',
 'program_sha256':sha(Path(__file__)),'dependency_sha256':hashes,'radii_comparison':radii,
 'producer_parent_contains_independent':True,'parent_level_bounds':parent['parent_level_bounds'],
 'same_original_shift48_band':parent['actual_shift48_return_band'],
 'next_shift49_band':[st(v49[0].lower()),st(v49[1].upper())],
 'next_shift49_A_affine':['1462493+3797652H','29675+77057H'],
 'complete_tail':nodes['new_complete_tail'],'necessary_gap_log_lower':barrier['necessary_gap_log_lower'],
 'all_twenty_allowances_retained':True,'other_nineteen_byte_identical':True,
 'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
 'assertions':dict(C),'total_assertions':sum(C.values())}
 (HERE/'comparison_two_difference.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('radii_comparison','next_shift49_band','total_assertions')},indent=2))
if __name__=='__main__':main()
