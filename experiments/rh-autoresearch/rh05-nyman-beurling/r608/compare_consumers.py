"""Compare independently frozen finite acquisitions, physical consumers and plans.

Python>=3.12, python-flint0.8.0. Agreement is finite evidence; it proves no
infinite supplier, actual root existence, root-pair exclusion or Lean theorem.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def st(v):return v.str(170,more=True)
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ball(x):return arb(x[0]).union(arb(x[1]))
MAP={'recover_r588':'omitted_r588_cutoff_increment','recover_r590':'omitted_new_cutoff_increment',
 'recover_r593':'omitted_r593_cutoff_increment','recover_r596':'omitted_r596_cutoff_increment',
 'recover_r602':'omitted_r602_cutoff_increment','recover_r605':'omitted_r605_cutoff_increment',
 'recover_r606':'omitted_r606_cutoff_increment'}
def main():
 ctx.prec=22000
 inputs={'refined_source.json':'refine_source.py','native_child.json':'native_child.py','next_plan.json':'next_plan.py',
 'review/independent_source.json':'review/independent_acquisition.py',
 'review/independent_physical.json':'review/independent_physical.py','review/actual_fan.json':'review/actual_fan.py',
 'review/branch_forecast.json':'review/branch_forecast.py','review/targeted_plan.json':'review/targeted_plan.py',
 'audit/actual_branch.json':'audit/actual_branch.py'}
 for d,p in inputs.items():ck(read(HERE/d)['program_sha256']==sha(HERE/p),'producer_identity')
 src=read(HERE/'refined_source.json');rev=read(HERE/'review/independent_source.json')
 phy=read(HERE/'native_child.json');rp=read(HERE/'review/independent_physical.json')
 plan=read(HERE/'next_plan.json');future=read(HERE/'review/targeted_plan.json')
 forecast=read(HERE/'review/branch_forecast.json');audit=read(HERE/'audit/actual_branch.json');fan=read(HERE/'review/actual_fan.json')
 ck(not rev['owner_r608_read'] and not rp['owner_r608_read'] and not forecast['owner_r608_outputs_read'] and
    not future['owner_current_planner_read'] and not audit['independent_acquisition_outputs_read'],'independent_freeze_before_comparison')
 ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'same_original_literal_input')
 ck(phy['source_sha256']==sha(HERE/'refined_source.json') and rp['source_sha256']==sha(HERE/'review/independent_source.json'),'source_consumer_identity')
 owner={(MAP.get(r['stage'],r['stage']),r['j']):arb(r['value']) for r in src['selected_nodes']}
 other={(r['stage'],r['j']):arb(r['value']) for r in rev['rows']}
 ck(set(owner)==set(other) and len(owner)==592,'same_exact_592_node_partition')
 contain={'owner_contains_scalar':0,'scalar_contains_owner':0}
 maxdifference=arb(0)
 for k,v in owner.items():
  ck(v.overlaps(other[k]),'independent_scalar_node_agrees')
  if v.contains(other[k]):contain['owner_contains_scalar']+=1
  if other[k].contains(v):contain['scalar_contains_owner']+=1
  maxdifference=max(maxdifference,abs(v.mid()-other[k].mid()))
 ck(set(src['error_components'])==set(rev['error_components']) and len(src['error_components'])==13,'same_thirteen_debit_keyset')
 for k,v in src['error_components'].items():ck(arb(v).overlaps(arb(rev['error_components'][k])),'each_independent_analytic_debit')
 for k in ('correction','finite_grid','complete_source'):ck(arb(src[k]).overlaps(arb(rev[k])),'independent_source_agrees')
 mdiff=abs(arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid())
 ck(mdiff<arb(src['serialized_finite_radius'])/10**6,'finite_midpoint_difference_subordinate')
 bs=[Q(*map(int,v)) for v in phy['original_root_band']];br=[Q(*map(int,v)) for v in rp['original_root_band']]
 ediff=max(abs(x-y) for x,y in zip(bs,br))
 ck(max(bs[0],br[0])<min(bs[1],br[1]),'independent_actual_root_tubes_overlap')
 ck(ab(ediff)<ab(bs[1]-bs[0])/10**6,'exact_endpoint_difference_subordinate')
 ck(phy['new_common_cf_length']==rp['common_cf_length']==audit['new_common_cf_length']==2824 and
    phy['new_common_digits_after_2820']==rp['new_common_digits_after2820']==audit['new_common_digits_after_2820']==[3,1,3,2] and
    phy['unresolved_next_digit_range']==rp['next_digit_range']==audit['unresolved_next_digit_range']==[4,13],'same_exact_common_CF_and_next_range')
 ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
 for k in ('complete_source_gap_barrier','band_width','contraction'):ck(ball(phy[k]).overlaps(ball(rp[k])),'independent_physical_conclusion')
 for n,row in phy['stage2820_joint_branch']['samples'].items():
  rr=rp['stage2820_children'][n]
  ck(row['center']==rr['center'] and row['q']==rr['q'],'same_complete_child_denominator')
  ck(row['sign']==rr['sign']==audit['children'][n]['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'independent_child_height_and_sign')
 ck(ball(phy['stage2820_joint_branch']['samples']['4']['F'])<0 and
    ball(phy['stage2820_joint_branch']['samples']['3']['F'])>0,'strict_negative_child4_positive_child3')
 ck(audit['negative_fan_for_all_n_ge']==4 and audit['positive_fan_for_all_n_lt']==3 and audit['remaining_child']==3 and
    fan['all_children_n_ge4_negative_by_monotone_geometry'] and fan['children1_and2_positive'] and fan['only_child3_contains_original_pair_tube'],'same_conditional_entire_fan')
 for k in ('future_grid','total_prospective_nodes','target_child'):ck(plan[k]==future[k],'same_complete_targeted_plan')
 for k in ('first','last','nodes'):ck(plan['new_left'][k]==future['new_left'][k],'same_next_left_node_partition')
 ck(arb(plan['prospective_error_components']['left']).overlaps(arb(future['new_left']['tail'])),'same_next_left_tail')
 ck(plan['total_prospective_nodes']==331,'prescribed_next_331_nodes')
 for x,y in zip(plan['historical_recoveries'],future['historical_recoveries'],strict=True):
  for k in ('debit','old_bits','new_bits','first','last','nodes'):ck(x[k]==y[k],'same_next_historical_node_partition')
  ck(arb(x['tail']).overlaps(arb(y['tail'])),'same_next_historical_tail')
 ck(set(plan['prospective_error_components'])==set(future['prospective_error_components']),'same_future_complete_debit_set')
 for k,v in plan['prospective_error_components'].items():ck(arb(v).overlaps(arb(future['prospective_error_components'][k])),'every_independent_future_debit')
 for k in ('prospective_analytic_radius','prospective_complete_radius_before_new_serialization'):
  ck(arb(plan[k]).overlaps(arb(future[k])),'independent_complete_next_radius')
 for n,row in plan['current_children'].items():
  rr=forecast['stage2824_children'][n]
  ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'independent_current_stage2824_children')
 ck(not plan['future_nodes_acquired'] and not plan['future_sign_claimed'] and not future['future_source_nodes_acquired'] and
    not future['future_physical_child_sign_claimed'],'no_future_nodes_or_sign')
 for data in (phy,rp,plan,future,audit,fan):ck(not data['original_pair_exclusion_claimed'],'no_original_pair_exclusion')
 out={'scope':'comparison of independently frozen finite acquisitions/physical consumers/forecasts; not Lean',
  'program_sha256':sha(Path(__file__)),'inputs_sha256':{p:sha(HERE/p) for p in inputs},
  'all_592_node_balls_overlap':True,'node_ball_containment_counts':contain,'maximum_node_midpoint_difference':st(maxdifference),
  'finite_midpoint_difference':st(mdiff),'maximum_exact_root_endpoint_difference':st(ab(ediff)),
  'current_debit_labels':MAP,'all_13_current_and_future_debits_agree':True,'new_common_digits':[3,1,3,2],
  'next_digit_range':[4,13],'next_acquisition_nodes':331,'both_original_fixed_T0_equations_literal_N_preserved':True,
  'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
  'verified_metric_delta':0,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k!='inputs_sha256'},indent=2))
if __name__=='__main__':main()
