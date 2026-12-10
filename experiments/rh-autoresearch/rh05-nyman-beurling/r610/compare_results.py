"""Compare owner and prefrozen independent finite evidence, including all debits.

Agreement is not a check of unproved infinite suppliers or Lean acceptance.
"""
from native_child import *
def ball(v):return arb(v[0]).union(arb(v[1]))
def st(v):return v.str(180,more=True)
def main():
 ctx.prec=22000
 names={'refined_source.json':'refine_source.py','native_child.json':'native_child.py','actual_branch.json':'actual_branch.py','next_plan.json':'next_plan.py',
  'review/independent_source.json':'review/independent_acquisition.py','review/independent_physical.json':'review/independent_physical.py',
  'review/actual_fan.json':'review/actual_fan.py','review/branch_forecast.json':'review/branch_forecast.py','review/cutoff_plan.json':'review/cutoff_plan.py'}
 data={k:read(HERE/k) for k in names}
 for k,p in names.items():ck(data[k]['program_sha256']==sha(HERE/p),'producer_identity')
 src=data['refined_source.json'];rev=data['review/independent_source.json'];phy=data['native_child.json'];rp=data['review/independent_physical.json']
 audit=data['actual_branch.json'];fan=data['review/actual_fan.json'];plan=data['next_plan.json'];pf=data['review/branch_forecast.json'];future=data['review/cutoff_plan.json']
 ck(not rev['owner_r610_read'] and not rp['owner_r610_read'] and not pf['owner_r610_outputs_read'] and not future['owner_r610_outputs_read'] and not audit['independent_acquisition_outputs_read'],'independent_conclusions_frozen_before_comparison')
 ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'one_literal_source')
 own={v['j']:arb(v['value']) for v in src['selected_nodes']};other={v['j']:arb(v['value']) for v in rev['rows']}
 ck(set(own)==set(other)==set(range(-28946,-28838)),'exact108_node_partition')
 mxd=arb(0);contained=0
 for j,v in own.items():
  ck(v.overlaps(other[j]),'each_scalar_node_overlaps');contained+=v.contains(other[j]);mxd=max(mxd,abs(v.mid()-other[j].mid()))
 ck(len(src['error_components'])==len(rev['error_components'])==13,'complete13_current_debits')
 for k,v in src['error_components'].items():ck(arb(v).overlaps(arb(rev['error_components'][k])),'each_current_debit_agrees')
 for k in ('correction','finite_grid','complete_source'):ck(arb(src[k]).overlaps(arb(rev[k])),'source_ball_agrees')
 md=abs(arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid())
 ck(md<arb(src['serialized_finite_radius'])/10**6,'subordinate_finite_midpoint_difference')
 ep=[Q(*map(int,v)) for v in phy['original_root_band']];re=[Q(*map(int,v)) for v in rp['original_root_band']];ed=max(abs(a-b) for a,b in zip(ep,re))
 ck(max(ep[0],re[0])<min(ep[1],re[1]) and ab(ed)<ab(ep[1]-ep[0])/10**6,'actual_tube_agrees')
 ck(phy['new_common_cf_length']==rp['common_cf_length']==audit['new_common_cf_length']==2826 and phy['new_common_digits_after_2825']==rp['new_common_digits_after2825']==audit['new_common_digits_after_2825']==[3] and phy['unresolved_next_digit_range']==rp['next_digit_range']==[1,23],'common_cf_and_next_range_agree')
 ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_complete_gap_denominator')
 for k in ('complete_source_gap_barrier','band_width','contraction'):ck(ball(phy[k]).overlaps(ball(rp[k])),'physical_conclusions_agree')
 for n,row in audit['children'].items():
  rr=rp['stage2825_children'][n];ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'all8_parent_children_agree')
 ck(fan['all_children_n_ge4_positive_by_monotone_geometry'] and fan['children1_through2_negative'] and fan['only_child3_contains_original_pair_tube'] and audit['positive_fan_for_all_n_ge']==4 and audit['negative_fan_for_all_n_le']==2,'complete_infinite_fan_agrees')
 for n,row in plan['current_children'].items():
  rr=pf['latest_stage_children'][n];ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'all18_next_children_agree')
 ck(plan['left_only']['robust_obstructions'].keys()==pf['robust_left_only_obstructions'].keys(),'left_only_obstructions_agree')
 for k in ('future_grid','new_left','new_cutoff','historical_recoveries','total_prospective_nodes','new_right_nodes'):
  ck(plan[k]==future[k],'exact_future_plan_agrees')
 ck(len(plan['prospective_error_components'])==len(future['prospective_error_components'])==14,'complete14_future_debits')
 for k,v in plan['prospective_error_components'].items():ck(arb(v).overlaps(arb(future['prospective_error_components'][k])),'each_future_debit_agrees')
 for k in ('prospective_analytic_radius','prospective_complete_radius_before_new_serialization','predecessor_complete_radius'):
  ck(arb(plan[k]).overlaps(arb(future[k])),'future_complete_budget_agrees')
 for obj in data.values():ck(not obj.get('original_pair_exclusion_claimed',False) and not obj.get('root_existence_claimed',False),'no_existence_or_exclusion_claim')
 out={'scope':'finite comparison after independently frozen acquisition and physical reconstruction; not infinite-source/Lean verification',
  'program_sha256':sha(Path(__file__)),'inputs_sha256':{k:sha(HERE/k) for k in names},
  'node_balls':108,'all_node_balls_overlap':True,'owner_contains_scalar_node_balls':contained,
  'maximum_node_midpoint_difference':st(mxd),'finite_midpoint_difference':st(md),'maximum_exact_root_endpoint_difference':st(ab(ed)),
  'all13_current_and14_future_debits_agree':True,'exact_common_cf_length':2826,'new_common_digits':[3],'next_digit_range':[1,23],
  'future_acquisition_nodes':341,'future_signed_corrections_and_signs_unacquired':True,
  'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ('inputs_sha256','assertions')},indent=2))
if __name__=='__main__':main()
