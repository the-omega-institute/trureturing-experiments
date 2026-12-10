"""Compare frozen independent finite source, physical conclusions and next budget.

Agreement does not verify the literal infinite source, physical suppliers,
original root existence/exclusion or a Lean/kernel theorem.
"""
from independent_acquisition import *
BASE=HERE.parent
MAP={'recover_r588':'omitted_r588_cutoff_increment','recover_r590':'omitted_new_cutoff_increment','recover_r593':'omitted_r593_cutoff_increment','recover_r596':'omitted_r596_cutoff_increment','recover_r602':'omitted_r602_cutoff_increment','recover_r605':'omitted_r605_cutoff_increment','recover_r606':'omitted_r606_cutoff_increment','recover_r608':'omitted_r608_cutoff_increment'}
def ball(v):return arb(v[0]).union(arb(v[1]))
def main():
 ctx.prec=22000
 files={'refined_source.json':'refine_source.py','native_child.json':'native_child.py','next_plan.json':'next_plan.py','audit/actual_branch.json':'audit/actual_branch.py','review/independent_source.json':'review/independent_acquisition.py','review/independent_physical.json':'review/independent_physical.py','review/actual_fan.json':'review/actual_fan.py','review/branch_forecast.json':'review/branch_forecast.py','review/targeted_plan.json':'review/targeted_plan.py'}
 for result,program in files.items():ck(read(BASE/result)['program_sha256']==sha(BASE/program),'producer_identity')
 src=read(BASE/'refined_source.json');rev=read(HERE/'independent_source.json');phy=read(BASE/'native_child.json');rp=read(HERE/'independent_physical.json');plan=read(BASE/'next_plan.json');future=read(HERE/'targeted_plan.json');forecast=read(HERE/'branch_forecast.json');audit=read(BASE/'audit/actual_branch.json');fan=read(HERE/'actual_fan.json')
 ck(not rev['owner_r609_read'] and not rp['owner_r609_read'] and not forecast['owner_r609_outputs_read'] and not future['owner_r609_outputs_read'] and not audit['independent_acquisition_outputs_read'],'independent_freeze_before_comparison')
 ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'same_literal_original_input')
 ck(phy['source_sha256']==sha(BASE/'refined_source.json') and rp['source_sha256']==sha(HERE/'independent_source.json'),'source_consumer_identity')
 own={(MAP.get(row['stage'],row['stage']),row['j']):arb(row['value']) for row in src['selected_nodes']};other={(row['stage'],row['j']):arb(row['value']) for row in rev['rows']}
 ck(len(own)==len(other)==331 and set(own)==set(other),'exact_prescribed_331_node_partition')
 contained={'owner_contains_scalar':0,'scalar_contains_owner':0};maxdiff=arb(0)
 for key,value in own.items():
  ck(value.overlaps(other[key]),'each_independent_scalar_node_agrees')
  contained['owner_contains_scalar']+=value.contains(other[key]);contained['scalar_contains_owner']+=other[key].contains(value)
  maxdiff=max(maxdiff,abs(value.mid()-other[key].mid()))
 ck(set(src['error_components'])==set(rev['error_components']) and len(src['error_components'])==13,'complete_thirteen_debit_set')
 for key,value in src['error_components'].items():ck(arb(value).overlaps(arb(rev['error_components'][key])),'each_independent_analytic_debit_agrees')
 for key in ('correction','finite_grid','complete_source'):ck(arb(src[key]).overlaps(arb(rev[key])),'complete_source_agrees')
 mdiff=abs(arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid());ck(mdiff<arb(src['serialized_finite_radius'])/10**6,'subordinate_measured_source_midpoint_difference')
 endpoints=[Q(*map(int,row)) for row in phy['original_root_band']];rpoints=[Q(*map(int,row)) for row in rp['original_root_band']];ediff=max(abs(x-y) for x,y in zip(endpoints,rpoints))
 ck(max(endpoints[0],rpoints[0])<min(endpoints[1],rpoints[1]),'independent_actual_root_tubes_overlap')
 ck(b(ediff)<b(endpoints[1]-endpoints[0])/10**6,'subordinate_measured_exact_root_endpoint_difference')
 ck(phy['new_common_cf_length']==rp['common_cf_length']==audit['new_common_cf_length']==2825 and phy['new_common_digits_after_2824']==rp['new_common_digits_after2824']==audit['new_common_digits_after_2824']==[6] and phy['unresolved_next_digit_range']==rp['next_digit_range']==audit['unresolved_next_digit_range']==[2,4],'exact_common_CF_and_next_range_agree')
 ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
 for key in ('complete_source_gap_barrier','band_width','contraction'):ck(ball(phy[key]).overlaps(ball(rp[key])),'physical_conclusion_agrees')
 for n,row in audit['children'].items():
  rr=rp['stage2824_children'][n]
  ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'all_eight_audited_children_agree')
 inp=read(ROOT/'r519/input.json');smoothsrc=read(ROOT/'r519/smooth.json');yc=Q(int(inp['y_num']),int(inp['y_den']));scale=arb(10)**smoothsrc['smooth_floor_places'];smooth=arb(2*int(smoothsrc['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 source=(arb(rev['finite_grid'])+arb(0,sum((arb(value).upper() for value in rev['error_components'].values()),arb(0)).upper())).union(arb(rev['complete_source']));green=max(arb(smoothsrc['complete_Green_error']).upper(),sum((arb(v).upper() for v in smoothsrc['Green_error_components']),arb(0)).upper());Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 for n,row in phy['stage2824_joint_branch']['samples'].items():
  center=Q(*map(int,row['center']));hh=b(abs(center-yc));value=Fa+Y*b(center-yc)+arb(0,(hh*(14-hh.log()+arb(3)/2)).upper())
  ck(abs(arb(smoothsrc['original_window_coordinate'])+Y*b(center-yc))<1,'comparison_child_domain')
  ck(row['sign']==(1 if value>0 else -1 if value<0 else 0) and ball(row['F']).overlaps(value),'all_owner_child_signs_and_heights_agree')
 ck(audit['negative_fan_for_all_n_ge']==7 and audit['positive_fan_for_all_n_lt']==6 and audit['remaining_child']==6 and fan['all_children_n_ge7_negative_by_monotone_geometry'] and fan['children1_through5_positive'] and fan['only_child6_contains_original_pair_tube'],'entire_actual_fan_agrees')
 ck(plan['future_grid']==future['future_grid'] and plan['new_left']==future['new_left']=={'first':-28946,'last':-28839,'nodes':108} and plan['total_prospective_nodes']==108 and not plan['historical_recoveries'] and plan['current_stage']==future['target_stage']==2825 and plan['target_child']==future['target_child']==3,'exact_next_108_node_plan_agrees')
 ck(set(plan['prospective_error_components'])==set(future['prospective_error_components']),'future_complete_debit_keyset_agrees')
 for key,value in plan['prospective_error_components'].items():ck(arb(value).overlaps(arb(future['prospective_error_components'][key])),'each_future_debit_agrees')
 for key in ('prospective_analytic_radius','prospective_complete_radius_before_new_serialization'):ck(arb(plan[key]).overlaps(arb(future[key])),'complete_future_radius_agrees')
 for n,row in plan['current_children'].items():
  rr=forecast['stage2825_children'][n];ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'all_latest_stage_children_agree')
 ck(not plan['future_nodes_acquired'] and not plan['future_sign_claimed'] and not future['future_nodes_acquired'] and not future['future_sign_claimed'],'future_sign_not_claimed')
 for data in (src,rev,phy,rp,plan,future,audit,fan):ck(not data['original_pair_exclusion_claimed'] and not data.get('root_existence_claimed',False),'no_original_pair_exclusion_or_existence_claimed')
 out={'scope':'finite comparison after independent results frozen; no Lean/infinite supplier validation','program_sha256':sha(Path(__file__)),'inputs_sha256':{path:sha(BASE/path) for path in files},'node_balls':331,'all_node_balls_overlap':True,'node_ball_containment_counts':contained,'maximum_node_midpoint_difference':st(maxdiff,180),'finite_midpoint_difference':st(mdiff,180),'maximum_exact_root_endpoint_difference':st(b(ediff),180),'all13_current_and_future_debits_agree':True,'exact_common_CF_length':2825,'new_common_digits':[6],'next_digit_range':[2,4],'future_acquisition_nodes':108,'future_signed_correction_and_sign_unacquired':True,'owner_child9_recomputed_after_comparison_started':True,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({key:value for key,value in out.items() if key!='inputs_sha256'},indent=2))
if __name__=='__main__':main()
