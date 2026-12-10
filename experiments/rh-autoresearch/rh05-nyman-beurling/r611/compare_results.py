"""Compare independently frozen scalar and owner finite-source consumers.

Agreement does not discharge the infinite analytic/physical suppliers.
"""
from native_child import *
def ball(v):return arb(v[0]).union(arb(v[1]))
def st(v):return v.str(180,more=True)
def main():
 ctx.prec=22000
 names={'refined_source.json':'refine_source.py','native_child.json':'native_child.py','next_plan.json':'next_plan.py','shifted_cusp_audit.json':'shifted_cusp_audit.py','review/independent_source.json':'review/independent_acquisition.py','review/independent_physical.json':'review/independent_physical.py','review/actual_fan.json':'review/actual_fan.py','review/branch_forecast.json':'review/branch_forecast.py','review/height_audit.json':'review/height_audit.py'}
 data={k:read(HERE/k) for k in names}
 for k,p in names.items():ck(data[k]['program_sha256']==sha(HERE/p),'producer_identity')
 src=data['refined_source.json'];rev=data['review/independent_source.json'];phy=data['native_child.json'];rp=data['review/independent_physical.json'];fan=data['review/actual_fan.json'];plan=data['next_plan.json'];fc=data['review/branch_forecast.json']
 ck(not rev['owner_r611_read'] and not rp['owner_r611_read'] and not fc['owner_r611_outputs_read'] and not fan['owner_r611_read'],'independent_data_frozen')
 ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'one_literal_input')
 own={(v['stage'],v['j']):arb(v['value']) for v in src['selected_nodes']};other={(v['stage'],v['j']):arb(v['value']) for v in rev['rows']}
 expected={('new_left',j) for j in range(-29054,-28946)}|{('new_cutoff',j) for j in range(-28946,-28713)}
 ck(set(own)==set(other)==expected and len(own)==341,'full341_node_partition')
 mxd=arb(0);contained=0
 for k,v in own.items():
  ck(v.overlaps(other[k]),'each_scalar_node_overlaps');contained+=v.contains(other[k]);mxd=max(mxd,abs(v.mid()-other[k].mid()))
 ck(len(src['error_components'])==len(rev['error_components'])==14,'complete14_debits')
 for k,v in src['error_components'].items():ck(arb(v).overlaps(arb(rev['error_components'][k])),'each_analytic_debit_agrees')
 for k in ('correction','finite_grid','complete_source'):ck(arb(src[k]).overlaps(arb(rev[k])),'finite_source_agrees')
 md=abs(arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid());ck(md<arb(src['serialized_finite_radius'])/10**6,'subordinate_finite_midpoint_difference')
 ep=[Q(*map(int,v)) for v in phy['original_root_band']];re=[Q(*map(int,v)) for v in rp['original_root_band']];ed=max(abs(a-b) for a,b in zip(ep,re))
 ck(max(ep[0],re[0])<min(ep[1],re[1]) and ab(ed)<ab(ep[1]-ep[0])/10**6,'same_original_pair_tube')
 ck(phy['new_common_cf_length']==rp['common_cf_length']==2828 and phy['new_common_digits_after_2826']==rp['new_common_digits_after2826']==[2,1] and phy['unresolved_next_digit_range']==rp['next_digit_range']==[3,7],'exact_common_digits')
 ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
 for k in ('complete_source_gap_barrier','band_width','contraction'):ck(ball(phy[k]).overlaps(ball(rp[k])),'physical_output_agrees')
 for n,row in phy['stage2826_joint_branch']['samples'].items():
  rr=rp['stage2826_children'][n];ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'actual_parent_child_agrees')
 ck(fan['all_children_n_ge3_negative_by_monotone_geometry'] and fan['child1_positive'] and fan['only_child2_contains_original_pair_tube'],'independent_infinite_fan_certificate')
 for n,row in plan['current_children'].items():
  rr=fc['latest_stage_children'][n];ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'latest18_children_agree')
 ff=fc['left_only_forecasts']['100']
 ck(plan['new_left']=={k:ff[k] for k in ('first','last','nodes')} and plan['total_prospective_nodes']==100,'same100_future_nodes')
 ck(len(plan['prospective_error_components'])==len(ff['prospective_error_components'])==14,'all14_future_debits')
 for k,v in plan['prospective_error_components'].items():ck(arb(v).overlaps(arb(ff['prospective_error_components'][k])),'each_future_debit_agrees')
 ck(arb(plan['prospective_complete_radius_before_new_serialization']).overlaps(arb(ff['prospective_complete_radius_before_new_serialization'])),'future_complete_budget_agrees')
 for obj in data.values():ck(not obj.get('original_pair_exclusion_claimed',False) and not obj.get('root_existence_claimed',False),'no_existence_or_exclusion_claim')
 out={'scope':'independent finite comparison, not infinite supplier/Lean verification','program_sha256':sha(Path(__file__)),'input_sha256':{k:sha(HERE/k) for k in names},'nodes':341,'owner_contains_scalar_node_balls':contained,'maximum_node_midpoint_difference':st(mxd),'finite_midpoint_difference':st(md),'maximum_exact_root_band_endpoint_difference':st(ab(ed)),'all14_current_and_future_debits_agree':True,'common_stage':2828,'new_digits':[2,1],'next_digit_range':[3,7],'future_left_nodes':100,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ('input_sha256','assertions')},indent=2))
if __name__=='__main__':main()
