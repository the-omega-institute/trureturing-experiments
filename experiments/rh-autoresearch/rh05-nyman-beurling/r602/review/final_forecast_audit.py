"""Independent prospective endpoint and retained-component verification.

No future source node is evaluated. The radius forecast is conditional on
an eventual R587 correction of radius at most 1e-300 and retained suppliers.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=150):return v.str(n,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def ball(v):return arb(v[0]).union(arb(v[1]))
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def main():
 ctx.prec=22000
 plan=read(HERE.parent/'next_plan.json');src=read(HERE.parent/'refined_source.json')
 phy=read(HERE.parent/'native_child.json');comparison=read(HERE.parent/'comparison.json')
 own=read(HERE/'independent_source.json');audit=read(HERE/'next_child_audit.json')
 ck(plan['program_sha256']==sha(HERE.parent/'next_plan.py'),'current_plan_producer')
 ck(plan['source_sha256']==sha(HERE.parent/'refined_source.json'),'current_owner_source')
 ck(src['program_sha256']==sha(HERE.parent/'refine_source.py'),'current_source_producer')
 ck(audit['program_sha256']==sha(HERE/'next_child_audit.py'),'independent_floor_producer')
 ck(plan['prospective_total_nodes']==501,'forecast_exact_total_nodes')
 for key,limit in [('repaired_r588_radius','2.154889e-490'),
         ('reconstructed_old_finite_radius','3.194401e-261'),
         ('new_correction_radius','3.255889e-481'),
         ('raw_finite_radius','3.194401e-261'),('analytic_radius','3.462488e-261'),
         ('raw_complete_radius','6.656888e-261'),('serialized_complete_radius','6.660001e-261')]:
  ck(arb(src[key])<arb(limit),'owner_raw_or_explicit_serialized_radius_text')
 ck(arb(own['replacement_r588_radius'])<arb('3.337445e-375'),'independent_raw_replacement_radius_text')
 ck(ball(phy['complete_source_radius'])<arb('6.662488e-261'),'complete_physical_source_radius_text')
 ck(ball(phy['band_width'])<arb('2.909542e-2892') and ball(phy['contraction'])>arb('153.0959687'),'physical_band_text')
 ck(ball(phy['complete_source_gap_barrier'])>arb('1.05476236e4077'),'conditional_gap_barrier_text')
 ck(phy['new_common_cf_length']==2808 and phy['new_common_digits_after_2804']==[23,1,2,1]
    and phy['unresolved_next_digit_range']==[2,4],'common_digit_text')
 ck(int(phy['centers'][-1]['q']).bit_length()==4802,'current_full_denominator_bits_text')
 samples=phy['stage2804_joint_branch']['samples']
 for n,lo,hi in [('23','1.038516e-258','1.051842e-258'),('24','-3.727802e-259','-3.594552e-259')]:
  ck(arb(lo)<ball(samples[n]['F'])<arb(hi),'actual_child_height_text')
  ck(int(samples[n]['q']).bit_length()==4800,'old_child_full_denominator_bits_text')
 phase=phy['stage2804_joint_branch']['root_tail_phase']
 # Compare the saved directed endpoints directly: rebuilding their outer
 # ball would add a new magnitude rounding of the phase width.
 ck(arb('23.72759896085')<arb(phase[0]) and arb(phase[1])<arb('23.73723045503'),'actual_tail_phase_text')
 for key,lim in [('left','3.279595e-263'),('source','6.835877e-264'),
        ('omitted_r602_cutoff_increment','1.631749e-263'),
        ('omitted_r588_cutoff_increment','9.564871e-262'),
        ('omitted_new_cutoff_increment','6.620662e-262'),
        ('omitted_r593_cutoff_increment','8.442314e-262'),
        ('omitted_r596_cutoff_increment','9.437538e-262'),
        ('omitted_increment','6.976899e-431'),('right','2.290268e-269'),
        ('discretization','1.132315e-288')]:
  ck(arb(src['error_components'][key])<arb(lim),'all_ten_analytic_text_bounds')
 ck(abs(arb(comparison['finite_midpoint_difference']))<arb('3.242e-369'),'midpoint_difference_text')
 ck(arb(comparison['maximum_exact_root_endpoint_difference'])<arb('7.078e-3001'),'exact_root_endpoint_difference_text')
 ck(abs(arb(comparison['analytic_upper_rounding_difference']))<arb('1e-400'),'independent_analytic_upper_rounding_text')
 for n in ('2','3','4','5'):
  a=plan['stage2808_children'][n];v=audit['children'][n]
  ck(a['sign']==v['sign'] and ball(a['F']).overlaps(ball(v['F'])),'independent_same_child_conclusion')
  # Nominals from differently serialized finite midpoints have a known
  # tiny translation; compare using that exact midpoint translation.
  shift=arb(src['finite_grid']).mid()-arb(own['finite_grid']).mid()
  ck((ball(a['nominal_height'])+shift).overlaps(ball(v['nominal_height'])),'independent_nominal_midpoint_translation')
  ck(ball(a['retained_radius_lower_bound']).overlaps(ball(v['retained_finite_and_historical_radius'])),'same_retained_certificate_radius')
  ck(ball(a['maximum_remaining_recovery_shift']).overlaps(ball(v['maximum_remaining_recovery_shift'])),'same_complete_removable_budget')
  if n in ('3','4'):
   R=ball(a['retained_radius_lower_bound']);m=ball(a['nominal_height']);T=ball(a['maximum_remaining_recovery_shift'])
   margin=R.lower()-abs(m).upper()-T.upper()
   target=arb('5.27840120e-261' if n=='3' else '4.25168328e-262')
   ck(margin>target,'strict_method_floor_text_bound')
 ck(ball(plan['stage2808_children']['3']['retained_radius_lower_bound'])>arb('6.606538319667883639e-261'),'text_R_lower_bound')
 ck(ball(plan['stage2808_children']['3']['maximum_remaining_recovery_shift'])<arb('5.594933462958651069e-263'),'text_T_upper_bound')
 p587=read(ROOT/'r587/extended_source.json');p586=read(ROOT/'r586/precise_grid.json');p573=read(ROOT/'r573/incremental_source.json')
 old587=b(0)+arb(p586['finite_grid_enclosure'])+sum((arb(v) for v in p573['parts'].values()),arb(0))/90+arb(p587['extension'])
 # Independently serialized component intervals widen this reconstruction.
 # The saved aggregate is therefore contained in this reconstructed ball,
 # while its midpoint translation remains far below every retained radius.
 ck(old587.contains(arb(p587['finite_grid'])),'R587_component_union_contains_saved_finite_ball')
 ck(abs(old587.mid()-arb(p587['finite_grid']).mid())<arb('1e-380'),'R587_reconstruction_midpoint_translation_subordinate')
 ck(arb(p587['extension']).rad()>arb('3.110000e-261'),'R587_dominant_saved_radius_text')
 retained=arb(p586['finite_grid_enclosure'])+sum((arb(v) for v in p573['parts'].values()),arb(0))/90
 retained+=arb(own['replacement_r588_correction'])
 for n in (591,593,594,595,596):retained+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
 for v in read(ROOT/'r597/refined_source.json')['replacement_corrections'].values():retained+=arb(v)
 retained+=arb(read(ROOT/'r601/refined_source.json')['correction'])+arb(own['correction'])
 repaired=retained.rad()+arb('1e-300')
 ck(repaired<arb('8.928890e-263'),'prospective_finite_text_bound')
 # Arb magnitude radii are upper bounds rounded separately during addition;
 # changed grouping can alter them without changing the enclosed value.
 ck(abs(repaired-arb(plan['prospective_reconstructed_finite_radius']))<arb('1e-270'),'independent_reconstruction_upper_rounding_subordinate')
 # Independent discrepancy implementation, not the producer's budget API.
 ctx.prec=1664
 dis=load('r602_final_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 inp=read(ROOT/'r519/input.json');A,S=int(inp['A']),int(inp['S']);a=b(Q(int(inp['a_num']),int(inp['a_den'])))
 future={k:arb(v) for k,v in own['error_components'].items()};stages=[]
 specs=[('omitted_r588_cutoff_increment',400,408,-24587,-24570,'7.161650e-267'),
        ('omitted_new_cutoff_increment',408,416,-25105,-25085,'7.630357e-267'),
        ('omitted_r593_cutoff_increment',416,424,-25630,-25604,'9.939985e-267'),
        ('omitted_r596_cutoff_increment',424,432,-26166,-26128,'8.819066e-267')]
 for key,oldbits,newbits,oldend,expected,textbound in specs:
  C2,C3=dis.discrepancy(A,S,2**newbits);n0=arb(2**oldbits+1)
  def tail(j):
   t=(arb(j)/90).exp();ck(n0*t>3,'decreasing_log_envelope_domain')
   return (b(C2)+abs(a)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
  ck(tail(oldend).overlaps(future[key]),'independent_old_tail_reproduced')
  end=oldend
  while not tail(end)<arb('1e-266'):end+=1
  ck(end==expected and tail(end-1)>arb('1e-266'),'independent_minimal_integer_endpoint')
  v=tail(end);ck(v<arb(textbound),'next_tail_text_bound')
  row=next(s for s in plan['prospective_historical_recoveries'] if s['debit']==key)
  ck((row['first'],row['last'],row['nodes'])==(oldend+1,end,end-oldend),'producer_endpoint_partition_agreement')
  ck(abs(v-arb(row['prospective_tail']))<arb('1e-400'),'independent_tail_rounding_agreement')
  future[key]=v;stages.append({'debit':key,'first':oldend+1,'last':end,'nodes':end-oldend,'tail':st(v)})
 analytic=sum((v.upper() for v in future.values()),arb(0));combined=analytic+repaired
 ck(analytic<arb('5.598289e-263') and combined<arb('1.452718e-262'),'prospective_complete_text_bounds')
 ck(abs(analytic-arb(plan['prospective_analytic_radius']))<arb('1e-400'),'independent_analytic_rounding_agreement')
 ck(sum(v['nodes'] for v in stages)+400==501,'independent_exact_501_node_count')
 out={'scope':'independent future-budget and current-floor audit; no future source acquisition and no Lean','program_sha256':sha(Path(__file__)),'owner_plan_sha256':sha(HERE.parent/'next_plan.json'),'independent_source_sha256':sha(HERE/'independent_source.json'),'independent_discrepancy_sha256':sha(ROOT/'r590/review/independent_checks.py'),'prospective_historical_recoveries':stages,'prospective_finite_radius':st(repaired),'prospective_analytic_radius':st(analytic),'prospective_complete_radius_before_new_arithmetic_and_serialization':st(combined),'raw_and_serialized_correction_radii':{'owner_R588_raw':src['repaired_r588_radius'],'owner_R588_serialized':st(arb(src['repaired_r588_correction']).rad()),'independent_R588_raw':own['replacement_r588_radius'],'independent_R588_serialized':st(arb(own['replacement_r588_correction']).rad()),'owner_new_raw':src['new_correction_radius'],'owner_new_serialized':st(arb(src['correction']).rad())},'future_source_nodes_evaluated':0,'text_numerical_bounds_passed_with_explicit_raw_correction_radius_qualifiers':True,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'final_forecast_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
