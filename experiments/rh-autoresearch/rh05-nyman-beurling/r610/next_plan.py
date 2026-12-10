"""Complete cutoff forecast after measuring the retained left-only floor.

Python>=3.12, python-flint0.8.0. Original analytic/physical suppliers remain
conditional; future signed values and child signs are not acquired.
"""
from native_child import *
from functools import cache
import importlib.util
def st(x):return x.str(180,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json');inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and phy['program_sha256']==sha(HERE/'native_child.py') and phy['source_sha256']==sha(HERE/'refined_source.json'),'current_identity')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c=phy['centers'][-1];ck((c['stage'],c['epsilon'])==(2826,1),'latest_even_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,19):
  den=n*q+qp;x=r+Q(1,q*den);h=ab(abs(x-yc))
  ck(x.denominator==den and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'full_child_denominator_and_domain')
  F=Fa+Y*ab(x-yc)+arb(0,(h*(arb(31)/2-h.log())).upper())
  children[str(n)]={'F':ob(F),'midpoint':st(F.mid()),'radius':st(F.rad()),'sign':1 if F>0 else -1 if F<0 else 0}
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);aa=ab(Q(int(inp['a_num']),int(inp['a_den'])));mu=arb(1)/(6*arb(S)**2)
 sp=importlib.util.spec_from_file_location('r610_owner_discrepancy',ROOT/'r563/denominator_discrepancy.py');disc=importlib.util.module_from_spec(sp);sp.loader.exec_module(disc)
 @cache
 def budget(bits):return disc.budget(Q(A,S),2**bits)
 def left(M,bits):
  d=budget(bits);t=(-arb(M)/90).exp();return mu*t/2+ab(d['C2'])*t*t/(2*arb(1).exp())+abs(aa)*ab(d['C3'])*t**3/18
 def frequency(kbits,bbits):
  d=budget(bbits);g=disc.budget(Q(A,S),S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+ab(d['C2'])/(K+1)**2+ab(g['C2'])/(B+1)**2+abs(aa)/3*(ab(d['C3'])/(K+1)**3+ab(g['C3'])/(B+1)**3)
 def tail(J):
  d=budget(472);n0=arb(2**464+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_monotone_domain')
  return (ab(d['C2'])+abs(aa)*ab(d['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28946,464).overlaps(er['left']) and frequency(464,480).overlaps(er['source']),'old_main_bounds_reproduced')
 floor=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0));obstructions={}
 for n,row in children.items():
  cap=abs(arb(row['midpoint']))+er['left']
  if cap<floor:
   ck(row['sign']==0,'left_only_obstruction')
   obstructions[n]={'maximum_left_corrected_midpoint_abs':st(cap),'retained_nonleft_floor':st(floor)}
 ck(set(map(int,obstructions))==set(range(2,8)),'measured_children2_through7_obstructed')
 future=dict(src['error_components']);future['source']=st(frequency(472,488));J=-28946
 while not arb(2**464+1)*(arb(J)/90).exp()>3:J+=1
 while not tail(J)<arb('1e-281'):J+=1
 ck(tail(J)<arb('1e-281')<tail(J-1),'minimal_cutoff_tail_endpoint')
 future['omitted_r611_cutoff_increment']=st(tail(J))
 fixed=finite.rad()+sum((arb(v).upper() for k,v in future.items() if k!='left'),arb(0))+2*arb('1e-300')
 M=28946;threshold=arb('5e-280')
 while not fixed+left(M,472)<threshold:M+=1
 ck(fixed+left(M,472)<threshold<fixed+left(M-1,472),'minimal_left_endpoint_for_complete_budget')
 future['left']=st(left(M,472))
 for k,v in src['error_components'].items():
  if k not in ('left','source'):ck(future[k]==v,'every_untargeted_debit_verbatim')
 ck(len(future)==14 and (M,J)==(29054,-28714),'complete_fourteen_debit_partition')
 analytic=sum((arb(v).upper() for v in future.values()),arb(0));total=analytic+finite.rad()+2*arb('1e-300')
 ck(total<threshold,'complete_prospective_budget')
 out={'scope':'conditional current children and minimum-left K472/B488 budget forecast; not future sign evidence',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),'physical_sha256':sha(HERE/'native_child.json'),
  'current_stage':2826,'target_child':3,'current_children':children,
  'left_only':{'remaining_absolute_left_bound':st(er['left']),'retained_nonleft_finite_floor':st(floor),'robust_obstructions':obstructions},
  'future_grid':{'K_bits':472,'B_bits':488,'left':M,'right':584,'h':'1/90','strip_half_width':'3*pi/8'},
  'new_left':{'K_bits':472,'first':-M,'last':-28947,'nodes':M-28946},
  'new_cutoff':{'old_bits':464,'new_bits':472,'first':-28946,'last':J,'nodes':J+28947},
  'new_right_nodes':0,'historical_recoveries':[],'total_prospective_nodes':M+J+1,
  'prospective_error_components':future,'prospective_analytic_radius':st(analytic),
  'prospective_complete_radius_before_new_serialization':st(total),'predecessor_complete_radius':st(fixed+left(M-1,472)),
  'retained_finite_radius':st(finite.rad()),'future_weighted_component_radius_target':'two components each<=1e-300; at least1536bits',
  'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
  'both_original_fixed_T0_equations_literal_N_preserved':True,'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('future_grid','new_left','new_cutoff','total_prospective_nodes','prospective_analytic_radius','prospective_complete_radius_before_new_serialization','predecessor_complete_radius','total_assertions')},indent=2))
if __name__=='__main__':main()
