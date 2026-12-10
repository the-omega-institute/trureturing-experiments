"""Independent latest-child uncertainty and complete left-only forecast.

No future source nodes are acquired; physical and analytic suppliers
remain conditional, with both original equations and literal N retained.
"""
from independent_acquisition import *
def main():
 ctx.prec=22000;src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(not src['owner_r611_read'] and not phy['owner_r611_read'],'current_owner_outputs_not_read')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['program_sha256']==sha(HERE/'independent_physical.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'independent_input_identity')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json');A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));aa=b(Q(int(inp['a_num']),int(inp['a_den'])))
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 c=phy['centers'][-1];ck(c['stage']>=2826 and c['epsilon']==(-1)**c['stage'],'latest_actual_stage_orientation');r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,19):
  qc=n*q+qp;x=r+c['epsilon']*Q(1,q*qc);hh=b(abs(x-yc));ck(x.denominator==qc and abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1,'full_denominator_and_domain')
  F=Fa+Y*b(x-yc)+arb(0,(hh*(14-hh.log()+arb(3)/2)).upper())
  children[str(n)]={'F':ob(F),'sign':1 if F>0 else -1 if F<0 else 0,'midpoint':st(F.mid(),180),'radius':st(F.rad(),180),'denominator_bits':qc.bit_length()}
 ctx.prec=2304;disc=load('r611_forecast_disc',ROOT/'r590/review/independent_checks.py');C2,C3=disc.discrepancy(A,S,2**472);mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 ck(left(29054).overlaps(er['left']),'current_left_reproduced')
 fixed=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0));remaining=left(29054);forecasts={}
 for extra in (50,100,150,200,300):
  future={k:v for k,v in src['error_components'].items()};future['left']=st(left(29054+extra),180)
  complete=finite.rad()+sum((arb(v).upper() for v in future.values()),arb(0))+arb('1e-300')
  ck(len(future)==14 and all(future[k]==src['error_components'][k] for k in future if k!='left'),'every_other_debit_preserved')
  forecasts[str(extra)]={'new_left':29054+extra,'first':-29054-extra,'last':-29055,'nodes':extra,'tail':st(left(29054+extra),180),'prospective_complete_radius_before_new_serialization':st(complete,180),'prospective_error_components':future,'signed_correction_acquired':False,'future_child_sign_claimed':False}
 robust={}
 for n,v in children.items():
  cap=abs(arb(v['midpoint']))+remaining
  if cap<fixed:
   ck(v['sign']==0,'retained_floor_obstructs_selected_current_height')
   robust[n]={'max_possible_left_corrected_midpoint_abs':st(cap,180),'retained_floor':st(fixed,180)}
 out={'scope':'independent conditional current physical children and complete left-only forecasts; no future source acquisition or sign',
 'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'latest_stage':c['stage'],'latest_stage_children':children,
 'remaining_absolute_left_bound':st(remaining,180),'retained_finite_nonleft_floor':st(fixed,180),'robust_left_only_obstructions':robust,'left_only_forecasts':forecasts,
 'owner_r611_outputs_read':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,'both_original_equations_fixed_T0_literal_N_preserved':True,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'branch_forecast.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'latest_stage_signs':{k:v['sign'] for k,v in children.items()},'latest_stage_midpoints':{k:v['midpoint'] for k,v in children.items()},'left':out['remaining_absolute_left_bound'],'retained_nonleft':out['retained_finite_nonleft_floor'],'robust_obstructions':robust,'radii':{k:v['prospective_complete_radius_before_new_serialization'] for k,v in forecasts.items()},'total_assertions':out['total_assertions']},indent=2))
if __name__=='__main__':main()
