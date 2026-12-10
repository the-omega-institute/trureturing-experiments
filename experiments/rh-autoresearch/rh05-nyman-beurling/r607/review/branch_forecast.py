"""Independent current physical children and future complete-budget forecast.

No future source nodes are evaluated or future child signs asserted.
All original physical/infinite source suppliers remain conditional; not Lean.
"""
from independent_acquisition import *
def main():
 ctx.prec=22000;src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['program_sha256']==sha(HERE/'independent_physical.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'independent_source_consumer_identity')
 ck(not src['owner_r607_read'] and not phy['owner_r607_read'],'owner_output_not_read')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json');A,S=int(inp['A']),int(inp['S'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));aa=b(Q(int(inp['a_num']),int(inp['a_den'])))
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2820,1),'latest_actual_even_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,13):
  qc=n*q+qp;x=r+Q(1,q*qc);hh=b(abs(x-yc))
  ck(x.denominator==qc and abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1,'full_child_denominator_and_supplier_domain')
  F=Fa+Y*b(x-yc)+arb(0,(hh*(14-hh.log()+arb(3)/2)).upper())
  children[str(n)]={'F':ob(F),'sign':1 if F>0 else -1 if F<0 else 0,'radius':st(F.rad(),150),'midpoint':st(F.mid(),150),'denominator_bits':qc.bit_length()}
 ck([v['sign'] for v in children.values()]==[1,1,0,0,0,0,0,0,0,-1,-1,-1],'complete_current_child_sign_pattern')
 ctx.prec=1664
 discrepancy=load('r607_independent_forecast_discrepancy',ROOT/'r590/review/independent_checks.py')
 @cache
 def budget(bits):return discrepancy.discrepancy(A,S,2**bits)
 mu=arb(1)/(6*arb(S)**2)
 def left(M,kbits):
  C2,C3=budget(kbits);t=(-arb(M)/90).exp()
  return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def frequency(kbits,bbits):
  C2,C3=budget(bbits);G2,G3=discrepancy.discrepancy(A,S,S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def right(J):
  t=(arb(J)/90).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 def omission(J,oldbits,newbits):
  C2,C3=budget(newbits);n0=arb(2**oldbits+1);t=(arb(J)/90).exp();ck(n0*t>3,'finite_Abel_monotone_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28358,456).overlaps(er['left']) and frequency(456,472).overlaps(er['source']) and right(582).overlaps(er['right']),'current_main_debits_reproduced')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0));remaining_left=left(28358,456)
 # Every added left-node subset has absolute weighted sum at most the
 # retained absolute envelope for the entire missing left grid.  Under the
 # unchanged non-left symmetric debits, these inequalities prohibit sign
 # certification even if the remaining left error is reduced to zero.
 for n in ('3','4','5'):
  ck(retained>abs(arb(children[n]['midpoint']))+remaining_left,'robust_left_only_sign_obstruction')
 future=dict(er);future.update(left=left(28658,464),source=frequency(464,480))
 J=-28258
 while not arb(2**456+1)*(arb(J)/90).exp()>3:J+=1
 while not omission(J,456,464)<arb('1e-277'):J+=1
 ck(omission(J-1,456,464)>arb('1e-277'),'minimal_new_cutoff_endpoint')
 future['omitted_r607_cutoff_increment']=omission(J,456,464)
 R=582
 while not right(R)<arb('1e-278'):R+=1
 ck(right(R-1)>arb('1e-278'),'minimal_new_right_endpoint');future['right']=right(R)
 specs=[('omitted_r588_cutoff_increment',400,408,-24551),('omitted_new_cutoff_increment',408,416,-25063),
 ('omitted_r593_cutoff_increment',416,424,-25576),('omitted_r596_cutoff_increment',424,432,-26093),
 ('omitted_r602_cutoff_increment',432,440,-26614),('omitted_r605_cutoff_increment',440,448,-27144),
 ('omitted_r606_cutoff_increment',448,456,-27690)]
 recover=[]
 for key,old,new,previous in specs:
  ck(omission(previous,old,new).overlaps(er[key]),'old_historical_tail_reproduced')
  last=previous
  while not omission(last,old,new)<arb('1e-277'):last+=1
  ck(omission(last-1,old,new)>arb('1e-277'),'minimal_historical_endpoint');future[key]=omission(last,old,new)
  recover.append({'debit':key,'old_bits':old,'new_bits':new,'first':previous+1,'last':last,'nodes':last-previous,'tail':st(future[key],180)})
 ck(future['omitted_increment'] is er['omitted_increment'] and future['discretization'] is er['discretization'],'both_untargeted_analytic_components_preserved')
 ck(len(future)==13,'all_thirteen_future_debits_present')
 analytic=sum((v.upper() for v in future.values()),arb(0));nodes=300+(J+28359)+(R-582)+sum(v['nodes'] for v in recover)
 ck((J,R,nodes)==(-28201,584,592),'prescribed_full_future_partition')
 radius=finite.rad()+analytic+10*arb('1e-300')
 out={'scope':'independent conditional current-child audit and complete future budget forecast; no future nodes or future signs',
 'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),
 'stage2820_children':children,'left_only':{'current_left':28358,'remaining_absolute_left_bound':st(remaining_left,180),'retained_finite_analytic_floor':st(retained,180),'robust_no_sign_children':{k:{'current_midpoint_abs':st(abs(arb(v['midpoint'])),180),'max_left_corrected_midpoint_abs':st(abs(arb(v['midpoint']))+remaining_left,180),'retained_floor_exceeds_max_left_corrected_midpoint':bool(retained>abs(arb(v['midpoint']))+remaining_left)} for k,v in children.items() if v['sign']==0}},
 'future_grid':{'K_bits':464,'B_bits':480,'left':28658,'right':R,'h':'1/90','strip_half_width':'3*pi/8'},
 'new_left':{'first':-28658,'last':-28359,'nodes':300},'new_cutoff':{'old_bits':456,'new_bits':464,'first':-28358,'last':J,'nodes':J+28359},
 'new_right':{'K_bits':456,'first':583,'last':R,'nodes':R-582},'historical_recoveries':recover,'total_nodes':nodes,
 'prospective_error_components':{k:st(v,180) for k,v in future.items()},'combined_analytic_radius':st(analytic,180),
 'retained_finite_radius':st(finite.rad(),180),'combined_complete_radius_before_new_serialization':st(radius,180),
 'new_weighted_component_radius_target':'each <=1e-300; at least1536bits','all_missing_right_cutoff_differences_charged_by_new_omission':True,
 'reverse_conversion_allowance_retained_inside_finite':src['reverse_conversion_debit_already_in_baseline'],
 'owner_r607_outputs_read':False,'owner_current_source_code_seen':False,'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
 'both_original_fixed_T0_equations_and_literal_N_preserved':True,'Lean_verification_claimed':False,'verified_metric_delta':0,
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'branch_forecast.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k!='prospective_error_components'},indent=2),flush=True)
if __name__=='__main__':main()
