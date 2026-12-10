"""Independent complete-budget forecast without increasing either cutoff.

No future source nodes, corrections or physical signs are acquired.
All infinite-source, physical and same-pair suppliers remain conditional.
"""
from independent_acquisition import *
def main():
 ctx.prec=2304;src=read(HERE/'independent_source.json');inp=read(ROOT/'r519/input.json')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and not src['owner_r608_read'],'independent_current_source_identity')
 ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width'])==(464,480,28658,584,'1/90','3*pi/8'),'unchanged_cutoffs_right_step_strip')
 A,S=int(inp['A']),int(inp['S']);aa=b(Q(int(inp['a_num']),int(inp['a_den'])));mu=arb(1)/(6*arb(S)**2)
 disc=load('r608_independent_targeted_disc',ROOT/'r590/review/independent_checks.py')
 @cache
 def budget(bits):return disc.discrepancy(A,S,2**bits)
 def left(M):
  C2,C3=budget(464);t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def tail(J,oldbits,newbits):
  C2,C3=budget(newbits);n0=arb(2**oldbits+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_terminal_monotone_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 er=src['error_components'];future=dict(er)
 ck(left(28658).overlaps(arb(er['left'])),'current_left_debit_reproduced')
 C2,C3=budget(480);G2,G3=disc.discrepancy(A,S,S-1);K=arb(2**464);B=arb(2**480)
 frequency=mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 tr=(arb(584)/90).exp();right=arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr*tr+2*tr+2)
 strip=24/((2*arb.pi()*(3*arb.pi()/8)*90).exp()-1)
 ck(frequency.overlaps(arb(er['source'])) and right.overlaps(arb(er['right'])) and strip.overlaps(arb(er['discretization'])),'unchanged_frequency_right_strip_recomputed')
 M=28658
 while not left(M)<arb('5e-278'):M+=1
 ck(left(M)<arb('5e-278')<left(M-1),'minimal_new_left_endpoint')
 future['left']=st(left(M),180);recover=[]
 specs=[(key,oldbits,newbits,last) for key,oldbits,newbits,_,last in HISTORY]+[('omitted_r608_cutoff_increment',456,464,-28201)]
 for key,oldbits,newbits,current in specs:
  ck(tail(current,oldbits,newbits).overlaps(arb(er[key])),'current_historical_tail_reproduced')
  J=current
  while not tail(J,oldbits,newbits)<arb('1e-281'):J+=1
  ck(tail(J,oldbits,newbits)<arb('1e-281')<tail(J-1,oldbits,newbits),'minimal_new_historical_endpoint')
  future[key]=st(tail(J,oldbits,newbits),180)
  recover.append({'debit':key,'old_bits':oldbits,'new_bits':newbits,'previous_endpoint':current,'first':current+1,'last':J,'nodes':J-current,'tail':future[key]})
 targeted={'left'}|{v[0] for v in specs}
 ck(len(future)==13 and set(future)==set(er),'all_thirteen_analytic_debits_retained')
 for key,value in er.items():
  if key not in targeted:ck(future[key]==value,'untargeted_debit_preserved_verbatim')
 analytic=sum((arb(v).upper() for v in future.values()),arb(0));finite=arb(src['finite_grid']);radius=analytic+finite.rad()+9*arb('1e-300');nodes=M-28658+sum(v['nodes'] for v in recover)
 ck(finite.rad()>=arb(src['reverse_conversion_explicit_radius']),'embedded_reverse_conversion_debit_retained')
 out={'scope':'independent conditional complete-budget same-cutoff forecast; no future nodes corrections or signs',
 'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'future_grid':{'K_bits':464,'B_bits':480,'left':M,'right':584,'h':'1/90','strip_half_width':'3*pi/8'},
 'new_left':{'first':-M,'last':-28659,'nodes':M-28658,'tail':future['left'],'target':'<5e-278; first endpoint'},
 'historical_recoveries':recover,'total_prospective_nodes':nodes,'target_stage':2824,'target_child':6,
 'prospective_error_components':future,'prospective_analytic_radius':st(analytic,180),'retained_serialized_finite_radius':st(finite.rad(),180),
 'prospective_complete_radius_before_new_serialization':st(radius,180),'future_weighted_component_radius_target':'each <=1e-300, nine components',
 'reverse_conversion_debit_already_in_baseline':src['reverse_conversion_debit_already_in_baseline'],'reverse_conversion_explicit_radius':src['reverse_conversion_explicit_radius'],
 'future_source_nodes_acquired':False,'future_signed_correction_acquired':False,'future_physical_child_sign_claimed':False,
 'owner_r608_outputs_read':False,'owner_current_planner_read':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,
 'both_original_fixed_T0_equations_literal_N_preserved':True,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'targeted_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('prospective_error_components','reverse_conversion_debit_already_in_baseline','reverse_conversion_explicit_radius')},indent=2))
if __name__=='__main__':main()
