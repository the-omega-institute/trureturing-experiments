"""Independent complete K472/B488 prospective budget; no future values/signs.

The current retained source/physical suppliers remain conditional. All original
pair restrictions and separate analytic and reverse-conversion debits persist.
"""
from independent_acquisition import *
def main():
 ctx.prec=2304
 src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json');forecast=read(HERE/'branch_forecast.json');inp=read(ROOT/'r519/input.json')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['program_sha256']==sha(HERE/'independent_physical.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'own_input_identity')
 ck(not src['owner_r610_read'] and not phy['owner_r610_read'],'owner_current_output_unread')
 ck((src['K_bits'],src['B_bits'],src['left'],src['right'])==(464,480,28946,584),'old_grid_identity')
 A,S=int(inp['A']),int(inp['S']);aa=b(Q(int(inp['a_num']),int(inp['a_den'])));mu=arb(1)/(6*arb(S)**2)
 disc=load('r610_cutoff_plan_disc',ROOT/'r590/review/independent_checks.py')
 @cache
 def budget(bits):return disc.discrepancy(A,S,2**bits)
 def left(M,bits):
  C2,C3=budget(bits);t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def frequency(kbits,bbits):
  C2,C3=budget(bbits);G2,G3=disc.discrepancy(A,S,S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def tail(J,oldbits,newbits):
  C2,C3=budget(newbits);n0=arb(2**oldbits+1);t=(arb(J)/90).exp();ck(n0*t>3,'monotone_Abel_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 er=src['error_components'];finite=arb(src['finite_grid']);ck(left(28946,464).overlaps(arb(er['left'])) and frequency(464,480).overlaps(arb(er['source'])),'old_main_debits_reproduced')
 future=dict(er);future['source']=st(frequency(472,488),180)
 J=-28946
 while not arb(2**464+1)*(arb(J)/90).exp()>3:J+=1
 while not tail(J,464,472)<arb('1e-281'):J+=1
 ck(tail(J,464,472)<arb('1e-281')<tail(J-1,464,472),'minimal_new_cutoff_endpoint')
 future['omitted_r611_cutoff_increment']=st(tail(J,464,472),180)
 fixed=finite.rad()+sum((arb(v).upper() for k,v in future.items() if k!='left'),arb(0))+2*arb('1e-300')
 M=28946;target=arb('5e-280')
 while not fixed+left(M,472)<target:M+=1
 ck(fixed+left(M,472)<target<fixed+left(M-1,472),'minimal_left_complete_radius_endpoint')
 future['left']=st(left(M,472),180)
 for k,v in er.items():
  if k not in ('left','source'):ck(future[k]==v,'every_untargeted_debit_retained_verbatim')
 ck(len(future)==14,'all_fourteen_future_debits')
 ck(finite.rad()>=arb(src['reverse_conversion_explicit_radius']),'separate_reverse_conversion_in_finite_baseline')
 total=sum((arb(v).upper() for v in future.values()),arb(0))+finite.rad()+2*arb('1e-300')
 ck(total<target and abs(total-(fixed+left(M,472)))<arb('1e-450'),'serialized_complete_budget')
 out={'scope':'independent conditional minimum-left K472/B488 complete-budget forecast; future signed corrections and signs unacquired','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'current_stage':phy['common_cf_length'],'target_child':3,'complete_radius_target':'<5e-280 before new serialization','future_grid':{'K_bits':472,'B_bits':488,'left':M,'right':584,'h':'1/90','strip_half_width':'3*pi/8'},'new_left':{'K_bits':472,'first':-M,'last':-28947,'nodes':M-28946},'new_cutoff':{'old_bits':464,'new_bits':472,'first':-28946,'last':J,'nodes':J+28947},'new_right_nodes':0,'historical_recoveries':[],'total_prospective_nodes':M+J+1,'prospective_error_components':future,'prospective_analytic_radius':st(sum((arb(v).upper() for v in future.values()),arb(0)),180),'prospective_complete_radius_before_new_serialization':st(total,180),'predecessor_complete_radius':st(fixed+left(M-1,472),180),'retained_finite_radius':st(finite.rad(),180),'both_original_fixed_T0_equations_literal_N_preserved':True,'future_values_acquired':False,'future_signs_claimed':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'owner_r610_outputs_read':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'cutoff_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('future_grid','new_left','new_cutoff','total_prospective_nodes','prospective_complete_radius_before_new_serialization','predecessor_complete_radius','total_assertions')},indent=2))
if __name__=='__main__':main()
