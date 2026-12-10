"""Independent fixed-cutoff complete-budget forecast, without future acquisition.

Conditional analytic/physical suppliers and both original equations persist.
The cutoff is the first left endpoint making the complete radius below 3e-278;
this is a budget target, not a predicted future signed correction or sign.
"""
from independent_acquisition import *
def main():
 ctx.prec=2304;src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json');inp=read(ROOT/'r519/input.json')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['program_sha256']==sha(HERE/'independent_physical.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'current_input_identity')
 ck(not src['owner_r609_read'] and not phy['owner_r609_read'],'owner_current_outputs_unread')
 ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width'])==(464,480,28838,584,'1/90','3*pi/8'),'current_grid')
 A,S=int(inp['A']),int(inp['S']);aa=b(Q(int(inp['a_num']),int(inp['a_den'])));mu=arb(1)/(6*arb(S)**2)
 disc=load('r609_next_discrepancy',ROOT/'r590/review/independent_checks.py');C2,C3=disc.discrepancy(A,S,2**464)
 def left(M):
  t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 er=src['error_components'];finite=arb(src['finite_grid']);ck(left(28838).overlaps(arb(er['left'])),'current_left_reproduced')
 fixed=finite.rad()+sum((arb(v).upper() for k,v in er.items() if k!='left'),arb(0));M=28838;new_allowance=arb('1e-300');target=arb('3e-278')
 while not fixed+left(M)+new_allowance<target:M+=1
 ck(fixed+left(M)+new_allowance<target<fixed+left(M-1)+new_allowance,'first_complete_radius_endpoint_below_target')
 ck(M==28946,'exact_next_left_endpoint')
 future=dict(er);future['left']=st(left(M),180)
 for k,v in er.items():
  if k!='left':ck(future[k]==v,'every_untargeted_debit_preserved_verbatim')
 ck(len(future)==13,'complete_thirteen_debits')
 ck(finite.rad()>=arb(src['reverse_conversion_explicit_radius']),'embedded_reverse_conversion_retained')
 analytic=sum((arb(v).upper() for v in future.values()),arb(0));complete=analytic+finite.rad()+new_allowance
 ck(abs(complete-(fixed+left(M)+new_allowance))<arb('1e-450'),'serialized_budget_rounding_measured')
 ck(complete<target<fixed+left(M-1)+new_allowance,'serialized_complete_threshold_preserved')
 out={'scope':'independent conditional next left-only budget; no future nodes or signs','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'future_grid':{'K_bits':464,'B_bits':480,'left':M,'right':584,'h':'1/90','strip_half_width':'3*pi/8'},'new_left':{'first':-M,'last':-28839,'nodes':M-28838},'target_stage':2825,'target_child':3,'complete_radius_target':'<3e-278; first left-only endpoint before serialization','prospective_error_components':future,'prospective_analytic_radius':st(analytic,180),'retained_finite_radius':st(finite.rad(),180),'retained_finite_nonleft_floor':st(fixed,180),'new_weighted_component_radius_target':'<=1e-300','prospective_complete_radius_before_new_serialization':st(complete,180),'predecessor_complete_radius':st(fixed+left(M-1)+new_allowance,180),'reverse_conversion_explicit_radius':src['reverse_conversion_explicit_radius'],'future_nodes_acquired':False,'future_signed_correction_acquired':False,'future_sign_claimed':False,'both_original_fixed_T0_equations_literal_N_preserved':True,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,'owner_r609_outputs_read':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'targeted_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('new_left','prospective_analytic_radius','prospective_complete_radius_before_new_serialization','predecessor_complete_radius','total_assertions')},indent=2))
if __name__=='__main__':main()
