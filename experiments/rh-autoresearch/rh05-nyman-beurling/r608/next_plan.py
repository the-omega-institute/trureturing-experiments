"""A complete unchanged-cutoff forecast focused on retained historical tails.

Python>=3.12, python-flint0.8.0. Conditional suppliers; future nodes and
future signs are unacquired. The original root-pair problem remains open.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(180,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
SPECS=[('omitted_r588_cutoff_increment',400,408,-24542),
 ('omitted_new_cutoff_increment',408,416,-25052),
 ('omitted_r593_cutoff_increment',416,424,-25564),
 ('omitted_r596_cutoff_increment',424,432,-26078),
 ('omitted_r602_cutoff_increment',432,440,-26596),
 ('omitted_r605_cutoff_increment',440,448,-27118),
 ('omitted_r606_cutoff_increment',448,456,-27649),
 ('omitted_r608_cutoff_increment',456,464,-28201)]
def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json');inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and phy['program_sha256']==sha(HERE/'native_child.py') and
    phy['source_sha256']==sha(HERE/'refined_source.json'),'current_source_and_consumer_identity')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2824,1),'unchanged_next_actual_even_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,19):
  qn=n*q+qp;x=r+Q(1,q*qn);h=ab(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'full_denominator_and_domain')
  F=Fa+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  children[str(n)]={'F':ob(F),'midpoint':st(F.mid()),'radius':st(F.rad()),'sign':1 if F>0 else -1 if F<0 else 0}
 ck(children['6']['sign']==0 and children['7']['sign']==0,'preselected_unresolved_next_children')
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])));mu=arb(1)/(6*arb(S)**2)
 disc=load('r608_plan_disc',ROOT/'r563/denominator_discrepancy.py')
 @cache
 def budget(b):return disc.budget(Q(A,S),2**b)
 def left(M):
  bk=budget(464);t=(-arb(M)/90).exp()
  return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 def frequency():
  bk=budget(480);g=disc.budget(Q(A,S),S-1);K=arb(2**464);B=arb(2**480)
  return mu/K+ab(bk['C2'])/(K+1)**2+ab(g['C2'])/(B+1)**2+abs(a)/3*(ab(bk['C3'])/(K+1)**3+ab(g['C3'])/(B+1)**3)
 def right(J):
  t=(arb(J)/90).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 def tail(J,old,new):
  bk=budget(new);n0=arb(2**old+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_monotone_domain')
  return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28658).overlaps(er['left']) and frequency().overlaps(er['source']) and right(584).overlaps(er['right']),'all_current_main_debits_recomputed')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 historical=sum((er[k].upper() for k,_,_,_ in SPECS),arb(0))
 samples={}
 for extra in (50,100,150,200,300):
  samples[str(extra)]={'left':st(left(28658+extra)),'prospective_complete_radius_before_new_arithmetic_and_serialization':st(retained+left(28658+extra))}
 future_strings=dict(src['error_components']);M=28658
 while not left(M)<arb('5e-278'):M+=1
 ck(left(M-1)>arb('5e-278'),'minimal_left_endpoint')
 future_strings['left']=st(left(M));recs=[]
 for k,old,new,previous in SPECS:
  ck(tail(previous,old,new).overlaps(er[k]),'every_current_historical_debit_recomputed')
  end=previous
  while not tail(end,old,new)<arb('1e-281'):end+=1
  ck(tail(end-1,old,new)>arb('1e-281'),'minimal_historical_endpoint')
  future_strings[k]=st(tail(end,old,new))
  recs.append({'debit':k,'old_bits':old,'new_bits':new,'first':previous+1,'last':end,'nodes':end-previous,'tail':future_strings[k]})
 targeted={'left'}|{v[0] for v in SPECS}
 for k,v in src['error_components'].items():
  if k not in targeted:ck(future_strings[k]==v,'untargeted_debit_string_preserved')
 ck(len(future_strings)==13,'all_thirteen_future_debits')
 analytic=sum((arb(v).upper() for v in future_strings.values()),arb(0))
 prospective=analytic+finite.rad()+9*arb('1e-300');nodes=M-28658+sum(v['nodes'] for v in recs)
 ck(prospective<arb('8e-278'),'complete_forecast_small_enough_to_test_child6')
 out={'scope':'conditional unchanged-cutoff next-acquisition forecast; no future signed source or sign',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),'physical_sha256':sha(HERE/'native_child.json'),
  'current_stage':2824,'current_children':children,'target_child':6,
  'left_only':{'remaining_absolute_left_bound':st(er['left']),'retained_nonleft_finite_floor':st(retained),'historical_cutoff_floor':st(historical),'samples':samples},
  'future_grid':{'K_bits':464,'B_bits':480,'left':M,'right':584,'h':'1/90','strip_half_width':src['strip_half_width']},
  'new_left':{'first':-M,'last':-28659,'nodes':M-28658},'historical_recoveries':recs,'total_prospective_nodes':nodes,
  'prospective_error_components':future_strings,'prospective_analytic_radius':st(analytic),
  'retained_finite_radius':st(finite.rad()),'future_weighted_component_radius_target':'each<=1e-300; at least1536bits',
  'prospective_complete_radius_before_new_serialization':st(prospective),
  'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
  'both_original_fixed_T0_equations_literal_N_preserved':True,'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('current_children','prospective_error_components')},indent=2))
if __name__=='__main__':main()
