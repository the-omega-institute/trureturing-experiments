"""Full-denominator children, retained floors and a complete future budget.

Directed finite arithmetic, conditional analytic and physical suppliers.
No future nodes or heights are acquired; this is not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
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

def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json');inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and phy['program_sha256']==sha(HERE/'native_child.py') and
    phy['source_sha256']==sha(HERE/'refined_source.json'),'source_and_consumer_identity')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2820,1),'latest_actual_even_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,13):
  qn=n*q+qp;x=r+Q(1,q*qn);h=ab(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'literal_full_denominator_and_domain')
  F=Fa+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  children[str(n)]={'F':ob(F),'sign':1 if F>0 else -1 if F<0 else 0,
   'midpoint_magnitude':st(abs(F.mid())),'radius':st(F.rad()),'denominator_bits':qn.bit_length()}
 ck(any(x['sign']==0 for x in children.values()),'some_actual_children_unresolved')
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);mu=arb(1)/(6*arb(S)**2)
 disc=load('r607_plan_discrepancy',ROOT/'r563/denominator_discrepancy.py')
 @cache
 def budget(b):return disc.budget(Q(A,S),2**b)
 def left(M,b):
  bk=budget(b);t=(-arb(M)/90).exp()
  return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 def frequency(k,b):
  bk=budget(b);g=disc.budget(Q(A,S),S-1);K=arb(2**k);B=arb(2**b)
  return mu/K+ab(bk['C2'])/(K+1)**2+ab(g['C2'])/(B+1)**2+abs(a)/3*(ab(bk['C3'])/(K+1)**3+ab(g['C3'])/(B+1)**3)
 def right(J):
  t=(arb(J)/90).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 def tail(J,old,new):
  bk=budget(new);n0=arb(2**old+1);t=(arb(J)/90).exp();ck(n0*t>3,'finite_Abel_monotone_domain')
  return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28358,456).overlaps(er['left']) and frequency(456,472).overlaps(er['source']) and
    right(582).overlaps(er['right']),'all_current_main_debits_reproduced')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 remaining_left=left(28358,456)
 robust={}
 for n in ('3','4','5'):
  magnitude=arb(children[n]['midpoint_magnitude'])
  ck(children[n]['sign']==0 and magnitude+remaining_left<retained,
     'arbitrary_left_extension_cannot_certify_selected_height')
  robust[n]={'current_midpoint_abs':st(magnitude),
   'max_left_corrected_midpoint_abs':st(magnitude+remaining_left),
   'retained_floor_exceeds_max_left_corrected_midpoint':True}
 future=dict(er);future.update(left=left(28658,464),source=frequency(464,480))
 J=-28358
 while not arb(2**456+1)*(arb(J)/90).exp()>3:J+=1
 while not tail(J,456,464)<arb('1e-277'):J+=1
 ck(tail(J-1,456,464)>arb('1e-277'),'minimal_new_cutoff_endpoint')
 future['omitted_r608_cutoff_increment']=tail(J,456,464)
 R=582
 while not right(R)<arb('1e-278'):R+=1
 ck(right(R-1)>arb('1e-278'),'minimal_new_right_endpoint');future['right']=right(R)
 specs=[('omitted_r588_cutoff_increment',400,408,-24551),('omitted_new_cutoff_increment',408,416,-25063),
  ('omitted_r593_cutoff_increment',416,424,-25576),('omitted_r596_cutoff_increment',424,432,-26093),
  ('omitted_r602_cutoff_increment',432,440,-26614),('omitted_r605_cutoff_increment',440,448,-27144),
  ('omitted_r606_cutoff_increment',448,456,-27690)]
 rec=[]
 for k,old,new,previous in specs:
  ck(tail(previous,old,new).overlaps(er[k]),'old_historical_tail_reproduced')
  end=previous
  while not tail(end,old,new)<arb('1e-277'):end+=1
  ck(tail(end-1,old,new)>arb('1e-277'),'minimal_historical_endpoint')
  future[k]=tail(end,old,new)
  rec.append({'debit':k,'old_bits':old,'new_bits':new,'first':previous+1,'last':end,'nodes':end-previous,'tail':st(future[k])})
 nodes=300+J+28359+R-582+sum(v['nodes'] for v in rec)
 analytic=sum((v.upper() for v in future.values()),arb(0));prospective=analytic+finite.rad()+10*arb('1e-300')
 ck(len(future)==13 and nodes==592,'complete_thirteen_debit_592_node_forecast')
 ck(future['omitted_increment'] is er['omitted_increment'] and future['discretization'] is er['discretization'],'untargeted_analytic_obligations_preserved')
 ck(finite.rad()<arb('5e-282'),'retained_precision_floor_measured')
 out={'scope':'conditional actual child audit and full-budget future forecast; no future node or sign',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),'physical_sha256':sha(HERE/'native_child.json'),
  'stage2820_children':children,'left_only':{'current_left':28358,
   'remaining_absolute_left_bound':st(remaining_left),'retained_finite_analytic_floor':st(retained),
   'robust_no_sign_children':robust,'signed_future_correction_acquired':False,'future_sign_claimed':False},
  'future_grid':{'K_bits':464,'B_bits':480,'left':28658,'right':R,'h':'1/90','strip_half_width':src['strip_half_width']},
  'new_left':{'first':-28658,'last':-28359,'nodes':300},
  'new_cutoff':{'old_bits':456,'new_bits':464,'first':-28358,'last':J,'nodes':J+28359},
  'new_right':{'K_bits':456,'first':583,'last':R,'nodes':R-582},
  'historical_recoveries':rec,'total_prospective_nodes':nodes,
  'prospective_error_components':{k:st(v) for k,v in future.items()},'prospective_analytic_radius':st(analytic),
  'retained_finite_radius':st(finite.rad()),'retained_component_radii':src['retained_component_radii'],
  'prospective_complete_radius_before_new_serialization':st(prospective),
  'future_weighted_component_radius_target':'each <=1e-300; at least1536bits',
  'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,
  'root_existence_claimed':False,'both_original_fixed_T0_equations_literal_N_preserved':True,
  'Lean_verification_claimed':False,'verified_metric_delta':0,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('stage2820_children','retained_component_radii','prospective_error_components')},indent=2))
 print(json.dumps({'current_children':children},indent=2))
if __name__=='__main__':main()
