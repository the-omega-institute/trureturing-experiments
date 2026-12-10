"""Measure the next odd-stage branch and minimal retained-budget left extension.

Python>=3.12, python-flint0.8.0. Infinite suppliers remain conditional;
future signed nodes and physical signs are not acquired.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def b(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and
    phy['program_sha256']==sha(HERE/'native_child.py') and
    phy['source_sha256']==sha(HERE/'refined_source.json'),'current_producer_identity')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green)
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2825,-1),'actual_next_odd_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(1,19):
  qn=n*q+qp;x=r-Q(1,q*qn);h=b(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1,'full_child_denominator_and_domain')
  F=Fa+Y*b(x-yc)+arb(0,(h*(arb(31)/2-h.log())).upper())
  children[str(n)]={'F':ob(F),'midpoint':st(F.mid()),'radius':st(F.rad()),'sign':1 if F>0 else -1 if F<0 else 0}
 ck(children['3']['sign']==children['4']['sign']==0,'unresolved_target_and_neighbor')
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);a=b(Q(int(inp['a_num']),int(inp['a_den'])))
 disc=load('r609_plan_discrepancy',ROOT/'r563/denominator_discrepancy.py')
 bk=disc.budget(Q(A,S),2**464);mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-arb(M)/90).exp()
  return mu*t/2+b(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*b(bk['C3'])*t**3/18
 ck(left(28838).overlaps(er['left']),'current_left_debit_reproduced')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 historical=sum((v.upper() for k,v in er.items() if k.startswith('omitted_') and k!='omitted_increment'),arb(0))
 samples={str(n):{'left':st(left(28838+n)),'complete_radius_before_serialization':st(retained+left(28838+n)+arb('1e-300'))}
          for n in (50,100,107,108,150,200)}
 M=28838;threshold=arb('3e-278');extra=arb('1e-300')
 while not retained+left(M)+extra<threshold:M+=1
 ck(retained+left(M-1)+extra>threshold,'first_strict_complete_radius_threshold')
 future=dict(src['error_components']);future['left']=st(left(M))
 for k,v in src['error_components'].items():
  if k!='left':ck(future[k]==v,'every_untargeted_debit_retained_verbatim')
 analytic=sum((arb(v).upper() for v in future.values()),arb(0))
 complete=finite.rad()+analytic+extra
 ck(len(future)==13 and set(future)==set(er),'all_thirteen_future_debits')
 ck(complete<threshold,'serialized_debit_complete_threshold')
 ck((M,M-28838)==(28946,108),'measured_minimal_108_nodes')
 out={'scope':'conditional left-only forecast at unchanged odd stage; no future source or sign',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),'physical_sha256':sha(HERE/'native_child.json'),
  'current_stage':2825,'current_children':children,'target_child':3,
  'left_only':{'remaining_absolute_left_bound':st(er['left']),'retained_nonleft_finite_floor':st(retained),'historical_cutoff_floor':st(historical),'samples':samples},
  'future_grid':{'K_bits':464,'B_bits':480,'left':M,'right':584,'h':'1/90','strip_half_width':src['strip_half_width']},
  'new_left':{'first':-M,'last':-28839,'nodes':M-28838},'historical_recoveries':[],
  'total_prospective_nodes':M-28838,'threshold':st(threshold),
  'prospective_error_components':future,'prospective_analytic_radius':st(analytic),
  'retained_finite_radius':st(finite.rad()),'future_weighted_component_radius_target':'one component<=1e-300; at least1536bits',
  'prospective_complete_radius_before_new_serialization':st(complete),
  'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
  'both_original_fixed_T0_equations_literal_N_preserved':True,'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('current_children','prospective_error_components')},indent=2))

if __name__=='__main__':main()
