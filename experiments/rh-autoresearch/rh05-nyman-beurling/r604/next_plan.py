"""Measure the surviving joint branch and forecast one complete acquisition.

Python >=3.12, python-flint 0.8.0. Forecasts acquire no future source node
and predict no future child sign. Analytic/physical suppliers are conditional.
"""
from collections import Counter
from fractions import Fraction as Q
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
def st(v):return v.str(160,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def ball(v):return arb(v[0]).union(arb(v[1]))
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
 rev=read(HERE/'review/next_child_audit.json');fc=read(HERE/'review/forecast_audit.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and
    phy['program_sha256']==sha(HERE/'native_child.py') and phy['source_sha256']==sha(HERE/'refined_source.json'),
    'source_consumer_identity')
 ck(rev['program_sha256']==sha(HERE/'review/next_child_audit.py') and not rev['owner_r604_read'],'independent_child_audit')
 ck(fc['program_sha256']==sha(HERE/'review/forecast_audit.py'),'independent_forecast_identity')
 ck(phy['new_common_cf_length']==2811 and phy['unresolved_next_digit_range']==[12,40],'current_surviving_branch')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json');aq=Q(int(inp['a_num']),int(inp['a_den']))
 yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 analytic=sum((v.upper() for v in er.values()),arb(0))
 source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
 Fa=smooth-source+arb(0,green);c=phy['centers'][-1]
 ck(c['stage']==2811 and c['epsilon']==-1,'actual_odd_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(12,42):
  qn=n*q+qp;x=r-Q(1,q*qn);h=ab(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'full_child_denominator_domain')
  F=Fa+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  sign=1 if F>0 else -1 if F<0 else 0
  ck(sign==rev['children'][str(n)]['sign'] and F.overlaps(ball(rev['children'][str(n)]['F'])),'independent_current_height')
  children[str(n)]={'F':ob(F),'sign':sign,'denominator_bits':qn.bit_length()}
 ck(children['12']['sign']==-1 and children['41']['sign']==1,'outer_children_certified')
 ctx.prec=2048
 disc=load('r604_forecast',ROOT/'r563/denominator_discrepancy.py')
 A,S=int(inp['A']),int(inp['S']);phase=Q(A,S);a=ab(aq);mu=arb(1)/(6*arb(S)**2)
 def budget(bits):return disc.budget(phase,2**bits)
 def frequency(kbits,bbits):
  bk=budget(bbits);glob=disc.budget(phase,S-1);K=arb(2**kbits)
  return mu/K+ab(bk['C2'])/(K+1)**2+ab(glob['C2'])/(arb(2**bbits)+1)**2+abs(a)/3*(ab(bk['C3'])/(K+1)**3+ab(glob['C3'])/(arb(2**bbits)+1)**3)
 def left(M,kbits):
  bk=budget(kbits);t=(-arb(M)/90).exp()
  return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 def tail(j,kold,knew):
  bk=budget(knew);n0=arb(2**kold+1);t=(arb(j)/90).exp();ck(n0*t>3,'finite_Abel_terminal_monotone_domain')
  return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(27458,440).overlaps(er['left']) and frequency(440,456).overlaps(er['source']),'current_left_frequency_reproduced')
 future=dict(er);future['left']=left(27858,448);future['source']=frequency(448,464)
 J=-27458
 while not arb(2**440+1)*(arb(J)/90).exp()>3:J+=1
 while not tail(J,440,448)<arb('1e-270'):J+=1
 ck(tail(J-1,440,448)>arb('1e-270') and J==-27170,'minimal_new_K448_cutoff_endpoint')
 future['omitted_r605_cutoff_increment']=tail(J,440,448)
 basic=sum((v.upper() for v in future.values()),arb(0));historical=sum((v.upper() for k,v in er.items() if k.startswith('omitted_')),arb(0))
 base_nodes=400+J+27459
 recoveries=[]
 specs=[('omitted_r588_cutoff_increment',400,408,-24570),
        ('omitted_new_cutoff_increment',408,416,-25085),
        ('omitted_r593_cutoff_increment',416,424,-25604),
        ('omitted_r596_cutoff_increment',424,432,-26128),
        ('omitted_r602_cutoff_increment',432,440,-26654)]
 for key,oldbits,newbits,previous in specs:
  ck(tail(previous,oldbits,newbits).overlaps(er[key]),'retained_historical_endpoint_reproduced')
  end=previous
  while not tail(end,oldbits,newbits)<arb('1e-271'):end+=1
  ck(tail(end-1,oldbits,newbits)>arb('1e-271'),'minimal_historical_recovery_endpoint')
  future[key]=tail(end,oldbits,newbits)
  recoveries.append({'debit':key,'old_bits':oldbits,'new_bits':newbits,'first':previous+1,'last':end,
                     'nodes':end-previous,'tail':st(future[key])})
 full=sum((v.upper() for v in future.values()),arb(0));retained=finite.rad()+8*arb('1e-300')
 independent=fc['combined_historical_recovery']
 ck(abs(basic-arb(fc['prospective_analytic_radius']))<arb('1e-400'),'independent_basic_forecast')
 ck(abs(full-arb(independent['prospective_analytic_radius']))<arb('1e-400'),'independent_combined_forecast')
 ck(abs(retained-arb(independent['prospective_retained_finite_radius']))<arb('1e-290'),'independent_retained_finite_forecast')
 ck(independent['total_prospective_nodes']==base_nodes+sum(v['nodes'] for v in recoveries)==795,
    'independent_total_future_node_count')
 for owner,other in zip(recoveries,independent['historical_recoveries'],strict=True):
  ck((owner['first'],owner['last'],owner['nodes'])==(other['first'],other['last'],other['nodes']),
     'independent_historical_endpoint')
  ck(arb(owner['tail']).overlaps(arb(other['tail'])),'independent_historical_tail')
 out={'scope':'conditional current branch and prospective complete acquisition; no future source node acquired',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
      'physical_sha256':sha(HERE/'native_child.json'),
      'independent_child_sha256':sha(HERE/'review/next_child_audit.json'),
      'independent_forecast_sha256':sha(HERE/'review/forecast_audit.json'),
      'stage2811_children':children,'current_phase':c['root_tail_phase'],
      'current_finite_radius':st(finite.rad()),'current_analytic_components':src['error_components'],
      'frequency_left_only_forecast':{'nodes':base_nodes,'analytic_radius':st(basic),
          'retained_omission_share':st(historical/basic),'complete_radius':st(basic+retained)},
      'new_left':{'K_bits':448,'first':-27858,'last':-27459,'nodes':400,'tail':st(future['left'])},
      'new_cutoff':{'old_bits':440,'new_bits':448,'first':-27458,'last':J,'nodes':J+27459,
          'tail':st(future['omitted_r605_cutoff_increment'])},
      'historical_recoveries':recoveries,'future_frequency':st(future['source']),
      'prospective_total_nodes':base_nodes+sum(v['nodes'] for v in recoveries),
      'prospective_analytic_radius':st(full),'prospective_retained_finite_radius':st(retained),
      'prospective_complete_radius_before_new_arithmetic_and_serialization':st(full+retained),
      'future_weighted_component_radius_target':'each <=1e-300; at least1536bits',
      'prospective_error_components':{k:st(v) for k,v in future.items()},
      'K_bits':448,'B_bits':464,'h':'1/90','right':580,'strip_half_width':'3*pi/8',
      'both_original_fixed_T0_equations_literal_N_preserved':True,'future_nodes_acquired':False,
      'future_child_sign_claimed':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,
      'Lean_verification_claimed':False,'verified_metric_delta':0,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('stage2811_children','prospective_error_components',
     'current_analytic_components')},indent=2))

if __name__=='__main__':main()
