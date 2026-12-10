"""Measure the current certificate floor and a component-wise next repair.

No future source node or future child sign is evaluated. All analytic and
physical suppliers remain conditional. Python >=3.12, python-flint 0.8.0.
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
def ck(x,k):assert x,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=160):return x.str(n,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def ball(x):return arb(x[0]).union(arb(x[1]))
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
 review=read(HERE/'review/next_child_audit.json');forecast=read(HERE/'review/forecast_audit.json')
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and
    phy['program_sha256']==sha(HERE/'native_child.py') and phy['source_sha256']==sha(HERE/'refined_source.json'),
    'current_source_consumer_identity')
 for name,data in [('next_child_audit',review),('forecast_audit',forecast)]:
  ck(data['program_sha256']==sha(HERE/f'review/{name}.py'),'independent_audit_producer_identity')
  ck(not data['owner_r603_read'],'independent_audit_blind')
 ck(phy['new_common_cf_length']==2810 and phy['unresolved_next_digit_range']==[3,4],
    'unchanged_next_original_pair_branch')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 er={k:arb(v) for k,v in src['error_components'].items()};analytic=sum((v.upper() for v in er.values()),arb(0))
 finite=arb(src['finite_grid']);source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
 anchor=smoothmid+arb(0,(1/(2*scale)).upper())-source+arb(0,green)
 center=phy['centers'][-1];r=Q(*map(int,center['r']));q,qp=int(center['q']),int(center['qprev'])
 ck(center['stage']==2810 and center['epsilon']==1,'actual_new_even_stage')
 historical={k:v for k,v in er.items() if k.startswith('omitted_') and k!='omitted_r602_cutoff_increment'}
 children={}
 for n in (3,4,5):
  qn=n*q+qp;x=r+Q(1,q*qn);h=ab(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'actual_full_denominator_and_domain')
  physical=1/(2*scale)+green+h*(14-h.log()+arb(3)/2)
  F=anchor+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  nominal=smoothmid-finite.mid()+Y*ab(x-yc)
  retained=finite.rad()+sum((v.lower() for v in historical.values()),arb(0))
  removable=sum((v.upper() for k,v in er.items() if k not in historical),arb(0))+physical.upper()
  margin=retained.lower()-abs(nominal).upper()-removable.upper()
  sign=1 if F>0 else -1 if F<0 else 0
  ck(sign==review['children'][str(n)]['sign'] and F.overlaps(ball(review['children'][str(n)]['F'])),
     'independent_current_child_agreement')
  if n==4:ck(margin>arb('8.47e-264'),'retained_symmetric_box_blocks_left_frequency_only_sign')
  children[str(n)]={'F':ob(F),'sign':sign,'nominal':ob(nominal),'retained_floor':ob(retained),
                    'maximum_remaining_shift':ob(removable),'retained_box_margin':ob(margin)}
 p573=read(ROOT/'r573/incremental_source.json');p591=read(ROOT/'r591/refined_source.json')
 other=arb(read(ROOT/'r586/precise_grid.json')['finite_grid_enclosure'])
 other+=(arb(p573['parts']['overlap_difference'])+arb(p573['parts']['old_right']))/90
 other+=arb(src['repaired_r587_extension'])+arb(read(ROOT/'r602/refined_source.json')['repaired_r588_correction'])
 for n in (593,594,595,596,601,602):other+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
 for v in read(ROOT/'r597/refined_source.json')['replacement_corrections'].values():other+=arb(v)
 other+=arb(src['correction'])
 future_finite=other.rad()+4*arb('1e-300')
 ck(future_finite<arb('5.553e-271'),'prospective_retained_finite_radius')
 ctx.prec=2048
 d=load('r603_owner_forecast',ROOT/'r563/denominator_discrepancy.py')
 A,S=int(inp['A']),int(inp['S']);bk=d.budget(Q(A,S),2**440);a=ab(aq);n0=arb(2**432+1)
 mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-arb(M)/90).exp();return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 def tail(J):
  t=(arb(J)/90).exp();ck(n0*t>3,'finite_Abel_terminal_monotone_domain')
  return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(27300).overlaps(er['left']),'retained_left_reproduced')
 ck(tail(-26701).overlaps(er['omitted_r602_cutoff_increment']),'retained_cutoff_endpoint_reproduced')
 M=27300
 while not left(M)<arb('1e-264'):M+=1
 J=-26701
 while not tail(J)<arb('1e-267'):J+=1
 ck(left(M-1)>arb('1e-264') and tail(J-1)>arb('1e-267'),'both_recovery_endpoints_minimal')
 ck(M==27458 and J==-26654,'independent_recovery_endpoints_agree')
 future=dict(er);future['left']=left(M);future['omitted_r602_cutoff_increment']=tail(J)
 next_analytic=sum((v.upper() for v in future.values()),arb(0));combined=next_analytic+future_finite
 ck(combined<arb('7.849711e-264'),'prospective_complete_radius')
 ck(abs(next_analytic-arb(forecast['prospective_analytic_radius']))<arb('1e-400'),
    'separately_rounded_analytic_forecasts_agree')
 ck(abs(future_finite-arb(forecast['prospective_retained_finite_radius']))<arb('1e-277'),
    'separately_rounded_finite_forecasts_agree')
 out={'scope':'conditional method-floor and prospective same-source repair; no future node acquired',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
      'physical_sha256':sha(HERE/'native_child.json'),
      'independent_audit_sha256':{n:sha(HERE/f'review/{n}.json') for n in ('next_child_audit','forecast_audit')},
      'stage2810_children':children,'retained_historical_keys':list(historical),
      'R573_new_left_radius':st((arb(p573['parts']['new_left'])/90).rad()),
      'R591_correction_radius':st(arb(p591['correction']).rad()),
      'prospective_repairs':[{'K_bits':400,'first':-24600,'last':-22805,'nodes':1796},
          {'old_bits':400,'new_bits':408,'first':-24659,'last':-24626,'nodes':34}],
      'new_left':{'K_bits':440,'first':-M,'last':-27301,'nodes':M-27300,'tail':st(left(M))},
      'new_cutoff_recovery':{'old_bits':432,'new_bits':440,'first':-26700,'last':J,'nodes':J+26701,'tail':st(tail(J))},
      'future_component_radius_targets':'each <=1e-300; precision at least 1536 bits',
      'prospective_total_nodes':1830+M-27300+J+26701,
      'prospective_retained_finite_radius':st(future_finite),
      'prospective_analytic_radius':st(next_analytic),
      'prospective_complete_radius_before_new_arithmetic_and_serialization':st(combined),
      'K_bits':440,'B_bits':456,'h':'1/90','right':580,'strip_half_width':'3*pi/8',
      'both_original_fixed_T0_equations_literal_N_preserved':True,'future_node_evaluated':False,
      'future_child_sign_claimed':False,'actual_error_endpoint_realizability_claimed':False,
      'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('stage2810_children','independent_audit_sha256')},indent=2))

if __name__=='__main__':main()
