"""Audit current actual children and a complete future source acquisition.

Python >=3.12 and python-flint 0.8.0. No future nodes or signs are acquired.
Analytic-source and physical-realization suppliers remain conditional.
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
def ball(v):return arb(v[0]).union(arb(v[1]))
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
 audit=read(HERE/'review/branch_forecast.json');ind=audit['future_K456_B472']
 ck(src['program_sha256']==sha(HERE/'refine_source.py') and
    phy['program_sha256']==sha(HERE/'native_child.py') and phy['source_sha256']==sha(HERE/'refined_source.json'),'source_consumer_identity')
 ck(audit['program_sha256']==sha(HERE/'review/branch_forecast.py') and not audit['owner_r605_read'],'independent_forecast_producer')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 Fa=smooth-source+arb(0,green);c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2815,-1),'actual_latest_odd_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(18,28):
  qn=n*q+qp;x=r-Q(1,q*qn);h=ab(abs(x-yc))
  ck(x.denominator==qn and abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'full_actual_denominator_and_domain')
  F=Fa+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  sign=1 if F>0 else -1 if F<0 else 0
  rr=audit['stage2815_children'][str(n)]
  ck(sign==rr['sign'] and F.overlaps(ball(rr['F'])),'independent_current_height')
  children[str(n)]={'F':ob(F),'sign':sign,'denominator_bits':qn.bit_length()}
 ck(children['20']['sign']==-1 and children['25']['sign']==1 and
    all(children[str(n)]['sign']==0 for n in range(21,25)),'current_next_branch_boundary')
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);a=ab(aq);mu=arb(1)/(6*arb(S)**2)
 disc=load('r605_forecast',ROOT/'r563/denominator_discrepancy.py')
 @cache
 def budget(bits):return disc.budget(Q(A,S),2**bits)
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
 ck(left(27858,448).overlaps(er['left']) and frequency(448,464).overlaps(er['source']) and
    right(580).overlaps(er['right']),'all_current_main_debits_reproduced')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0));left100=left(27958,448)
 ck(retained.overlaps(arb(audit['left100_current_K448']['retained_finite_analytic_floor'])),'independent_left_only_floor')
 future=dict(er);future.update(left=left(28258,456),source=frequency(456,472))
 J=-27858
 while not arb(2**448+1)*(arb(J)/90).exp()>3:J+=1
 while not tail(J,448,456)<arb('1e-273'):J+=1
 ck(tail(J-1,448,456)>arb('1e-273') and J==-27690,'minimal_new_cutoff_endpoint')
 future['omitted_r606_cutoff_increment']=tail(J,448,456)
 R=580
 while not right(R)<arb('1e-274'):R+=1
 ck(right(R-1)>arb('1e-274') and R==582,'minimal_new_right_endpoint');future['right']=right(R)
 specs=[('omitted_r588_cutoff_increment',400,408,-24556),('omitted_new_cutoff_increment',408,416,-25068),
        ('omitted_r593_cutoff_increment',416,424,-25583),('omitted_r596_cutoff_increment',424,432,-26102),
        ('omitted_r602_cutoff_increment',432,440,-26626),('omitted_r605_cutoff_increment',440,448,-27170)]
 recover=[]
 for k,old,new,previous in specs:
  ck(tail(previous,old,new).overlaps(er[k]),'old_historical_tail_reproduced')
  end=previous
  while not tail(end,old,new)<arb('1e-273'):end+=1
  ck(tail(end-1,old,new)>arb('1e-273'),'minimal_historical_endpoint')
  future[k]=tail(end,old,new)
  recover.append({'debit':k,'old_bits':old,'new_bits':new,'first':previous+1,'last':end,'nodes':end-previous,'tail':st(future[k])})
 nodes=400+J+27859+R-580+sum(v['nodes'] for v in recover)
 analytic=sum((v.upper() for v in future.values()),arb(0))
 ck(nodes==ind['total_nodes']==635,'independent_future_node_count')
 ck(abs(analytic-arb(ind['combined_analytic_radius']))<arb('1e-400'),'independent_future_analytic_sum')
 for o,i in zip(recover,ind['historical_recoveries'],strict=True):
  ck((o['first'],o['last'],o['nodes'])==(i['first'],i['last'],i['nodes']) and
     arb(o['tail']).overlaps(arb(i['tail'])),'independent_historical_forecast')
 raw=read(ROOT/'r586/precise_grid.json');p573=read(ROOT/'r573/incremental_source.json')
 d={n:read(ROOT/f'r{n}/refined_source.json') for n in (593,594,595,596,597,601,602,603,604,605)}
 ck(raw['program_sha256']==sha(ROOT/'r586/precise_grid.py') and
    p573['program_sha256']==sha(ROOT/'r573/incremental_source.py'),'old_finite_producer_identities')
 ck((raw['K_bits'],raw['retained_K_bits'],raw['left'],raw['new_difference_nodes'],p573['K_bits'],p573['split'])==
    (367,368,22804,505,400,-22300),'common_505_node_telescoping_domain')
 for n,v in d.items():ck(v['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_component_producer')
 h=arb(1)/90
 parts={'K368_reference':arb(raw['retained_finite']),
        'R573_old_right':h*arb(p573['parts']['old_right']),
        'R573_new_left_replacement':arb(d[604]['repaired_r573_new_left']),
        'R587_extension_replacement':arb(d[603]['repaired_r587_extension']),
        'R591_difference_replacement':arb(d[604]['repaired_r591_correction']),
        'R588_difference_replacement':arb(d[602]['repaired_r588_correction']),
        'baseline_reverse_conversion_allowance':arb(0,arb(raw['omitted_grid_difference_radius']).upper())}
 for n in (593,594,595,596,601,602,603,604,605):parts[f'R{n}_correction']=arb(d[n]['correction'])
 for k,v in d[597]['replacement_corrections'].items():parts[f'R597_{k}']=arb(v)
 retained_repaired=sum(parts.values(),arb(0))+arb(0,arb('1e-300'))
 repaired_radius=retained_repaired.rad()+9*arb('1e-300')
 ck(repaired_radius<arb('5e-282'),'prospective_complete_repaired_finite_radius')
 ck(future['omitted_increment'] is er['omitted_increment'],'separate_original_analytic_omission_retained')
 out={'scope':'conditional actual child audit and future full-budget forecast; no future nodes or signs',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
      'physical_sha256':sha(HERE/'native_child.json'),'independent_forecast_sha256':sha(HERE/'review/branch_forecast.json'),
      'stage2815_children':children,'left_only':{'new_left':27958,'nodes':100,'tail':st(left100),
         'retained_floor':st(retained),'prospective_radius_before_new_arithmetic_serialization':st(retained+left100)},
      'future_grid':{'K_bits':456,'B_bits':472,'left':28258,'right':R,'h':'1/90','strip_half_width':'3*pi/8'},
      'new_left':{'first':-28258,'last':-27859,'nodes':400},
      'new_cutoff':{'old_bits':448,'new_bits':456,'first':-27858,'last':J,'nodes':J+27859},
      'new_right':{'K_bits':448,'first':581,'last':R,'nodes':R-580},
      'historical_recoveries':recover,'new_acquisition_nodes':nodes,
      'precision_repair':{'old_bits':368,'new_bits':400,'first':-22804,'last':-22300,'nodes':505,
          'identity':'(g400-g367)+(g367-g368)=g400-g368, at identical actual phase and grid index',
          'omit_radius_still_inside_finite':raw['omitted_grid_difference_radius'],
          'separate_analytic_omitted_increment_retained':src['error_components']['omitted_increment'],
          'retained_radius_components':{k:st(v.rad()) for k,v in parts.items()},
          'prospective_finite_radius_before_new_serialization':st(repaired_radius)},
      'total_prospective_nodes':nodes+505,'prospective_error_components':{k:st(v) for k,v in future.items()},
      'prospective_analytic_radius':st(analytic),
      'prospective_complete_radius_without_precision_repair':st(analytic+finite.rad()+9*arb('1e-300')),
      'prospective_complete_radius_with_precision_repair':st(analytic+repaired_radius),
      'future_weighted_component_radius_target':'each <=1e-300; at least1536bits',
      'future_nodes_acquired':False,'future_sign_claimed':False,'original_pair_exclusion_claimed':False,
      'root_existence_claimed':False,'both_original_fixed_T0_equations_literal_N_preserved':True,
      'Lean_verification_claimed':False,'verified_metric_delta':0,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_plan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('stage2815_children','precision_repair','prospective_error_components')},indent=2))

if __name__=='__main__':main()
