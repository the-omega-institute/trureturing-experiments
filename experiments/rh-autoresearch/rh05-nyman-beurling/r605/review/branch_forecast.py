"""Independent current-child and future-budget audit, without future nodes.

All infinite suppliers stay conditional; directed finite arithmetic is not Lean.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=160):return v.str(n,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'current_independent_source_identity')
 ck(not src['owner_r605_read'] and not phy['owner_r605_read'],'owner_r605_not_read')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c=phy['centers'][-1]
 ck((c['stage'],c['epsilon'])==(2815,-1),'current_actual_odd_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);children={}
 for n in range(18,28):
  qc=n*q+qp;x=r-Q(1,q*qc);h=b(abs(x-yc));debit=h*(14-h.log()+arb(3)/2)
  ck(x.denominator==qc and abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1,'actual_full_denominator_domain')
  F=Fa+Y*b(x-yc)+arb(0,debit.upper());sg=1 if F>0 else -1 if F<0 else 0
  children[str(n)]={'F':ob(F),'sign':sg,'q':str(qc),'denominator_bits':qc.bit_length(),
                    'current_midpoint_magnitude':st(abs(F.mid())),'complete_radius':st(F.rad())}
 ctx.prec=2048
 A,S=int(inp['A']),int(inp['S']);aq=Q(int(inp['a_num']),int(inp['a_den']));aa=b(aq);mu=arb(1)/(6*arb(S)**2)
 base=load('r605_independent_forecast_discrepancy',ROOT/'r590/review/independent_checks.py')
 @cache
 def budget(bits):return base.discrepancy(A,S,2**bits)
 def left(M,kbits):
  C2,C3=budget(kbits);t=(-arb(M)/90).exp()
  return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def frequency(kbits,bbits):
  C2,C3=budget(bbits);G2,G3=base.discrepancy(A,S,S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def tail(J,obits,nbits):
  C2,C3=budget(nbits);n0=arb(2**obits+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_decreasing_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 def right(J):
  t=(arb(J)/90).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 ck(left(27858,448).overlaps(er['left']) and frequency(448,464).overlaps(er['source']),'current_left_frequency_reproduced')
 ck(right(580).overlaps(er['right']),'current_right_reproduced')
 retained=finite.rad()+sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 left100=left(27958,448);current=sum((v.upper() for v in er.values()),arb(0))+finite.rad()
 ratio=retained/current
 ck(retained>arb('1.3e-268') and ratio>arb('.48'),'retained_left_only_floor_measured')
 rightend=580
 while not right(rightend)<arb('1e-274'):rightend+=1
 ck(right(rightend-1)>arb('1e-274'),'minimal_future_right_endpoint')
 future=dict(er);future['left']=left(28258,456);future['source']=frequency(456,472);future['right']=right(rightend)
 newend=-27858
 while not arb(2**448+1)*(arb(newend)/90).exp()>3:newend+=1
 while not tail(newend,448,456)<arb('1e-273'):newend+=1
 ck(tail(newend-1,448,456)>arb('1e-273'),'minimal_future_new_cutoff_endpoint')
 future['omitted_r606_cutoff_increment']=tail(newend,448,456)
 basic=sum((v.upper() for v in future.values()),arb(0))
 historical=sum((v.upper() for k,v in er.items() if k.startswith('omitted_r') or k=='omitted_new_cutoff_increment'),arb(0))
 rec=[]
 specs=[('omitted_r588_cutoff_increment',400,408,-24556),('omitted_new_cutoff_increment',408,416,-25068),
        ('omitted_r593_cutoff_increment',416,424,-25583),('omitted_r596_cutoff_increment',424,432,-26102),
        ('omitted_r602_cutoff_increment',432,440,-26626),('omitted_r605_cutoff_increment',440,448,-27170)]
 for key,obits,nbits,previous in specs:
  ck(tail(previous,obits,nbits).overlaps(er[key]),'historical_tail_reproduced')
  end=previous
  while not tail(end,obits,nbits)<arb('1e-273'):end+=1
  ck(tail(end-1,obits,nbits)>arb('1e-273'),'minimal_future_historical_endpoint')
  future[key]=tail(end,obits,nbits)
  rec.append({'debit':key,'old_bits':obits,'new_bits':nbits,'first':previous+1,'last':end,'nodes':end-previous,'tail':st(future[key])})
 full=sum((v.upper() for v in future.values()),arb(0))
 # Measure the existing finite floor. The two affected differences live on
 # the same 505 nodes: (g400-g367)+(g367-g368)=g400-g368.
 old573=read(ROOT/'r573/incremental_source.json');old586=read(ROOT/'r586/precise_grid.json')
 ck(old573['program_sha256']==sha(ROOT/'r573/incremental_source.py') and
    old586['program_sha256']==sha(ROOT/'r586/precise_grid.py'),'finite_floor_producer_identities')
 ck((old573['K_bits'],old573['split'],old586['K_bits'],old586['retained_K_bits'],old586['left'],old586['new_difference_nodes'])==
    (400,-22300,367,368,22804,505),'same_finite_overlap_parameters')
 floor={'R573_overlap_difference_weighted_radius':st((arb(old573['parts']['overlap_difference'])/90).rad()),
        'R586_precise_grid_radius':st(arb(old586['finite_grid_enclosure']).rad()),
        'retained_K368_reference_radius':st(arb(old586['retained_finite']).rad()),
        'reverse_conversion_bound_still_retained':old586['omitted_grid_difference_radius'],
        'replacement_combined_difference':{'old_bits':368,'new_bits':400,'first':-22804,'last':-22300,'nodes':505,
             'identity':'(g400-g367)+(g367-g368)=g400-g368 at each identical phase and grid node'},
        'proposed_acquisition_plus_precision_repair_nodes':635+505,'future_nodes_acquired':False,
        'old_analytic_omitted_increment_must_still_be_retained':True}
 out={'scope':'independent conditional current children and future-budget forecast; no future nodes',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),
      'finite_floor_decomposition':floor,'stage2815_children':children,'left100_current_K448':{'left':st(left100),'retained_finite_analytic_floor':st(retained),
          'prospective_radius_without_new_arithmetic_or_serialization':st(retained+left100),'retained_share_of_current_raw':st(ratio)},
      'future_K456_B472':{'new_left':{'first':-28258,'last':-27859,'nodes':400,'tail':st(future['left'])},
         'new_cutoff':{'first':-27858,'last':newend,'nodes':newend+27859,'tail':st(future['omitted_r606_cutoff_increment'])},
         'new_right':{'first':581,'last':rightend,'nodes':rightend-580,'tail':st(future['right'])},
         'source':st(future['source']),'basic_analytic_radius':st(basic),'historical_share_of_basic_analytic':st(historical/basic),
         'retained_finite_radius':st(finite.rad()),'historical_recoveries':rec,'combined_analytic_radius':st(full),
         'prospective_complete_radius_before_new_arithmetic_and_serialization':st(full+finite.rad()),
         'total_nodes':400+newend+27859+rightend-580+sum(v['nodes'] for v in rec)},
      'owner_r605_read':False,'future_nodes_acquired':False,'future_sign_claimed':False,
      'both_original_equations_fixed_T0_literal_N_preserved':True,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
      'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'branch_forecast.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k!='stage2815_children'},indent=2))
 print(json.dumps({'children':{k:{kk:vv for kk,vv in v.items() if kk!='q'} for k,v in children.items()}},indent=2))
if __name__=='__main__':main()
