"""Independent scalar acquisition of a complete same-source mixed-cutoff grid.

Python >=3.12/python-flint0.8.0. Infinite suppliers remain conditional.
No current-round owner source code or numerical output is read.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib,importlib.util,json,sys,time
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=700):return v.str(n,more=True)
def ob(v):return [st(v.lower(),150),st(v.upper(),150)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def exact(v):return Q(str(v.fmpq()))
HISTORY=[('omitted_r588_cutoff_increment',400,408,-24542,-24533),('omitted_new_cutoff_increment',408,416,-25052,-25043),('omitted_r593_cutoff_increment',416,424,-25564,-25553),('omitted_r596_cutoff_increment',424,432,-26078,-26065),('omitted_r602_cutoff_increment',432,440,-26596,-26580),('omitted_r605_cutoff_increment',440,448,-27118,-27098),('omitted_r606_cutoff_increment',448,456,-27649,-27622),('omitted_r608_cutoff_increment',456,464,-28201,-28155)]
STAGES=[('new_left',None,472,-29054,-28947),('new_cutoff',464,472,-28946,-28714)]
def main():
 ctx.prec=2304;start=time.perf_counter();inp=read(ROOT/'r519/input.json');old=read(ROOT/'r610/review/independent_source.json');plan=read(ROOT/'r610/review/cutoff_plan.json')
 ck(old['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
 ck(old['program_sha256']==sha(ROOT/'r610/review/independent_acquisition.py'),'old_producer_identity')
 ck(plan['program_sha256']==sha(ROOT/'r610/review/cutoff_plan.py') and plan['source_sha256']==sha(ROOT/'r610/review/independent_source.json'),'prescribed_plan_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(464,480,28946,584,'1/90'),'previous_grid_parameters')
 ck(plan['total_prospective_nodes']==sum(last-first+1 for _,_,_,first,last in STAGES)==341,'prescribed_node_count')
 A,S=int(inp['A']),int(inp['S']);aq=Q(int(inp['a_num']),int(inp['a_den']));aa=b(aq);yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
 scalar=load('r611_independent_scalar',ROOT/'r501/review/scalar_flatten.py');scalar.levels=cache(scalar.levels)
 disc=load('r611_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 rows=[];parts={};h=arb(1)/90
 for name,oldbits,newbits,first,last in STAGES:
  total=arb(0)
  for j in range(first,last+1):
   t=(arb(j)/90).exp()
   def sample(bits):return scalar.scalar(A,S,2**bits+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
   v=sample(newbits)
   if oldbits is not None:v-=sample(oldbits)
   v*=t**3/2
   ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_scalar_node_radius')
   row={'stage':name,'j':j,'value':st(v)};ck(arb(row['value']).contains(v),'outward_node_serialization')
   rows.append(row);total+=v
  parts[name]=st(total);ck((h*arb(parts[name])).rad()<arb('1e-300'),'weighted_component_radius')
  (HERE/'partial.json').write_text(json.dumps({'program_sha256':sha(Path(__file__)),'rows':rows,'parts':parts},indent=2)+'\n')
  print(json.dumps({'completed_stage':name,'nodes':last-first+1,'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==len({(v['stage'],v['j']) for v in rows})==341,'every_prescribed_node_once')
 correction=h*sum((arb(v) for v in parts.values()),arb(0));finite=arb(old['finite_grid'])+correction
 @cache
 def budget(bits):return disc.discrepancy(A,S,2**bits)
 mu=arb(1)/(6*arb(S)**2)
 def left(M,bits):
  C2,C3=budget(bits);t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def frequency(kbits,bbits):
  C2,C3=budget(bbits);G2,G3=disc.discrepancy(A,S,S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def right(J):
  t=(arb(J)/90).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 def omission(J,oldbits,newbits):
  C2,C3=budget(newbits);n0=arb(2**oldbits+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_monotone_terminal_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 previous={k:arb(v) for k,v in old['error_components'].items()}
 ck(left(28946,464).overlaps(previous['left']) and frequency(464,480).overlaps(previous['source']) and right(584).overlaps(previous['right']),'old_main_debits_reproduced')
 d=3*arb.pi()/8;boundary=(arb(5)/6)/d.cos()**3
 ck(boundary<24 and 0<d<arb.pi()/2,'wider_strip_boundary')
 discretization=24/((2*arb.pi()*d/h).exp()-1)
 ck(discretization.overlaps(previous['discretization']),'wider_strip_debit_reproduced')
 t=(-arb(22300)/90).exp();n0=arb(2**367+1)
 original=arb(5)/48*(-n0*t).exp()/(-(-t).expm1())*(t*t+2*t/n0+2/n0**2)
 ck(previous['omitted_increment'].contains(original),'original_forward_omission_reproduced')
 ck(arb(old['reverse_conversion_explicit_radius']).contains(original),'separate_reverse_omission_retained')
 errs={'left':st(left(29054,472),180),'source':st(frequency(472,488),180),'right':st(right(584),180),
 'discretization':old['error_components']['discretization'],'omitted_increment':old['error_components']['omitted_increment']}
 for key,obits,nbits,j0,j1 in HISTORY:
  ck(omission(j1,obits,nbits).overlaps(previous[key]),'old_historical_debit_reproduced')
  value=omission(j1,obits,nbits);ck(value<arb('1e-281')<omission(j1-1,obits,nbits),'minimal_historical_endpoint')
  errs[key]=old['error_components'][key]
 errs['omitted_r611_cutoff_increment']=st(omission(-28714,464,472),180)
 ck(omission(-28714,464,472)<arb('1e-281')<omission(-28715,464,472),'minimal_new_cutoff_endpoint')
 fixed=arb(old['finite_grid']).rad()+sum((arb(v).upper() for k,v in errs.items() if k!='left'),arb(0))
 ck(fixed+left(29054,472)+2*arb('1e-300')<arb('5e-280')<fixed+left(29053,472)+2*arb('1e-300'),'minimal_new_complete_radius_endpoint')
 ck(len(errs)==14 and set(errs)==set(plan['prospective_error_components']),'complete_fourteen_debit_keyset')
 for key,v in errs.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][key])),'post_computation_forecast_comparison')
 radius=sum((arb(v).upper() for v in errs.values()),arb(0));complete=finite+arb(0,radius.upper())
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 ck(finite.rad()>=arb(old['reverse_conversion_explicit_radius']),'embedded_reverse_omission_not_removed')
 out={'scope':'independent conditional 341-node scalar acquisition; no Lean evidence','program_sha256':sha(Path(__file__)),
 'input_sha256':sha(ROOT/'r519/input.json'),'old_source_sha256':sha(ROOT/'r610/review/independent_source.json'),
 'scalar_program_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'discrepancy_program_sha256':sha(ROOT/'r590/review/independent_checks.py'),
 'bits':2304,'h':'1/90','K_bits':472,'B_bits':488,'left':29054,'right':584,'strip_half_width':'3*pi/8',
 'rows':rows,'parts':parts,'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
 'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),'error_components':errs,'analytic_radius':st(radius,180),
 'complete_source':st(complete),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
 'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],'owner_r611_read':False,
 'all_missing_right_cutoff_differences_charged':True,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite) and arb(out['complete_source']).contains(complete),'outward_final_source_serialization')
 out['source_assertions']=dict(COUNT);out['source_total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n')
 (HERE/'partial.json').unlink(missing_ok=True)
 print(json.dumps({k:out[k] for k in ('correction','raw_finite_radius','analytic_radius','source_total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
