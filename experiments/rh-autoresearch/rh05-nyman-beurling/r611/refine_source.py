"""Prescribed K472/B488 finite-source acquisition with all fourteen debits.

Python>=3.12 and python-flint0.8.0. Actual autocorrelation realization is
unverified; directed finite-source arithmetic is not physical or Lean evidence.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=650):return v.str(n,more=True)
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
STAGES=[('new_left',None,472,-29054,-28947),('new_cutoff',464,472,-28946,-28714)]

def main():
 ctx.prec=2048;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r610/refined_source.json');plan=read(ROOT/'r610/next_plan.json')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input')
 ck(old['program_sha256']==sha(ROOT/'r610/refine_source.py'),'old_producer_identity')
 ck(plan['program_sha256']==sha(ROOT/'r610/next_plan.py') and plan['source_sha256']==sha(ROOT/'r610/refined_source.json'),'forecast_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(464,480,28946,584,'1/90'),'prior_grid')
 ck(plan['future_grid']=={'K_bits':472,'B_bits':488,'left':29054,'right':584,'h':'1/90','strip_half_width':'3*pi/8'},'future_grid')
 ck([(plan[k]['first'],plan[k]['last'],plan[k]['nodes']) for k in ('new_left','new_cutoff')]==[(s[3],s[4],s[4]-s[3]+1) for s in STAGES] and plan['total_prospective_nodes']==341 and plan['historical_recoveries']==[] and plan['new_right_nodes']==0,'complete_partition')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'moving_coefficient')
 flat=load('r611_flat',ROOT/'r501/flattened_laplace.py');disc=load('r611_disc',ROOT/'r563/denominator_discrepancy.py')
 ev={b:flat.Evaluator(2**b+1,A,S) for b in (464,472)};parts={};rows=[];counts={}
 for name,ob,nb,first,last in STAGES:
  total=arb(0)
  for j in range(first,last+1):
   t=(j*h).exp();v=flat.extract(ev[nb].flattened(t),a)
   if ob is not None:v-=flat.extract(ev[ob].flattened(t),a)
   v*=t**3/2
   ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_node_radius')
   row={'stage':name,'j':j,'value':st(v)};ck(arb(row['value']).contains(v),'outward_node')
   total+=v;rows.append(row)
  parts[name]=st(total);counts[name]=last-first+1
  ck((h*arb(parts[name])).rad()<arb('1e-300'),'weighted_component_radius')
  print(json.dumps({'stage':name,'nodes':counts[name],'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==341 and len({(r['stage'],r['j']) for r in rows})==341,'every_node_once')
 correction=h*sum((arb(v) for v in parts.values()),arb(0));finite=arb(old['finite_grid'])+correction
 @cache
 def budget(bits):return disc.budget(Q(A,S),2**bits)
 mu=arb(1)/(6*arb(S)**2)
 def left(M,bits):
  d=budget(bits);t=(-M*h).exp();return mu*t/2+ab(d['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(d['C3'])*t**3/18
 def frequency(k,b):
  d=budget(b);g=disc.budget(Q(A,S),S-1);K=arb(2**k);B=arb(2**b)
  return mu/K+ab(d['C2'])/(K+1)**2+ab(g['C2'])/(B+1)**2+abs(a)/3*(ab(d['C3'])/(K+1)**3+ab(g['C3'])/(B+1)**3)
 def tail(J):
  d=budget(472);n0=arb(2**464+1);t=(J*h).exp();ck(n0*t>3,'monotone_Abel_domain')
  return (ab(d['C2'])+abs(a)*ab(d['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28946,464).overlaps(arb(old['error_components']['left'])) and frequency(464,480).overlaps(arb(old['error_components']['source'])),'prior_main_debits_reproduced')
 errors=dict(old['error_components']);errors.update(left=st(left(29054,472),180),source=st(frequency(472,488),180),omitted_r611_cutoff_increment=st(tail(-28714),180))
 ck(tail(-28714)<arb('1e-281')<tail(-28715),'strict_tail_endpoint')
 ck(len(errors)==14,'complete_fourteen_debits')
 for k,v in old['error_components'].items():
  if k not in ('left','source'):ck(errors[k]==v,'unchanged_debit_string')
 for k,v in errors.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'forecast_component')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('4.939583e-280') and finite.rad()+analytic<arb('5e-280'),'complete_forecast')
 ck(arb(old['complete_source']).contains(complete),'nested_complete_source')
 out={'scope':'finite Bernoulli source only; physical realization unverified; not Lean','program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),'old_source_sha256':sha(ROOT/'r610/refined_source.json'),'prescribed_plan_sha256':sha(ROOT/'r610/next_plan.json'),'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),'bits':2048,'K_bits':472,'B_bits':488,'left':29054,'right':584,'h':'1/90','strip_half_width':'3*pi/8','node_counts':counts,'selected_nodes':rows,'parts':parts,'weighted_component_radii':{k:st((h*arb(v)).rad(),180) for k,v in parts.items()},'retained_component_radii':{**old['retained_component_radii'],'R610_correction':old['new_correction_radius']},'correction':st(correction),'new_correction_radius':st(correction.rad(),180),'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),'targeted_debit_keys':['left','source'],'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),'raw_complete_radius':st(complete.rad(),180),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],'mixed_new_right_K_bits':old['mixed_new_right_K_bits'],'all_missing_right_cutoff_differences_charged':True,'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite) and arb(out['complete_source']).contains(complete),'outward_complete_serialization')
 out['serialized_finite_radius']=st(arb(out['finite_grid']).rad(),180);out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
 ck(arb(out['serialized_complete_radius'])<arb('5e-280'),'serialized_forecast')
 out.update(assertions=dict(COUNT),total_assertions=sum(COUNT.values()),seconds=time.perf_counter()-start)
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','raw_finite_radius','analytic_radius','serialized_complete_radius','total_assertions','seconds')},indent=2))
if __name__=='__main__':main()
