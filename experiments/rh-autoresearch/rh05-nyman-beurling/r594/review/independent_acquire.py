"""Independent same-phase recovery of two inherited cutoff omissions.

Arb finite arithmetic only; analytic and physical suppliers remain written
conditional assumptions, without Lean acceptance.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(480,more=True)
def main():
 ctx.prec=1536;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r593/refined_source.json')
 flat=load('r594_independent_flat',ROOT/'r501/flattened_laplace.py')
 scalar=load('r594_independent_scalar',ROOT/'r501/review/scalar_flatten.py')
 legacy=load('r594_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
 ck(old['program_sha256']==sha(ROOT/'r593/refine_source.py'),'previous_program_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26300,580,'1/90'),'unchanged_source_parameters')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 plans=[('omitted_r588_cutoff_increment',400,408,-24625,-24603),
        ('omitted_new_cutoff_increment',408,416,-25159,-25126)]
 rows=[];parts={};scalar_checks=[];er={k:arb(v) for k,v in old['error_components'].items()}
 for name,ob,nb,first,last in plans:
  evnew=flat.Evaluator(2**nb+1,A,S);evold=flat.Evaluator(2**ob+1,A,S);total=arb(0)
  for j in range(first,last+1):
   t=(arb(j)/90).exp();poly=flat.sub(evnew.flattened(t),evold.flattened(t))
   value=t**3*flat.extract(poly,a)/2
   ck(value.is_finite(),'each_node_finite');ck(value.rad()<arb('1e-280'),'each_node_arithmetic_radius')
   row={'stage':name,'j':j,'old_K_bits':ob,'new_K_bits':nb,'value':st(value)}
   ck(arb(row['value']).contains(value),'each_node_serialization_contains_raw');rows.append(row);total+=value
   if j in (first,(first+last)//2,last):
    def sc(K):return scalar.scalar(A,S,K+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
    alt=t**3*(sc(2**nb)-sc(2**ob))/2
    ck(alt.overlaps(value),'selected_scalar_flattened_overlap')
    scalar_checks.append({'stage':name,'j':j,'scalar':st(alt)})
  parts[name]=st(total)
  c2,c3=legacy.discrepancy(A,S,2**nb);n0=arb(2**ob+1);ts=(arb(last)/90).exp()
  ck(n0*ts>3,'Abel_log_grid_decreasing_and_terminal_retained')
  new=(ab(c2)+abs(a)*ab(c3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
  ck(0<new<er[name],'target_omission_strictly_reduced');ck(new<arb('1e-257'),'each_recovered_omission_below_target')
  er[name]=new
  print(json.dumps({'stage':name,'nodes':last-first+1,'last_index':last,'seconds':round(time.perf_counter()-start,3)}),flush=True)
 ck(len(rows)==57 and len({(r['stage'],r['j']) for r in rows})==57,'exact_57_distinct_differences')
 targets={p[0] for p in plans}
 for k,v in old['error_components'].items():
  if k not in targets:ck(er[k].contains(arb(v)),'every_nontarget_debit_preserved')
 correction=sum((arb(v) for v in parts.values()),arb(0))/90
 finite=arb(old['finite_grid'])+correction
 analytic=sum((v.upper() for v in er.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('1.687e-253'),'prospective_total_budget_confirmed')
 ck(finite.rad()<arb('1e-255'),'inherited_finite_arithmetic_subordinate')
 out={'scope':'independent 57 same-phase inherited-cutoff differences; conditional suppliers; no Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r593/refined_source.json'),'bits':1536,
  'K_bits':424,'B_bits':440,'left':26300,'right':580,'h':'1/90','nodes':rows,'parts':parts,'scalar_checks':scalar_checks,
  'node_counts':{p[0]:p[4]-p[3]+1 for p in plans},'correction':st(correction),'finite_grid':st(finite),
  'error_components':{k:v.str(160,more=True) for k,v in er.items()},'analytic_radius':analytic.str(160,more=True),
  'complete_source':st(complete),'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
  'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
  'independent_discrepancy_sha256':sha(ROOT/'r590/review/independent_checks.py'),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
 ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_raw')
 out['counts']=dict(COUNTS);out['total_assertions']=sum(COUNTS.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_acquisition.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','analytic_radius','error_components','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
