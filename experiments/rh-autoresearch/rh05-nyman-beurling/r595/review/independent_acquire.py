"""Independent scalar acquisition of the unchanged-source left block.

Directed finite arithmetic, conditional on the retained analytic suppliers;
not a Lean proof or reconstruction of every historical node.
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
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r594/refined_source.json')
 scalar=load('r595_independent_scalar',ROOT/'r501/review/scalar_flatten.py')
 flat=load('r595_independent_flat',ROOT/'r501/flattened_laplace.py')
 discrepancy=load('r595_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
 ck(old['program_sha256']==sha(ROOT/'r594/refine_source.py'),'previous_program_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26300,580,'1/90'),'unchanged_source_parameters')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 rows=[];checks=[];total=arb(0);ev=flat.Evaluator(2**424+1,A,S)
 for j in range(-26400,-26300):
  t=(arb(j)/90).exp()
  v=t**3*scalar.scalar(A,S,2**424+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())/2
  ck(v.is_finite(),'each_node_finite');ck(v.rad()<arb('1e-280'),'each_node_arithmetic_radius')
  row={'j':j,'value':st(v)};ck(arb(row['value']).contains(v),'each_node_serialization_contains_raw')
  rows.append(row);total+=v
  if j in (-26400,-26375,-26350,-26325,-26301):
   alt=t**3*flat.extract(ev.flattened(t),a)/2
   ck(alt.overlaps(v),'selected_flattened_scalar_overlap')
   checks.append({'j':j,'flattened':st(alt)})
  if len(rows)%25==0:print(json.dumps({'nodes':len(rows),'last_index':j,'seconds':round(time.perf_counter()-start,3)}),flush=True)
 ck([r['j'] for r in rows]==list(range(-26400,-26300)),'exact_100_new_left_nodes')
 ck(not set(range(-26300,581))&set(r['j'] for r in rows),'disjoint_from_retained_grid')
 c2,c3=discrepancy.discrepancy(A,S,2**424);t=(-arb(26400)/90).exp();mu=arb(1)/(6*arb(S)**2)
 left=mu*t/2+ab(c2)*t**2/(2*arb(1).exp())+abs(a)*ab(c3)*t**3/18
 er={k:arb(v) for k,v in old['error_components'].items()};er['left']=left
 for k,v in old['error_components'].items():
  if k!='left':ck(er[k].contains(arb(v)),'every_nonleft_debit_retained')
 correction=total/90;finite=arb(old['finite_grid'])+correction
 analytic=sum((v.upper() for v in er.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(left<arb('1.522299e-254'),'prospective_left_budget_met')
 ck(analytic<arb('4.344575e-254'),'prospective_total_budget_met')
 ck(finite.rad()<arb('1e-255'),'inherited_finite_arithmetic_subordinate')
 out={'scope':'independent 100 left nodes; conditional suppliers; no Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r594/refined_source.json'),'bits':1536,
  'K_bits':424,'B_bits':440,'left':26400,'right':580,'h':'1/90','nodes':rows,'flattened_checks':checks,
  'node_counts':{'new_left':100},'correction':st(correction),'finite_grid':st(finite),
  'error_components':{k:v.str(160,more=True) for k,v in er.items()},'analytic_radius':analytic.str(160,more=True),
  'complete_source':st(complete),'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
  'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
  'independent_discrepancy_sha256':sha(ROOT/'r590/review/independent_checks.py'),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
 ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_raw')
 out['counts']=dict(COUNTS);out['total_assertions']=sum(COUNTS.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_acquisition.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','analytic_radius','error_components','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
