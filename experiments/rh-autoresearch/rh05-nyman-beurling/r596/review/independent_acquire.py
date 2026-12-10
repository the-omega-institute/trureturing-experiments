"""Independent scalar 600-node acquisition with preserved analytic debits.

Finite directed arithmetic only; analytic suppliers are conditional, not Lean.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[1]; COUNTS=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n): assert x,n;COUNTS[n]+=1
def ab(q): q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=480): return v.str(n,more=True)
def main():
 ctx.prec=1536;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r595/refined_source.json')
 sc=load('r596_review_scalar',ROOT/'r501/review/scalar_flatten.py')
 flat=load('r596_review_flattened',ROOT/'r501/flattened_laplace.py')
 discrepancy=load('r596_review_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
 ck(old['program_sha256']==sha(ROOT/'r595/refine_source.py'),'old_producer_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26400,580,'1/90'),'old_grid_parameters')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 ck(abs(a)<=1,'same_moving_coefficient')
 ko,kn,bn=2**424,2**432,2**448
 evnew=flat.Evaluator(kn+1,A,S);evold=flat.Evaluator(ko+1,A,S)
 stages=[('new_left',range(-26800,-26400)),('signed_cutoff_difference',range(-26400,-26200))]
 rows=[];parts={};checks=[]
 for name,indices in stages:
  total=arb(0)
  for j in indices:
   t=(arb(j)/90).exp()
   def at(k): return sc.scalar(A,S,k+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
   val=t**3*(at(kn)-(at(ko) if name=='signed_cutoff_difference' else 0))/2
   ck(val.is_finite(),'node_finite');ck(val.rad()<arb('1e-280'),'node_arithmetic_radius')
   row={'stage':name,'j':j,'value':st(val)}
   ck(arb(row['value']).contains(val),'node_serialization_contains_raw')
   rows.append(row);total+=val
   if j in (-26800,-26600,-26401,-26400,-26300,-26201):
    poly=evnew.flattened(t)
    if name=='signed_cutoff_difference': poly=flat.sub(poly,evold.flattened(t))
    alt=t**3*flat.extract(poly,a)/2
    ck(alt.overlaps(val),'selected_alternate_flattened_overlap')
    checks.append({'stage':name,'j':j,'flattened':st(alt)})
   if len(rows)%100==0: print(json.dumps({'nodes':len(rows),'stage':name,'last_index':j,'seconds':round(time.perf_counter()-start,3)}),flush=True)
  parts[name]=st(total)
 ck(len(rows)==600 and len({(r['stage'],r['j']) for r in rows})==600,'exact_600_node_partition')
 ck(set(stages[0][1]).isdisjoint(set(range(-26400,581))),'new_left_disjoint_from_old_grid')
 ck(set(stages[0][1])|set(range(-26400,581))==set(range(-26800,581)),'complete_new_grid_partition')
 ck(set(stages[1][1])<=set(range(-26400,581)),'differences_only_on_old_grid')
 k2,k3=discrepancy.discrepancy(A,S,kn);b2,b3=discrepancy.discrepancy(A,S,bn);g2,g3=discrepancy.discrepancy(A,S,S-1)
 mu=arb(1)/(6*arb(S)**2);tl=(-arb(26800)/90).exp()
 left=mu*tl/2+ab(k2)*tl**2/(2*arb(1).exp())+abs(a)*ab(k3)*tl**3/18
 source=mu/kn+ab(b2)/(kn+1)**2+ab(g2)/(bn+1)**2
 source+=abs(a)/3*(ab(b3)/(kn+1)**3+ab(g3)/(bn+1)**3)
 n0=arb(ko+1);ts=(-arb(26201)/90).exp()
 ck(n0*ts>3,'Abel_decreasing_log_grid_envelope')
 omitted=(ab(k2)+abs(a)*ab(k3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 er={k:arb(v) for k,v in old['error_components'].items()}
 er.update(left=left,source=source,omitted_r596_cutoff_increment=omitted)
 for k,v in old['error_components'].items():
  if k not in ('left','source'): ck(er[k].contains(arb(v)),'every_nontarget_debit_preserved')
 correction=sum((arb(v) for v in parts.values()),arb(0))/90
 finite=arb(old['finite_grid'])+correction
 analytic=sum((v.upper() for v in er.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(left<arb('2.145800e-258'),'forecast_left_budget')
 ck(source<arb('4.387642e-259'),'forecast_frequency_budget')
 ck(omitted<arb('9.039559e-259'),'forecast_new_omission_budget')
 ck(analytic<arb('6.226233e-257'),'forecast_complete_analytic_budget')
 out={'scope':'independent scalar 600-node acquisition; conditional analytic suppliers; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r595/refined_source.json'),'bits':1536,
  'old_K_bits':424,'K_bits':432,'B_bits':448,'left':26800,'right':580,'h':'1/90',
  'cutoff_difference_last_index':-26201,'nodes':rows,'parts':parts,'flattened_checks':checks,
  'node_counts':{'new_left':400,'signed_cutoff_difference':200},
  'correction':st(correction),'finite_grid':st(finite),
  'error_components':{k:st(v,160) for k,v in er.items()},'analytic_radius':st(analytic,160),
  'complete_source':st(complete),'serialized_complete_radius':st(arb(st(complete)).rad(),160),
  'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
  'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
  'independent_discrepancy_sha256':sha(ROOT/'r590/review/independent_checks.py'),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'all_original_equations_and_literal_N_preserved':True,
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
 ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_raw')
 out['counts']=dict(COUNTS);out['total_assertions']=sum(COUNTS.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_acquisition.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','analytic_radius','error_components','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
