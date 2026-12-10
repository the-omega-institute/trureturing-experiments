"""Independent high-precision scalar replacement of the same finite source.

Directed finite arithmetic only. Analytic suppliers remain conditional.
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
def st(v,n=520): return v.str(n,more=True)
def main():
 ctx.prec=1664;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');rounds=(588,590,591,592,593,594,595,596)
 data={n:read(ROOT/f'r{n}/refined_source.json') for n in rounds};old=data[596]
 sc=load('r597_review_scalar',ROOT/'r501/review/scalar_flatten.py')
 flat=load('r597_review_flattened',ROOT/'r501/flattened_laplace.py')
 for n,d in data.items():
  ck(d['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
  ck(d['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'historical_producer_identity')
 for x,y in zip(rounds,rounds[1:]):ck(data[y]['old_source_sha256']==sha(ROOT/f'r{x}/refined_source.json'),'historical_source_chain')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(432,448,26800,580,'1/90'),'unchanged_complete_source_parameters')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq)
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_coefficient_2001')
 ck(yc-yc.numerator//yc.denominator==Q(A,S),'literal_original_phase')
 ko,kn=2**408,2**416
 evnew=flat.Evaluator(kn+1,A,S);evold=flat.Evaluator(ko+1,A,S)
 stages=[('replacement_left',range(-25900,-25400)),('replacement_cutoff_difference',range(-25400,-25159))]
 rows=[];parts={};checks=[]
 for name,indices in stages:
  total=arb(0)
  for j in indices:
   t=(arb(j)/90).exp()
   def at(k):return sc.scalar(A,S,k+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
   val=t**3*(at(kn)-(at(ko) if name=='replacement_cutoff_difference' else 0))/2
   ck(val.is_finite(),'node_finite');ck(val.rad()<arb('1e-300'),'node_arithmetic_radius')
   row={'stage':name,'j':j,'value':st(val)}
   ck(arb(row['value']).contains(val),'node_outward_serialization')
   rows.append(row);total+=val
   if j in (-25900,-25801,-25800,-25600,-25401,-25400,-25200,-25160):
    poly=evnew.flattened(t)
    if name=='replacement_cutoff_difference':poly=flat.sub(poly,evold.flattened(t))
    alt=t**3*flat.extract(poly,a)/2
    ck(alt.overlaps(val),'selected_flattened_scalar_overlap')
    checks.append({'stage':name,'j':j,'flattened':st(alt)})
   if len(rows)%100==0:print(json.dumps({'nodes':len(rows),'last_index':j,'seconds':round(time.perf_counter()-start,3)}),flush=True)
  parts[name]=st(total)
 ck(len(rows)==741 and len({(r['stage'],r['j']) for r in rows})==741,'exact_741_distinct_nodes')
 ck(set(stages[0][1])==set(range(-25800,-25400))|set(range(-25900,-25800)),'exact_historical_left_replacement_partition')
 ck(set(stages[1][1])==set(range(-25400,-25159)),'exact_historical_difference_replacement_partition')
 correction=sum((arb(v) for v in parts.values()),arb(0))/90
 oldcorrection=arb(data[590]['correction'])+arb(data[592]['correction'])
 ck(oldcorrection.contains(correction),'new_replacement_contained_in_old_two_corrections')
 finite=arb(data[588]['finite_grid'])+correction
 retained={}
 for n in (591,593,594,595,596):
  retained[str(n)]=data[n]['correction'];finite+=arb(retained[str(n)])
 ck(arb(old['finite_grid']).contains(finite),'same_source_tighter_finite_ball_inside_old')
 er={k:arb(v) for k,v in old['error_components'].items()}
 ck(len(er)==9,'all_nine_analytic_debits')
 analytic=sum((v.upper() for v in er.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('6.226233e-257'),'unchanged_complete_analytic_radius')
 ck(correction.rad()<arb('1e-280'),'replacement_correction_precision_target')
 ck(finite.rad()<arb('3.371e-259'),'same_source_finite_radius_target')
 out={'scope':'independent scalar 741-node same-finite-source precision replacement; conditional analytic suppliers; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r596/refined_source.json'),'baseline_sha256':sha(ROOT/'r588/refined_source.json'),
  'bits':1664,'K_bits':432,'B_bits':448,'left':26800,'right':580,'h':'1/90',
  'replacement_old_K_bits':408,'replacement_new_K_bits':416,
  'nodes':rows,'parts':parts,'flattened_checks':checks,
  'node_counts':{'replacement_left':500,'replacement_cutoff_difference':241},
  'replacement_correction':st(correction),'retained_corrections':retained,'finite_grid':st(finite),
  'error_components':dict(old['error_components']),'analytic_radius':st(analytic,160),
  'complete_source':st(complete),'raw_finite_radius':st(finite.rad(),160),
  'serialized_complete_radius':st(arb(st(complete)).rad(),160),
  'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
  'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'all_original_equations_and_literal_N_preserved':True,
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
 ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_raw')
 out['counts']=dict(COUNTS);out['total_assertions']=sum(COUNTS.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_acquisition.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('replacement_correction','raw_finite_radius','serialized_complete_radius','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
