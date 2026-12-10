"""Independent same-phase 642-node acquisition with every inherited debit.

Finite arithmetic uses Arb. Infinite-source and physical identities remain
conditional written suppliers; no Lean acceptance is asserted.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def main():
 ctx.prec=1536;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r592/refined_source.json')
 flat=load('r593_independent_flat',ROOT/'r501/flattened_laplace.py')
 scalar=load('r593_independent_scalar',ROOT/'r501/review/scalar_flatten.py')
 inherited=load('r593_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','unchanged_original_input')
 ck(old['program_sha256']==sha(ROOT/'r592/refine_source.py'),'old_producer_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(416,432,25900,580,'1/90'),'old_source_parameters')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 ck(abs(a)<=1,'original_coefficient_range')
 Kold,Knew=2**416,2**424
 evnew=flat.Evaluator(Knew+1,A,S);evold=flat.Evaluator(Kold+1,A,S)
 stages=[('new_left',range(-26300,-25900)),('signed_cutoff_difference',range(-25900,-25658))]
 rows=[];parts={};scalar_checks=[]
 for name,indices in stages:
  total=arb(0)
  for j in indices:
   t=(arb(j)/90).exp();poly=evnew.flattened(t)
   if name=='signed_cutoff_difference':poly=flat.sub(poly,evold.flattened(t))
   value=t**3*flat.extract(poly,a)/2
   ck(value.is_finite(),'each_node_finite');ck(value.rad()<arb('1e-280'),'each_node_arithmetic_radius')
   row={'stage':name,'j':j,'value':value.str(480,more=True)}
   ck(arb(row['value']).contains(value),'each_node_serialization_contains_computation')
   rows.append(row);total+=value
   if j in (-26300,-26100,-25901,-25900,-25700,-25659):
    def sc(K):return scalar.scalar(A,S,K+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
    v= sc(Knew)-(sc(Kold) if name=='signed_cutoff_difference' else 0)
    alt=t**3*v/2;ck(alt.overlaps(value),'selected_scalar_flattened_overlap')
    scalar_checks.append({'stage':name,'j':j,'scalar':alt.str(480,more=True)})
   if len(rows)%100==0:print(json.dumps({'nodes':len(rows),'stage':name,'last_index':j,'seconds':round(time.perf_counter()-start,3)}),flush=True)
  parts[name]=total.str(480,more=True)
 ck(len(rows)==642,'exact_node_count')
 ck(set(stages[0][1]).isdisjoint(set(range(-25900,581))),'old_new_grid_disjoint')
 ck(set(stages[0][1])|set(range(-25900,581))==set(range(-26300,581)),'complete_grid_partition')
 ck(set(stages[1][1])<=set(range(-25900,581)),'signed_differences_only_on_old_grid')
 k2,k3=inherited.discrepancy(A,S,Knew);b2,b3=inherited.discrepancy(A,S,2**440);g2,g3=inherited.discrepancy(A,S,S-1)
 mu=arb(1)/(6*arb(S)**2);tl=(-arb(26300)/90).exp();tr=(arb(580)/90).exp()
 left=mu*tl/2+ab(k2)*tl**2/(2*arb(1).exp())+abs(a)*ab(k3)*tl**3/18
 source=mu/Knew+ab(b2)/(Knew+1)**2+ab(g2)/(2**440+1)**2
 source+=abs(a)/3*(ab(b3)/(Knew+1)**3+ab(g3)/(2**440+1)**3)
 right=arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2)
 discretization=5/((60*arb.pi()**2).exp()-1)
 def abel(oldbits,newbits,split):
  c2,c3=inherited.discrepancy(A,S,2**newbits);n0=arb(2**oldbits+1);ts=(arb(split)/90).exp()
  ck(n0*ts>3,'Abel_decreasing_log_grid_including_terminal')
  return (ab(c2)+abs(a)*ab(c3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 ts=(-arb(22300)/90).exp();n0=arb(2**367+1)
 oldest=arb(5)/48*(-n0*ts).exp()/(-(-ts).expm1())*(ts**2+2*ts/n0+2/n0**2)
 er={'left':left,'source':source,'right':right,'discretization':discretization,
  'omitted_increment':oldest,'omitted_r588_cutoff_increment':abel(400,408,-24626),
  'omitted_new_cutoff_increment':abel(408,416,-25160),
  'omitted_r593_cutoff_increment':abel(416,424,-25659)}
 for k in ('right','discretization','omitted_increment','omitted_r588_cutoff_increment','omitted_new_cutoff_increment'):
  ck(arb(old['error_components'][k]).contains(er[k]),'each_inherited_nontarget_debit_recomputed')
  # Preserve serialized inherited bounds, even if independent arithmetic is tighter.
  er[k]=arb(old['error_components'][k])
 ck(arb(old['reverse_conversion_debit_already_in_baseline']).contains(oldest),'baseline_reverse_conversion_debit_preserved')
 correction=sum((arb(v) for v in parts.values()),arb(0))/90
 finite=arb(old['finite_grid'])+correction
 analytic=sum((v.upper() for v in er.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(left<arb('1.404750e-253'),'new_left_target');ck(source<arb('2.816398e-254'),'new_frequency_target')
 ck(analytic<arb('1.062e-252'),'complete_analytic_target');ck(analytic>arb('1.06e-252'),'false_smaller_rounding_excluded')
 out={'scope':'independent same-phase 642-node acquisition; conditional analytic suppliers; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r592/refined_source.json'),'bits':1536,
  'K_bits':424,'old_K_bits':416,'B_bits':440,'left':26300,'right':580,'h':'1/90',
  'cutoff_difference_last_index':-25659,'nodes':rows,'parts':parts,'scalar_checks':scalar_checks,
  'node_counts':{'new_left':400,'signed_cutoff_difference':242},
  'correction':correction.str(480,more=True),'finite_grid':finite.str(480,more=True),
  'error_components':{k:v.str(160,more=True) for k,v in er.items()},'analytic_radius':analytic.str(160,more=True),
  'complete_source':complete.str(480,more=True),
  'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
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
