"""Independent 100-node scalar left-grid acquisition, conditional suppliers.

Python >=3.12/python-flint0.8.0. No owner current-round output is read.
Finite arithmetic supplies no Lean/kernel acceptance or root exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
import hashlib,importlib.util,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=550):return v.str(n,more=True)
def ob(v):return [st(v.lower(),120),st(v.upper(),120)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def exact(v):return Q(str(v.fmpq()))
def main():
 ctx.prec=1664;start=time.perf_counter()
 old=read(ROOT/'r606/refined_source.json');inp=read(ROOT/'r519/input.json')
 plan=read(ROOT/'r606/next_plan.json')
 sc=load('r607_independent_scalar',ROOT/'r501/review/scalar_flatten.py');sc.levels=cache(sc.levels)
 base=load('r607_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(old['program_sha256']==sha(ROOT/'r606/refine_source.py'),'previous_source_producer')
 ck(plan['program_sha256']==sha(ROOT/'r606/next_plan.py') and plan['source_sha256']==sha(ROOT/'r606/refined_source.json'),'prescribed_plan_identity')
 ck(old['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_input')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(456,472,28258,582,'1/90'),'same_previous_grid')
 A,S=int(inp['A']),int(inp['S']);aQ=Q(int(inp['a_num']),int(inp['a_den']));aa=b(aQ)
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(aQ==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aQ)<=1,'literal_coefficient')
 rows=[];h=arb(1)/90;total=arb(0)
 for j in range(-28358,-28258):
  t=(arb(j)/90).exp()
  val=t**3*sc.scalar(A,S,2**456+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())/2
  ck(val.is_finite() and val.rad()<arb('1e-300'),'finite_scalar_node_radius')
  row={'stage':'new_left','j':j,'value':st(val)};ck(arb(row['value']).contains(val),'outward_node_serialization')
  total+=val;rows.append(row)
 ck(len(rows)==100 and len({r['j'] for r in rows})==100,'exact_100_node_partition')
 correction=h*total;ck(correction.rad()<arb('1e-300'),'weighted_correction_radius')
 finite=arb(old['finite_grid'])+correction
 C2,C3=base.discrepancy(A,S,2**456);mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-arb(M)/90).exp();return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 errs=dict(old['error_components'])
 ck(left(28258).overlaps(arb(errs['left'])),'old_left_reproduced')
 errs['left']=st(left(28358),180)
 ck(arb(errs['left']).overlaps(arb(plan['left_only_100']['tail'])),'prescribed_left_forecast')
 for k,v in old['error_components'].items():
  if k!='left':ck(errs[k]==v,'every_other_debit_string_preserved')
 ck(len(errs)==12,'all_twelve_debits_present')
 ck(errs['omitted_increment']==old['error_components']['omitted_increment'],'distinct_forward_omission_retained')
 ck(finite.rad()>=arb(old['reverse_conversion_explicit_radius']),'embedded_reverse_omission_not_subtracted')
 radius=sum((arb(v).upper() for v in errs.values()),arb(0));complete=finite+arb(0,radius.upper())
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 ck(complete.rad()<arb('9.088e-273'),'complete_radius_forecast')
 out={'scope':'independent conditional scalar acquisition; not Lean','program_sha256':sha(Path(__file__)),
 'input_sha256':sha(ROOT/'r519/input.json'),'old_source_sha256':sha(ROOT/'r606/refined_source.json'),
 'scalar_program_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'discrepancy_program_sha256':sha(ROOT/'r590/review/independent_checks.py'),
 'bits':1664,'h':'1/90','K_bits':456,'B_bits':472,'left':28358,'right':582,'strip_half_width':old['strip_half_width'],
 'rows':rows,'correction':st(correction),'new_correction_radius':st(correction.rad(),150),
 'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),150),'error_components':errs,'analytic_radius':st(radius,150),
 'complete_source':st(complete),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
 'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],'owner_r607_read':False}
 ck(arb(out['finite_grid']).contains(finite) and arb(out['complete_source']).contains(complete),'outward_final_source_serialization')
 out['source_assertions']=dict(COUNT);out['source_total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','raw_finite_radius','analytic_radius','source_total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
