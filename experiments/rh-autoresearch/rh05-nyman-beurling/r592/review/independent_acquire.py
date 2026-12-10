"""Independent 100-node left extension of the unchanged original source.

Analytic and physical transport suppliers remain conditional written inputs.
No Lean or original-root exclusion is asserted.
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
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def main():
 ctx.prec=1536;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r591/refined_source.json')
 inherited=load('r592_legacy_independent',ROOT/'r590/review/independent_checks.py')
 flat=load('r592_flattened_independent',ROOT/'r501/flattened_laplace.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','unchanged_original_input')
 ck(old['program_sha256']==sha(ROOT/'r591/refine_source.py'),'previous_program_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(416,432,25800,580,'1/90'),'retained_grid_and_frequency_parameters')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 ev=flat.Evaluator(2**416+1,A,S);rows=[];total=arb(0)
 for j in range(-25900,-25800):
  t=(arb(j)/90).exp();p=t**3*flat.extract(ev.flattened(t),a)/2
  ck(p.is_finite(),'finite_actual_phase_node');ck(p.rad()<arb('1e-280'),'node_arithmetic_radius')
  row={'j':j,'value':p.str(480,more=True)}
  ck(arb(row['value']).contains(p),'each_serialized_node_contains_raw_computation')
  rows.append(row);total+=p
 ck(len(rows)==100 and rows[0]['j']==-25900 and rows[-1]['j']==-25801,'exact_100_added_nodes')
 ck(not(set(range(-25900,-25800))&set(range(-25800,581))),'disjoint_old_and_new_nodes')
 ck(set(range(-25900,-25800))|set(range(-25800,581))==set(range(-25900,581)),'complete_grid_partition')
 er=inherited.errors(inp)
 C2,C3=inherited.discrepancy(A,S,2**408)
 n0=arb(2**400+1);ts=(-arb(24626)/90).exp()
 er['omitted_r588_cutoff_increment']=(ab(C2)+abs(a)*ab(C3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 for k,v in er.items():ck(arb(old['error_components'][k]).contains(v),'each_previous_analytic_debit_recomputed')
 oldleft=er['left'];k2,k3=inherited.discrepancy(A,S,2**416)
 tl=(-arb(25900)/90).exp();mu=arb(1)/(6*arb(S)**2)
 er['left']=mu*tl/2+ab(k2)*tl**2/(2*arb(1).exp())+abs(a)*ab(k3)*tl**3/18
 ck(er['left']<oldleft,'left_omission_reduced')
 correction=total/90;finite=arb(old['finite_grid'])+correction
 analytic=sum((v.upper() for v in er.values()),arb(0));source=finite+arb(0,analytic.upper())
 ck(analytic<arb('2.808e-249'),'prospective_complete_analytic_target')
 out={'scope':'independent flattened all-100 acquisition; analytic suppliers conditional; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r591/refined_source.json'),
  'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
  'inherited_checker_sha256':sha(ROOT/'r590/review/independent_checks.py'),
  'bits':1536,'K_bits':416,'B_bits':432,'left':25900,'right':580,'h':'1/90',
  'nodes':rows,'correction':correction.str(480,more=True),'finite_grid':finite.str(480,more=True),
  'error_components':{k:v.str(160,more=True) for k,v in er.items()},
  'analytic_radius':analytic.str(160,more=True),'old_left':oldleft.str(160,more=True),
  'complete_source':source.str(480,more=True),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'all_non_left_debits_retained':True,'original_pair_exclusion_claimed':False}
 for row in rows:ck(arb(row['value']).is_finite(),'serialized_node_finite')
 ck(arb(out['finite_grid']).contains(finite),'serialized_finite_contains_raw')
 ck(arb(out['complete_source']).contains(source),'serialized_complete_contains_raw')
 out['counts']=dict(COUNTS);out['inherited_counts']=dict(inherited.COUNT)
 out['total_assertions']=sum(COUNTS.values())+sum(inherited.COUNT.values())
 out['seconds']=time.perf_counter()-start
 target=HERE/'independent_acquisition.json';target.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','analytic_radius','error_components','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
