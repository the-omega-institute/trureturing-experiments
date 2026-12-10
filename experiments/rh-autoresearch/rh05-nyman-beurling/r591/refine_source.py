"""Recover one inherited same-phase finite cutoff block.

Python >=3.12, python-flint 0.8.0. Infinite-source and physical suppliers
remain conditional written inputs; this program measures finite Arb errors.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys, time
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,k):assert x,k;COUNT[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x,n=440):return x.str(n,more=True)
def main():
 ctx.prec=1280;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r590/refined_source.json')
 historic=read(ROOT/'r588/refined_source.json')
 scalar=load('r591_scalar',ROOT/'r501/review/scalar_flatten.py')
 disc=load('r591_disc',ROOT/'r563/denominator_discrepancy.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==historic['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
 ck(old['program_sha256']==sha(ROOT/'r590/refine_source.py'),'retained_program_identity')
 ck(historic['program_sha256']==sha(ROOT/'r588/refine_source.py'),'historical_program_identity')
 ck(old['old_source_sha256']==sha(ROOT/'r588/refined_source.json'),'historical_finite_identity')
 ck(arb(old['error_components']['omitted_r588_cutoff_increment']).contains(arb(historic['error_components']['omitted_new_cutoff_increment'])),'replaced_omission_contains_historical_serialized_bound')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(416,432,25800,580,'1/90'),'final_frequency_and_grid_unchanged')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 ck(abs(a)<=1,'same_moving_coefficient')
 Kold,Knew=2**400,2**408;h=arb(1)/90
 rows=[];total=arb(0)
 for j in range(-24659,-24625):
  t=(j*h).exp()
  def at(K):return scalar.scalar(A,S,K+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
  value=t**3*(at(Knew)-at(Kold))/2
  ck(value.rad()<arb('1e-255'),'node_finite_arithmetic_radius')
  total+=value
  rows.append({'j':j,'value':st(value)})
 correction=h*total;finite=arb(old['finite_grid'])+correction
 ck(len(rows)==34 and rows[0]['j']==-24659 and rows[-1]['j']==-24626,'exact_added_grid_partition')
 bk=disc.budget(Q(A,S),Knew);n0=arb(Kold+1);ts=(-arb(24626)/90).exp()
 ck(n0*ts>3,'remaining_log_grid_Abel_envelope_decreases')
 remainder=(ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 errors={k:arb(v) for k,v in old['error_components'].items()}
 errors['omitted_r588_cutoff_increment']=remainder
 for k,v in old['error_components'].items():
  if k!='omitted_r588_cutoff_increment':ck(errors[k].contains(arb(v)),'all_other_debits_retained')
 analytic=sum((v.upper() for v in errors.values()),arb(0))
 complete=finite+arb(0,analytic.upper())
 ck(remainder<arb('3.591e-253'),'new_Abel_tail_target')
 ck(analytic<arb('1.105e-248'),'complete_analytic_budget_target')
 ck(finite.rad()<arb('1e-253'),'finite_arithmetic_subordinate')
 out={'scope':'same-original-phase finite block recovery conditional on written analytic suppliers; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r590/refined_source.json'),
  'historical_r588_source_sha256':sha(ROOT/'r588/refined_source.json'),
  'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
  'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
  'bits':1280,'K_bits':416,'B_bits':432,'left':25800,'right':580,'h':'1/90',
  'recovered_cutoff_K_bits':[400,408], 'recovered_first_index':-24659,'recovered_last_index':-24626,
  'node_counts':{'recovered_r588_cutoff_difference':34},'selected_nodes':rows,
  'parts':{'recovered_r588_cutoff_difference':st(total)},'correction':st(correction),
  'finite_grid':st(finite),'finite_grid_radius':st(finite.rad(),110),
  'raw_prefix_bounds':{k:str(bk[k]) for k in ('C2','C3')},
  'error_components':{k:st(v,120) for k,v in errors.items()},
  'replaced_old_omission':old['error_components']['omitted_r588_cutoff_increment'],
  'serialization_regression':{'string_equality_of_reserialized_historical_bounds':old['error_components']['omitted_r588_cutoff_increment']==historic['error_components']['omitted_new_cutoff_increment'],'historical_ball_containment_checked':True,'initial_pre_acquisition_identity_check_exit':1},
  'remaining_Abel_tail_first_index':-24625,'remaining_Abel_split_index':-24626,
  'analytic_radius':st(analytic,120),'complete_source':st(complete),'complete_radius':st(complete.rad(),110),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'all_other_debits_retained':True,'all_original_equations_and_literal_N_preserved':True,
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_exact_computation')
 ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_exact_computation')
 out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),110)
 out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','finite_grid','complete_source','parts')},indent=2))
if __name__=='__main__':main()
