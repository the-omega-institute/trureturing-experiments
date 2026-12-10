"""Acquire the prescribed 108-node same-source left refinement.

Requires Python>=3.12, python-flint0.8.0. Infinite analytic and physical
suppliers remain conditional. Directed finite arithmetic is not Lean evidence.
"""
from collections import Counter
from fractions import Fraction as Q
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

def main():
 ctx.prec=2048;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r609/refined_source.json');plan=read(ROOT/'r609/next_plan.json')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==
    'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
 ck(old['program_sha256']==sha(ROOT/'r609/refine_source.py'),'retained_producer_identity')
 ck(plan['program_sha256']==sha(ROOT/'r609/next_plan.py') and plan['source_sha256']==sha(ROOT/'r609/refined_source.json'),'prescribed_forecast_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(464,480,28838,584,'1/90'),'prior_grid_parameters')
 ck(plan['future_grid']=={'K_bits':464,'B_bits':480,'left':28946,'right':584,'h':'1/90','strip_half_width':old['strip_half_width']},'prescribed_future_grid')
 ck(plan['new_left']=={'first':-28946,'last':-28839,'nodes':108} and plan['historical_recoveries']==[] and plan['total_prospective_nodes']==108,'prescribed_partition')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
 flat=load('r610_flat',ROOT/'r501/flattened_laplace.py')
 disc=load('r610_disc',ROOT/'r563/denominator_discrepancy.py')
 ev=flat.Evaluator(2**464+1,A,S);total=arb(0);rows=[]
 for j in range(-28946,-28838):
  t=(j*h).exp();v=t**3/2*flat.extract(ev.flattened(t),a)
  ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_node_radius')
  row={'stage':'new_left','j':j,'value':st(v)}
  ck(arb(row['value']).contains(v),'outward_node_serialization')
  total+=v;rows.append(row)
  if len(rows)%36==0:print(json.dumps({'nodes':len(rows),'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==108 and len({v['j'] for v in rows})==108,'every_prescribed_node_once')
 correction=h*total;finite=arb(old['finite_grid'])+correction
 ck(correction.rad()<arb('1e-300'),'weighted_component_radius')
 bk=disc.budget(Q(A,S),2**464);mu=arb(1)/(6*arb(S)**2)
 def left(M):
  t=(-M*h).exp()
  return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 ck(left(28838).overlaps(arb(old['error_components']['left'])),'previous_left_debit_reproduced')
 errors=dict(old['error_components']);errors['left']=st(left(28946),180)
 ck(len(errors)==13,'all_thirteen_analytic_debits')
 for k,v in old['error_components'].items():
  if k!='left':ck(errors[k]==v,'untargeted_debit_string_preserved')
 for k,v in errors.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'prescribed_forecast_component')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('2.994207e-278'),'complete_analytic_forecast')
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 out={'scope':'conditional complete 108-node unchanged-cutoff acquisition; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r609/refined_source.json'),'prescribed_plan_sha256':sha(ROOT/'r609/next_plan.json'),
  'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
  'bits':2048,'K_bits':464,'B_bits':480,'left':28946,'right':584,'h':'1/90','strip_half_width':old['strip_half_width'],
  'node_counts':{'new_left':108},'selected_nodes':rows,'parts':{'new_left':st(total)},
  'weighted_component_radii':{'new_left':st(correction.rad(),180)},
  'retained_component_radii':{**old['retained_component_radii'],'R609_correction':old['new_correction_radius']},
  'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
  'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),'targeted_debit_keys':['left'],
  'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
  'raw_complete_radius':st(complete.rad(),180),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
  'mixed_new_right_K_bits':old['mixed_new_right_K_bits'],
  'all_missing_right_cutoff_differences_charged':old['all_missing_right_cutoff_differences_charged'],
  'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'root_existence_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
 ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
 out['serialized_finite_radius']=st(arb(out['finite_grid']).rad(),180)
 out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
 # Arb's textual ball rounds the radius outward separately from its midpoint.
 # The forecast threshold is before this final serialization, not after it.
 ck(finite.rad()+analytic<arb('3e-278'),'forecast_threshold_before_serialization')
 ck(arb(out['serialized_complete_radius'])<arb('3.000001e-278'),'outward_serialized_complete_radius')
 out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('correction','new_correction_radius','raw_finite_radius','analytic_radius','serialized_complete_radius','total_assertions','seconds')},indent=2))
if __name__=='__main__':main()
