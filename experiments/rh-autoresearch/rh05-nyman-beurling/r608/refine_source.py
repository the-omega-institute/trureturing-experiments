"""Acquire the prescribed complete 592-node mixed Bernoulli-source refinement.

Python >=3.12, python-flint0.8.0. Infinite-source and physical suppliers
remain conditional; directed finite arithmetic is not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib,importlib.util,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=650):return v.str(n,more=True)
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
STAGES=[('new_left',None,464,-28658,-28359),('new_cutoff',456,464,-28358,-28201),
 ('new_right',None,456,583,584),('recover_r588',400,408,-24550,-24542),
 ('recover_r590',408,416,-25062,-25052),('recover_r593',416,424,-25575,-25564),
 ('recover_r596',424,432,-26092,-26078),('recover_r602',432,440,-26613,-26596),
 ('recover_r605',440,448,-27143,-27118),('recover_r606',448,456,-27689,-27649)]
HISTORY=[('omitted_r588_cutoff_increment',400,408,-24551,-24542),
 ('omitted_new_cutoff_increment',408,416,-25063,-25052),
 ('omitted_r593_cutoff_increment',416,424,-25576,-25564),
 ('omitted_r596_cutoff_increment',424,432,-26093,-26078),
 ('omitted_r602_cutoff_increment',432,440,-26614,-26596),
 ('omitted_r605_cutoff_increment',440,448,-27144,-27118),
 ('omitted_r606_cutoff_increment',448,456,-27690,-27649)]
DEBITS=['left','source','right']+[v[0] for v in HISTORY]
def main():
 ctx.prec=2048;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r607/refined_source.json');plan=read(ROOT/'r607/next_plan.json')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==
    'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
 ck(old['program_sha256']==sha(ROOT/'r607/refine_source.py'),'retained_producer_identity')
 ck(plan['program_sha256']==sha(ROOT/'r607/next_plan.py') and
    plan['source_sha256']==sha(ROOT/'r607/refined_source.json'),'prescribed_forecast_identity')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(456,472,28358,582,'1/90'),'prior_grid_parameters')
 ck(plan['future_grid']=={'K_bits':464,'B_bits':480,'left':28658,'right':584,'h':'1/90',
    'strip_half_width':old['strip_half_width']} and plan['total_prospective_nodes']==592,'exact_prescribed_grid')
 expected=[(plan[k]['first'],plan[k]['last'],plan[k]['nodes']) for k in ('new_left','new_cutoff','new_right')]
 expected += [(v['first'],v['last'],v['nodes']) for v in plan['historical_recoveries']]
 ck(expected==[(j0,j1,j1-j0+1) for _,_,_,j0,j1 in STAGES],'prescribed_node_partition')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
 flat=load('r608_flat',ROOT/'r501/flattened_laplace.py');disc=load('r608_disc',ROOT/'r563/denominator_discrepancy.py')
 ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432,440,448,456,464)}
 checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
 if saved:
  ck(saved['program_sha256']==sha(Path(__file__)) and saved['old_source_sha256']==sha(ROOT/'r607/refined_source.json'),'checkpoint_identity')
 cached={(v['stage'],v['j']):v for v in saved.get('rows',[])}
 parts={};rows=[];counts={}
 for name,ob,nb,first,last in STAGES:
  total=arb(0)
  for j in range(first,last+1):
   if (name,j) in cached:
    row=cached[name,j];v=arb(row['value']);ck(v.is_finite() and v.rad()<arb('1e-300'),'resumed_node_radius')
   else:
    t=(j*h).exp();v=flat.extract(ev[nb].flattened(t),a)
    if ob is not None:v-=flat.extract(ev[ob].flattened(t),a)
    v*=t**3/2
    ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_node_radius')
    row={'stage':name,'j':j,'value':st(v)};ck(arb(row['value']).contains(v),'outward_node_serialization')
   total+=v;rows.append(row)
   if (j-first+1)%100==0:
    checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),'old_source_sha256':sha(ROOT/'r607/refined_source.json'),'rows':rows},indent=2)+'\n')
    print(json.dumps({'stage':name,'nodes':j-first+1,'seconds':time.perf_counter()-start}),flush=True)
  parts[name]=st(total);counts[name]=last-first+1
  ck((h*arb(parts[name])).rad()<arb('1e-300'),'weighted_component_radius')
  checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),'old_source_sha256':sha(ROOT/'r607/refined_source.json'),'rows':rows},indent=2)+'\n')
  print(json.dumps({'completed_stage':name,'nodes':counts[name],'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==592 and len({(v['stage'],v['j']) for v in rows})==592,'each_prescribed_node_once')
 correction=h*sum((arb(v) for v in parts.values()),arb(0));finite=arb(old['finite_grid'])+correction
 errors=dict(old['error_components']);mu=arb(1)/(6*arb(S)**2)
 @cache
 def budget(b):return disc.budget(Q(A,S),2**b)
 def left(M,b):
  bk=budget(b);t=(-M*h).exp()
  return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
 def frequency(k,b):
  bk=budget(b);g=disc.budget(Q(A,S),S-1);K=arb(2**k);B=arb(2**b)
  return mu/K+ab(bk['C2'])/(K+1)**2+ab(g['C2'])/(B+1)**2+abs(a)/3*(ab(bk['C3'])/(K+1)**3+ab(g['C3'])/(B+1)**3)
 def right(J):
  t=(J*h).exp();return arb(5)/48*(-t).exp()/(-(-t).expm1())*(t*t+2*t+2)
 def tail(J,ob,nb):
  bk=budget(nb);n0=arb(2**ob+1);t=(J*h).exp();ck(n0*t>3,'Abel_terminal_monotone_domain')
  return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(left(28358,456).overlaps(arb(errors['left'])) and frequency(456,472).overlaps(arb(errors['source'])) and
    right(582).overlaps(arb(errors['right'])),'old_main_debits_reproduced')
 errors.update(left=st(left(28658,464),180),source=st(frequency(464,480),180),right=st(right(584),180))
 errors['omitted_r608_cutoff_increment']=st(tail(-28201,456,464),180)
 ck(tail(-28201,456,464)<arb('1e-277')<tail(-28202,456,464),'minimal_new_cutoff_endpoint')
 ck(right(584)<arb('1e-278')<right(583),'minimal_right_endpoint')
 for k,ob,nb,previous,end in HISTORY:
  ck(tail(previous,ob,nb).overlaps(arb(old['error_components'][k])),'old_historical_tail_reproduced')
  ck(tail(end,ob,nb)<arb('1e-277')<tail(end-1,ob,nb),'minimal_historical_endpoint')
  errors[k]=st(tail(end,ob,nb),180)
 ck(len(errors)==13,'all_thirteen_analytic_debits')
 for k,v in old['error_components'].items():
  if k not in DEBITS:ck(errors[k]==v,'untargeted_debit_string_preserved')
 for k,v in errors.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'prescribed_forecast_component')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('3.376198e-276'),'complete_analytic_forecast')
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 out={'scope':'conditional complete 592-node mixed-cutoff acquisition; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r607/refined_source.json'),'prescribed_plan_sha256':sha(ROOT/'r607/next_plan.json'),
  'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
  'bits':2048,'K_bits':464,'B_bits':480,'left':28658,'right':584,'h':'1/90','strip_half_width':old['strip_half_width'],
  'node_counts':counts,'selected_nodes':rows,'parts':parts,
  'weighted_component_radii':{k:st((h*arb(v)).rad(),180) for k,v in parts.items()},
  'retained_component_radii':{**old['retained_component_radii'],'R607_correction':old['new_correction_radius']},
  'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
  'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),'targeted_debit_keys':DEBITS,
  'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
  'raw_complete_radius':st(complete.rad(),180),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
  'mixed_new_right_K_bits':456,'previous_mixed_right_K_bits':old['mixed_new_right_K_bits'],
  'all_missing_right_cutoff_differences_charged':True,
  'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'root_existence_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
 ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
 out['serialized_finite_radius']=st(arb(out['finite_grid']).rad(),180)
 out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
 out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
 print(json.dumps({k:out[k] for k in ('correction','new_correction_radius','raw_finite_radius',
  'analytic_radius','serialized_complete_radius','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
