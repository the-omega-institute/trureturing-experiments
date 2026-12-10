"""Repair identical-node differences and acquire a complete mixed-cutoff grid.

Python >=3.12, python-flint0.8.0. Analytic and physical suppliers remain
conditional; directed finite arithmetic is not Lean verification.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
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
STAGES=[('repair_overlap',368,400,-22804,-22300),
 ('new_left',None,456,-28258,-27859),('new_cutoff',448,456,-27858,-27690),
 ('new_right',None,448,581,582),('recover_r588',400,408,-24555,-24551),
 ('recover_r590',408,416,-25067,-25063),('recover_r593',416,424,-25582,-25576),
 ('recover_r596',424,432,-26101,-26093),('recover_r602',432,440,-26625,-26614),
 ('recover_r605',440,448,-27169,-27144)]
HISTORY=[('omitted_r588_cutoff_increment',400,408,-24556,-24551),
 ('omitted_new_cutoff_increment',408,416,-25068,-25063),
 ('omitted_r593_cutoff_increment',416,424,-25583,-25576),
 ('omitted_r596_cutoff_increment',424,432,-26102,-26093),
 ('omitted_r602_cutoff_increment',432,440,-26626,-26614),
 ('omitted_r605_cutoff_increment',440,448,-27170,-27144)]
DEBITS=['left','source','right']+[v[0] for v in HISTORY]

def main():
 ctx.prec=2048;start=time.perf_counter()
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r605/refined_source.json');plan=read(ROOT/'r605/next_plan.json')
 raw=read(ROOT/'r586/precise_grid.json');p573=read(ROOT/'r573/incremental_source.json')
 d={n:read(ROOT/f'r{n}/refined_source.json') for n in (593,594,595,596,597,601,602,603,604,605)}
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==raw['input_sha256']==p573['input_sha256']==
    'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
 ck(plan['program_sha256']==sha(ROOT/'r605/next_plan.py') and plan['source_sha256']==sha(ROOT/'r605/refined_source.json'),'prescribed_plan_identity')
 for data,p in [(raw,ROOT/'r586/precise_grid.py'),(p573,ROOT/'r573/incremental_source.py')]:
  ck(data['program_sha256']==sha(p),'baseline_producer_identity')
 for n,v in d.items():
  ck(v['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_producer_identity')
  ck(v['input_sha256']==old['input_sha256'],'all_components_same_input')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(448,464,27858,580,'1/90'),'prior_grid_parameters')
 ck((raw['K_bits'],raw['retained_K_bits'],raw['left'],raw['new_difference_nodes'],p573['K_bits'],p573['split'])==
    (367,368,22804,505,400,-22300),'identical_505_node_telescoping_domain')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
 ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
 flat=load('r606_flat',ROOT/'r501/flattened_laplace.py');disc=load('r606_disc',ROOT/'r563/denominator_discrepancy.py')
 ev={b:flat.Evaluator(2**b+1,A,S) for b in (368,400,408,416,424,432,440,448,456)}
 checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
 if saved:
  ck(saved['program_sha256']==sha(Path(__file__)) and saved['old_source_sha256']==sha(ROOT/'r605/refined_source.json'),'checkpoint_identity')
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
    checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),'old_source_sha256':sha(ROOT/'r605/refined_source.json'),
     'stage':name,'last_index':j,'rows':rows},indent=2)+'\n')
    print(json.dumps({'stage':name,'nodes':j-first+1,'seconds':time.perf_counter()-start}),flush=True)
  parts[name]=st(total);counts[name]=last-first+1
  ck((h*arb(parts[name])).rad()<arb('1e-300'),'weighted_component_radius')
  checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),'old_source_sha256':sha(ROOT/'r605/refined_source.json'),
   'stage':name,'last_index':last,'rows':rows},indent=2)+'\n')
  print(json.dumps({'completed_stage':name,'nodes':counts[name],'seconds':time.perf_counter()-start}),flush=True)
 ck(counts=={n:j1-j0+1 for n,_,_,j0,j1 in STAGES},'exact_ten_group_partition')
 ck(len(rows)==1140 and len({(v['stage'],v['j']) for v in rows})==1140,'each_1140_node_once')
 repair=h*arb(parts['repair_overlap'])
 old_overlap=h*arb(p573['parts']['overlap_difference'])+arb(raw['finite_grid_enclosure'])-arb(raw['retained_finite'])
 ck(old_overlap.contains(repair),'combined_repair_inside_old_overlap')
 components={'K368_reference':arb(raw['retained_finite']), 'R573_old_right':h*arb(p573['parts']['old_right']),
  'R573_new_left_replacement':arb(d[604]['repaired_r573_new_left']),
  'R587_extension_replacement':arb(d[603]['repaired_r587_extension']),
  'R591_difference_replacement':arb(d[604]['repaired_r591_correction']),
  'R588_difference_replacement':arb(d[602]['repaired_r588_correction']),
  'baseline_reverse_conversion_allowance':arb(0,arb(raw['omitted_grid_difference_radius']).upper()),
  'repaired_overlap':repair}
 for n in (593,594,595,596,601,602,603,604,605):components[f'R{n}_correction']=arb(d[n]['correction'])
 for k,v in d[597]['replacement_corrections'].items():components[f'R597_{k}']=arb(v)
 repaired=sum(components.values(),arb(0))
 ck(arb(old['finite_grid']).contains(repaired),'reconstructed_old_finite_nested')
 ck(repaired.rad()<arb('5e-282'),'reconstructed_retained_finite_radius')
 correction=h*sum((arb(v) for k,v in parts.items() if k!='repair_overlap'),arb(0))
 finite=repaired+correction;errors=dict(old['error_components']);mu=arb(1)/(6*arb(S)**2)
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
 ck(left(27858,448).overlaps(arb(errors['left'])) and frequency(448,464).overlaps(arb(errors['source'])) and
    right(580).overlaps(arb(errors['right'])),'all_old_main_debits_reproduced')
 errors.update(left=st(left(28258,456),180),source=st(frequency(456,472),180),right=st(right(582),180))
 errors['omitted_r606_cutoff_increment']=st(tail(-27690,448,456),180)
 ck(tail(-27690,448,456)<arb('1e-273')<tail(-27691,448,456),'minimal_new_cutoff_endpoint')
 ck(right(582)<arb('1e-274')<right(581),'minimal_new_right_endpoint')
 for k,ob,nb,previous,end in HISTORY:
  ck(tail(previous,ob,nb).overlaps(arb(old['error_components'][k])),'old_historical_tail_reproduced')
  ck(tail(end,ob,nb)<arb('1e-273')<tail(end-1,ob,nb),'minimal_historical_endpoint')
  errors[k]=st(tail(end,ob,nb),180)
 ck(len(errors)==12,'all_twelve_analytic_debits')
 for k,v in old['error_components'].items():
  if k not in DEBITS:ck(errors[k]==v,'untargeted_debit_string_preserved')
 ck(errors['omitted_increment']==old['error_components']['omitted_increment'],'separate_analytic_original_omission_retained')
 for k,v in errors.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'prescribed_forecast_component')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
 ck(analytic<arb('2.640231e-272'),'complete_analytic_forecast')
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 out={'scope':'conditional same-phase finite precision repair and acquisition; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'old_source_sha256':sha(ROOT/'r605/refined_source.json'),'prescribed_plan_sha256':sha(ROOT/'r605/next_plan.json'),
  'reconstruction_dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
   [ROOT/'r586/precise_grid.json',ROOT/'r573/incremental_source.json']+[ROOT/f'r{n}/refined_source.json' for n in d]},
  'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
  'bits':2048,'K_bits':456,'B_bits':472,'left':28258,'right':582,'h':'1/90','strip_half_width':old['strip_half_width'],
  'node_counts':counts,'selected_nodes':rows,'parts':parts,'repaired_overlap':st(repair),
  'weighted_component_radii':{k:st((h*arb(v)).rad(),180) for k,v in parts.items()},
  'retained_component_radii':{k:st(v.rad(),180) for k,v in components.items()},
  'reconstructed_old_finite_grid':st(repaired),'reconstructed_old_finite_radius':st(repaired.rad(),180),
  'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
  'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),'targeted_debit_keys':DEBITS,
  'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
  'raw_complete_radius':st(complete.rad(),180),
  'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
  'reverse_conversion_explicit_radius':raw['omitted_grid_difference_radius'],
  'mixed_new_right_K_bits':448,'all_missing_right_cutoff_differences_charged':True,
  'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'root_existence_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
 ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
 out['serialized_finite_radius']=st(arb(out['finite_grid']).rad(),180)
 out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
 out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
 print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','parts','finite_grid','complete_source','reconstructed_old_finite_grid','repaired_overlap')},indent=2),flush=True)
if __name__=='__main__':main()
