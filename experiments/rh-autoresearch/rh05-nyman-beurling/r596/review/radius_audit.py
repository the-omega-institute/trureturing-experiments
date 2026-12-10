"""Finite-sum replacement identity and unacquired arithmetic-radius forecast.

No new source nodes, corrected centers, signs, digits or gap are acquired.
"""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import ast,hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def st(v):return v.str(160,more=True)
def main():
 ctx.prec=1536
 rounds=(588,590,591,592,593,594,595,596)
 ds={n:read(ROOT/f'r{n}/refined_source.json') for n in rounds}
 for last,n in zip(rounds,rounds[1:]):
  ck(ds[n]['old_source_sha256']==sha(ROOT/f'r{last}/refined_source.json'),'original_baseline_chain')
  ck(ds[n]['input_sha256']==ds[588]['input_sha256'],'literal_original_input_unchanged')
  ck(ds[n]['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'producer_program_identity')
  expected=arb(ds[last]['finite_grid'])+arb(ds[n]['correction'])
  ck(arb(ds[n]['finite_grid']).overlaps(expected),'sequential_finite_sum_identity_enclosures_overlap')
 ck(ds[590]['node_counts']=={'new_left':400,'signed_cutoff_difference':241},'R590_exact_partition')
 ck(ds[592]['node_counts']=={'new_left':100},'R592_exact_partition')
 ck((ds[590]['K_bits'],ds[590]['old_K_bits'],ds[590]['B_bits'],ds[590]['left'])==(416,408,432,25800),'R590_literal_source_parameters')
 ck((ds[592]['K_bits'],ds[592]['B_bits'],ds[592]['left'])==(416,432,25900),'R592_literal_source_parameters')
 def nodes(n,stage):
  rows=ds[n]['selected_nodes']
  if isinstance(rows,dict):
   # R590 retains selected samples; the pinned producer owns the full ranges.
   syntax=ast.parse((ROOT/f'r{n}/refine_source.py').read_text())
   assignments=[x for x in ast.walk(syntax) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='stages' for t in x.targets)]
   ck(len(assignments)==1,'unique_producer_stage_partition')
   stages=ast.literal_eval(assignments[0].value)
   spec=next(x for x in stages if x[0]==stage)
   return set(range(spec[1],spec[2]+1))
  return {int(r['j']) for r in rows if r.get('stage','new_left')==stage}
 oldleft=nodes(590,'new_left');laterleft=nodes(592,'new_left');oldchanges=nodes(590,'signed_cutoff_difference')
 ck(oldleft==set(range(-25800,-25400)),'R590_left_indices')
 ck(laterleft==set(range(-25900,-25800)),'R592_left_indices')
 ck(not oldleft&laterleft and oldleft|laterleft==set(range(-25900,-25400)),'exact_500_node_new_left_union')
 ck(oldchanges==set(range(-25400,-25159)),'exact_241_difference_nodes')
 ck(len(oldleft|laterleft)+len(oldchanges)==741,'exact_741_node_replacement')
 unchanged=(591,593,594,595,596)
 old_reordered=arb(ds[588]['finite_grid'])+arb(ds[590]['correction'])+arb(ds[592]['correction'])
 old_reordered+=sum((arb(ds[n]['correction']) for n in unchanged),arb(0))
 ck(old_reordered.overlaps(arb(ds[596]['finite_grid'])),'reordered_same_finite_sum_identity')
 preserved=sum((arb(ds[n]['correction']).rad().upper() for n in unchanged),arb(0))
 baseline=arb(ds[588]['finite_grid']).rad().upper()
 # Two proposed replacement correction balls, each with radius below 1e-280.
 hypothetical_new_radius=arb('2e-280')
 finite_floor=baseline+preserved+hypothetical_new_radius
 analytic=sum((arb(v).upper() for v in ds[596]['error_components'].values()),arb(0))
 forecast=finite_floor+analytic
 ck(finite_floor<arb('3.370345e-259'),'conditional_finite_radius_target')
 ck(forecast<arb('6.259937e-257'),'conditional_pre_serialization_complete_radius_target')
 ck((ds[596]['K_bits'],ds[596]['B_bits'],ds[596]['left'],ds[596]['right'],ds[596]['h'])==(432,448,26800,580,'1/90'),'unchanged_final_analytic_parameters')
 out={'scope':'unacquired 741-node arithmetic replacement identity and conditional radius forecast; no new signs or Lean',
  'program_sha256':sha(Path(__file__)),'current_source_sha256':sha(ROOT/'r596/refined_source.json'),
  'source_hashes':{str(n):sha(ROOT/f'r{n}/refined_source.json') for n in rounds},
  'finite_radii':{str(n):st(arb(ds[n]['finite_grid']).rad()) for n in rounds},
  'correction_radii':{str(n):st(arb(ds[n]['correction']).rad()) for n in rounds},
  'replacement':{'new_left':{'first':-25900,'last':-25401,'count':500,'K_bits':416},
    'same_phase_difference':{'first':-25400,'last':-25160,'count':241,'old_K_bits':408,'new_K_bits':416},
    'total_nodes':741,'proposed_minimum_precision_bits':1536},
  'retained_baseline':'R588 finite_grid','replaced_round_corrections':[590,592],
  'unchanged_round_corrections':list(unchanged),
  'retained_baseline_radius':st(baseline),'retained_other_correction_radius':st(preserved),
  'hypothetical_recomputed_total_radius_at_most':st(hypothetical_new_radius),
  'conditional_finite_radius_before_future_serialization':st(finite_floor),
  'unchanged_complete_analytic_radius':st(analytic),
  'conditional_complete_radius_before_future_serialization':st(forecast),
  'all_current_analytic_debits_preserved':ds[596]['error_components'],
  'future_arithmetic_condition_verified':False,'future_nodes_acquired':False,'future_midpoint_acquired':False,
  'future_signs_or_digits_predicted':False,'all_original_equations_and_literal_N_preserved':True,
  'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'radius_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('all_current_analytic_debits_preserved','source_hashes')},indent=2))
if __name__=='__main__':main()
