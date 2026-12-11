"""Compare sealed R595 acquisitions and certify the next finite functional.

Comparisons are finite Arb evidence, with unchanged physical proof obligations.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x,n=180):return x.str(n,more=True)
def ck(v,k):
 assert v,k
 C[k]+=1
def load(n,p):
 s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m)
 return m

def main():
 ctx.prec=60000
 own,src,level,ind,rev,old,prior=map(read,('r660/precise_R595.json','r660/refined_source.json',
  'r660/fixed_parent_level.json','r660/review/independent_reacquisition.json',
  'r660/review/independent_source.json','r595/refined_source.json','r659/refined_source.json'))
 ck(ind['owner_r660_outputs_read'] is False and rev['owner_r660_outputs_read'] is False,'independent_outputs_sealed')
 orows={r['j']:r for r in own['nodes']};irows={r['j']:r for r in ind['nodes']}
 oldrows={r['j']:r for r in old['selected_nodes']}
 ck(set(orows)==set(irows)==set(range(-26400,-26300)) and len(own['nodes'])==len(ind['nodes'])==100,'same_exact_100_original_nodes')
 worst=arb(0)
 for j,o in orows.items():
  i=irows[j];a,b=arb(o['unweighted_value']),arb(i['unweighted_value'])
  ck(o['coordinate']==i['coordinate']==str(Q(j,90)) and o['current_weight']==i['current_weight']=='1/360','literal_coordinates_and_weights_agree')
  ck(a.contains(b),'paired_node_contains_independent_scalar_node')
  ck(arb(oldrows[j]['value']).contains(a),'original_node_contains_outward_serialized_owner_node')
  ck(arb(oldrows[j]['value']).contains(b),'original_node_contains_independent_reacquisition')
  ck(abs(a-b)<arb('1e-650'),'all_independent_nodes_agree')
  worst=max(worst,abs(a-b).upper())
 ck(arb(own['correction']).contains(arb(ind['original_correction'])),'complete_functional_contains_independent_total')
 ck(own['inherited_factor']==src['replacement_current_weight']=='1/4','literal_quarter_component_factor')
 ck(src['new_indices_added']==src['new_signed_nodes']==0 and src['signed_added_block']=='0','no_new_signed_source_added')
 ck(not src['source_center_shift_is_a_physical_perturbation'],'precision_midpoint_shift_not_physical_perturbation')
 saved=read('r655/refined_source.json')['reconstructed_R630_parts']
 ck(len(saved)==28,'all_twenty_eight_actual_components')
 for k,v in saved.items():
  if k!='R595_correction':
   ck(src['reconstructed_R630_parts'][k]==rev['all_other_saved_components_byte_exact'][k]==v,'other_twenty_seven_component_strings_byte_exact')
 ck(arb(src['reconstructed_R630_parts']['R596_correction']).rad()/4<arb('1e-790'),'precise_R596_preserved')
 for k,v in prior['error_components'].items():
  ck(src['error_components'][k]==rev['source']['error_components'][k]==v,'all_twenty_analytic_strings_byte_exact')
 ck(src['reverse_conversion_explicit_radius']==rev['source']['reverse_conversion_explicit_radius']==prior['reverse_conversion_explicit_radius'],'reverse_conversion_allowance_retained')
 a,b=arb(src['finite_grid']),arb(rev['source']['finite_grid'])
 ck(a.overlaps(b) and abs(a.mid()-b.mid())<arb('1e-650'),'independent_complete_finite_centers_agree')
 ck(abs(a.rad()-b.rad())<arb('1e-300'),'independent_complete_finite_radii_agree')
 ck(arb(prior['complete_source']).contains(arb(src['complete_source'])),'serialized_complete_source_nested')
 reviewer=load('ind660_literal_owner','r660/review/reconstruct_source.py');exact=reviewer.consume(src)
 for key in ('parent_level_bounds',):
  for x,y in zip(exact[key],level[key]):ck(abs(arb(x)-arb(y))<arb('1e-460'),'literal_owner_physical_consumer_agrees')
  for x,y in zip(rev['consumer'][key],level[key]):ck(abs(arb(x)-arb(y))<arb('1e-460'),'separate_source_physical_consumer_agrees')
 ck(exact['parent_contains_zero'] and level['parent_level_contains_zero'] and not exact['parent_straddle_excluded'],'complete_conditional_parent_remains_unresolved')
 L,U=map(arb,exact['actual_V12_band'])
 ck(L<arb(4)/3<U,'same_two_root_band_still_crosses_parent')
 ck(level['parent_physical_denominator_digits']==1462 and level['parent_original_H_denominator_digits']==4097,'full_original_denominators')
 ck(not level['original_pair_excluded'] and not level['physical_realization_verified'] and not level['Lean_acceptance_claimed'],'honest_physical_and_Lean_ceiling')
 # A necessary best-case scalar condition, not a promise of actual sign.
 lo,hi=map(arb,level['parent_level_bounds']);theta=min(-lo,hi)/2
 parts={k:arb(v).rad()/4 for k,v in saved.items() if k!='R595_correction'}
 name,e=max(parts.items(),key=lambda kv:kv[1])
 ck(name=='R593_correction' and e>theta,'actual_next_finite_component_crosses_scalar_threshold')
 original=read('r593/refined_source.json')
 ck(original['old_K_bits']==416 and original['K_bits']==424 and original['h']=='1/90','actual_next_historical_integrands')
 ck(arb(saved[name]).contains(arb(original['correction'])),'next_component_is_same_saved_functional')
 banks=[]
 for stage,count in original['node_counts'].items():
  js=[r['j'] for r in original['selected_nodes'] if r['stage']==stage]
  ck(len(js)==count and js==list(range(min(js),max(js)+1)),'next_literal_contiguous_stage_indices')
  banks.append({'stage':stage,'first_j':min(js),'last_j':max(js),'nodes':count,
   'coordinate_spacing':'1/90','current_weight':'1/360','integrand':'K424' if stage=='new_left' else 'K424 minus K416'})
 ck(sum(x['nodes'] for x in banks)==642,'complete_next_642_node_functional')
 ck(e- theta>arb('3e-294'),'next_best_case_radius_excess_positive')
 remaining_analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
 # Independent scalar component replacement: |delta|+r<=e, d=e-r.
 # A strict new sign implies |m|+d>R-d. This is necessary only.
 counterexample={'m':'1','R':'5','e':'3','r':'0','delta':'0'}
 m,R,ee,rr,shift=map(Q,counterexample.values());d=ee-rr
 ck(abs(shift)+rr<=ee and d>(R-abs(m))/2 and abs(m+shift)<=R-d,'exact_counterexample_threshold_is_not_sufficient')
 out={'scope':'finite R595 comparison and concrete next component; physical bridge and Lean unverified',
  'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in
  ('r660/precise_R595.json','r660/refined_source.json','r660/fixed_parent_level.json',
  'r660/review/independent_reacquisition.json','r660/review/independent_source.json',
  'r660/review/reconstruct_source.py','r595/refined_source.json','r593/refined_source.json',
  'r655/refined_source.json','r659/refined_source.json')},
  'all_100_node_pairs_checked':True,'max_absolute_node_difference_bound':st(worst),
  'conditional_parent_level_bounds':level['parent_level_bounds'],'conditional_V12_band':exact['actual_V12_band'],
  'raw_finite_radius':src['raw_finite_radius'],'serialized_finite_radius':src['serialized_finite_radius'],
  'analytic_radius':st(remaining_analytic),'source_center_precision_shift':src['source_center_reconstruction_shift'],
  'next_component':name,'next_component_current_radius':st(e),'scalar_necessary_threshold':st(theta),
  'next_best_case_excess':st(e-theta),'next_original_K_bits':[416,424],'next_banks':banks,
  'next_functional_original_weight':'1/90','next_functional_current_factor':'1/4','next_nodes_acquired':0,
  'next_actual_signed_shift_unknown':True,'threshold_sufficient':False,
  'owner_cumulative_consumer_assertions':level['total_assertions'],
  'independent_acquisition_assertions':ind['total_assertions'],
  'independent_reconstruction_consumer_assertions':rev['total_assertions'],
  'fresh_literal_owner_consumer_assertions':dict(reviewer.COUNT),
  'fresh_literal_owner_consumer_total':sum(reviewer.COUNT.values()),
  'assertions':dict(C),'total_comparison_assertions':sum(C.values()),
  'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}
 (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('max_absolute_node_difference_bound','conditional_V12_band','raw_finite_radius',
  'serialized_finite_radius','analytic_radius','source_center_precision_shift','next_component_current_radius',
  'scalar_necessary_threshold','next_banks','total_comparison_assertions','fresh_literal_owner_consumer_total')},indent=2),flush=True)
if __name__=='__main__':main()
