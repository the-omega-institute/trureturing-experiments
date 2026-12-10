"""Compare two independently implemented native source refinements.

This checks finite directed results and their saved provenance; it does
not prove infinite reconstruction or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
 assert v,k
 COUNT[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def main():
 ctx.prec=60000
 old,owner,level,review=[read(p) for p in ('r636/refined_source.json','r638/refined_source.json','r638/fixed_parent_level.json','r638/review/independent_right.json')]
 independent=review['source'];consumer=review['consumer']
 ck(owner['program_sha256']==sha('r638/historical_right_recovery.py'),'owner_producer_hash')
 ck(level['program_sha256']==owner['program_sha256'],'owner_consumer_hash')
 ck(level['source_sha256']==sha('r638/refined_source.json'),'owner_consumer_source_hash')
 ck(review['program_sha256']==sha('r638/review/independent_right.py'),'independent_program_hash')
 for d in (owner,review):
  for p,h in d['dependency_sha256'].items():ck(sha(p)==h,'dependency_hash_current')
 ck(independent['old_source_sha256']==owner['previous_source_sha256']==sha('r636/refined_source.json'),'same_previous_source')
 ck(independent['original_input_sha256']==owner['input_sha256'],'same_original_input')
 ck(review['review_derived_and_written_before_owner_read'],'independent_derivation_flag')
 orows={(v['stage'],v['j']):v for v in owner['selected_nodes']}
 irows={(v['stage'],v['j']):v for v in independent['selected_nodes']}
 ck(orows.keys()==irows.keys() and len(orows)==30,'all_thirty_actual_nodes_same_indices')
 for k,o in orows.items():
  i=irows[k];ck((o['old_bits'],o['new_bits'])==(i['old_bits'],i['new_bits']),'same_literal_cutoff_interval')
  x,y=arb(o['value']),arb(i['value'])
  ck(x.overlaps(y),'all_nodes_directed_overlap')
  ck(abs(x-y)<arb('1e-450'),'all_nodes_absolute_agreement')
 for k,v in owner['stages'].items():
  w=independent['stages'][k]
  ck((v['old_last_j'],v['last_j'],v['nodes'])==(w['old_last_j'],w['new_last_j'],w['nodes']),'same_minimal_complete_endpoints')
  ck(arb(v['complete_residual']).overlaps(arb(w['tail'])),'complete_residuals_overlap')
  ck(arb(v['complete_mean_coefficient']).overlaps(arb(w['mean'])) and arb(w['mean'])>0,'positive_mean_agreement')
  ck(arb(owner['parts'][k]).overlaps(arb(independent['parts'][k])),'signed_corrections_agree')
  ck(abs(arb(owner['parts'][k]))+arb(owner['error_components'][k])<arb(old['error_components'][k]),'new_block_tail_nested_in_old')
 for k in old['error_components']:
  if k not in owner['parts']:ck(owner['error_components'][k]==independent['error_components'][k]==old['error_components'][k],'all_twelve_untargeted_strings_byte_exact')
  else:ck(arb(owner['error_components'][k]).overlaps(arb(independent['error_components'][k])),'all_three_targeted_debits_overlap')
 for d in (owner,independent):
  ck(len(d['error_components'])==15 and all(arb(v)>0 for v in d['error_components'].values()),'fifteen_positive_debits')
  ck(d['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'same_reverse_conversion_radius')
  radius=sum((arb(v).upper() for v in d['error_components'].values()),arb(0))
  source=(arb(d['finite_grid'])+arb(0,radius.upper())).union(arb(d['complete_source']))
  ck(arb(d['raw_finite_radius'])>=arb(old['raw_finite_radius']),'inherited_raw_carrier_radius')
  ck(arb(old['complete_source']).contains(source),'full_union_nested_in_previous_source')
 for k in ('correction','finite_grid','analytic_radius','complete_source'):
  ck(arb(owner[k]).overlaps(arb(independent[k])),'complete_source_fields_overlap')
  ck(abs(arb(owner[k]).mid()-arb(independent[k]).mid())<arb('1e-400'),'complete_source_centers_agree')
 ck(level['sign']==consumer['sign']=='negative','same_negative_parent_sign')
 for o,i in zip(level['level_bounds'],consumer['level_bounds']):ck(arb(o).overlaps(arb(i)),'same_complete_parent_level_endpoints')
 for ok,ik in (('native_t_strip','native_t_band'),('V_strip','V_band'),('R_strip','R_band')):
  for o,i in zip(level[ok],consumer[ik]):ck(arb(o).overlaps(arb(i)),'same_native_band_endpoints')
 ck(arb(level['parent_straddle_log_window_lower']).overlaps(arb(consumer['parent_straddle_log_window_lower'])),'same_straddle_log_window')
 ck(arb(level['actual_negative_log_inverse_upper'])<arb(level['parent_straddle_log_window_lower']),'actual_negative_level_outside_straddle_window')
 ck(arb(level['R_strip'][1])<arb(48)/23,'actual_R_band_below_parent')
 ck(level['physical_denominator_digits']==consumer['physical_denominator_digits']==1459,'full_denominator_not_reduced_scale')
 ck(level['original_H_denominator_digits']==consumer['original_H_denominator_digits']==4094,'original_H_argument_denominator')
 # Universal algebra checked symbolically through exact coefficient identities.
 ck(2282*5317-11101*1093==1,'exact_native_parent_inverse_determinant')
 ck(48*180+23*107==11101 and 48*37+23*22==2282,'full_parent_chart_coefficients')
 ck(23*180+11*107==5317 and 23*37+11*22==1093,'full_inverse_chart_coefficients')
 ck(23*23-48*11==1,'phase_offset_determinant')
 for d in (level,consumer):
  ck(d['original_pair_excluded'] is False and d['physical_realization_verified'] is False and d['Lean_acceptance_claimed'] is False,'no_infinite_or_Lean_overclaim')
 out={'program_sha256':sha('r638/review/compare_and_cutoff.py'),
      'compared_sha256':{p:sha(p) for p in ('r638/refined_source.json','r638/fixed_parent_level.json','r638/review/independent_right.json')},
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
      'owner_review_all_thirty_nodes_agree':True,'infinite_realization_verified':False,'Lean_acceptance_claimed':False}
 (HERE/'compare_and_cutoff.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
