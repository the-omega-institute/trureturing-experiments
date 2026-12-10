"""Cross-check independently reconstructed original physical consumers."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def rd(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
COUNT=Counter()
def ck(x,n):assert x,n;COUNT[n]+=1
def union(vals):return arb(vals[0]).union(arb(vals[1]))
def qp(p):return Q(int(p[0]),int(p[1]))
def main():
 ctx.prec=22000
 own=rd(HERE/'independent_consumed.json');prod=rd(ROOT/'r590/native_child.json')
 ck(own['program_sha256']==sha(HERE/'independent_checks.py'),'independent_program_digest')
 ck(prod['program_sha256']==sha(ROOT/'r590/native_child.py'),'producer_consumer_program_digest')
 ck(own['refined_source_sha256']==prod['source_sha256']==sha(ROOT/'r590/refined_source.json'),'same_refined_source')
 ck(own['input_sha256']==prod['input_sha256']==sha(ROOT/'r519/input.json'),'same_literal_original_input')
 phys=own['physical']
 a,b=map(qp,phys['root_band']);c,d=map(qp,prod['original_root_band'])
 ck(max(a,c)<min(b,d),'exact_original_root_tubes_overlap')
 ck(max(abs(a-c),abs(b-d))<Q(1,10**200)*(d-c),'endpoint_discrepancy_below_1e_minus_200_of_width')
 ck(phys['common_cf_length']==prod['new_common_cf_length']==2792,'common_length')
 ck(phys['new_digits_after_2787']==prod['new_common_digits_after_2787']==[3,1,2,1,1],'all_new_common_digits')
 ck(phys['unresolved_next_digit_range']==prod['unresolved_next_digit_range']==[3,4],'unresolved_next_digit_range')
 ck(union(phys['root_width']).overlaps(union(prod['band_width'])),'width_enclosures_overlap')
 ck(union(phys['contraction_from_r588']).overlaps(union(prod['contraction'])),'contraction_enclosures_overlap')
 ck(union(phys['source_radius']).overlaps(union(prod['complete_source_radius'])),'source_radius_enclosures_overlap')
 for row in phys['centers']:
  pr=next(x for x in prod['centers'] if x['stage']==row['stage'])
  ck(row['q']==pr['q'] and row['qprev']==pr['qprev'],'same_full_physical_denominators')
  ck(row['center']==pr['r'],'same_exact_physical_center')
  for key,pkey in [('F','F'),('D','D'),('p','p'),('alpha','alpha'),('w_original_roots','u_root')]:
   ck(union(row[key]).overlaps(union(pr[pkey])),'center_enclosures_overlap')
 own4=phys['phase_four'];pr4=prod['fixed_phase_four']
 ck(own4['center']==pr4['center'] and own4['full_q']==pr4['full_denominator'],'phase_four_exact_physical_center_and_denominator')
 ck(own4['full_q_bits']==pr4['full_denominator_bits']==4776,'phase_four_full_denominator_bits')
 ck(own4['sign']==pr4['sign']==1 and union(own4['F'])>0 and union(pr4['F_at_phase_four'])>0,'phase_four_positive_sign')
 ck(union(own4['F']).overlaps(union(pr4['F_at_phase_four'])),'phase_four_physical_height_enclosures_overlap')
 ck(union(own4['r4_ball']).overlaps(union(pr4['normalized_center'])),'phase_four_normalized_center')
 ck(union(own4['u_original_roots']).overlaps(union(pr4['u_original_roots'])),'phase_four_same_actual_root_coordinates')
 ck(union(own4['reciprocal_phase_original_roots']).overlaps(union(pr4['phase_original_roots'])),'phase_four_same_actual_reciprocal_coordinates')
 ck(union(own4['u_original_roots'])>union(own4['r4_ball']) and union(pr4['phase_original_roots'])<4,'whole_tube_excludes_phase_four_and_ties')
 ck(own4['branch']=='above_r4' and pr4['branch']=='both_phase_lt_4','equivalent_surviving_branch')
 gap=phys['complete_source_gap_consumer']
 ck(gap['q_latest']==prod['gap_barrier_full_denominator'],'same_gap_full_denominator')
 ck(gap['latest_stage']==prod['gap_barrier_common_stage']==2792,'same_gap_stage')
 ck(union(gap['new_gap']).overlaps(union(prod['complete_source_gap_barrier'])),'same_gap_barrier')
 ck(union(gap['new_gap'])>arb('1.06844318e4070'),'directed_rounded_gap_barrier')
 ck(not phys['original_pair_excluded'] and not prod['original_root_exclusion_claimed'],'original_pair_unresolved')
 out={'scope':'cross-comparison of conditional original physical suppliers; not Lean',
 'program_sha256':sha(Path(__file__)),'independent_result_sha256':sha(HERE/'independent_consumed.json'),
 'producer_result_sha256':sha(ROOT/'r590/native_child.json'),
 'checks':dict(COUNT),'total_assertions':sum(COUNT.values()),'all_comparisons_passed':True,
 'exact_endpoint_equality':a==c and b==d,
 'left_endpoint_offset_fraction_width_upper':'1e-200',
 'first_comparison_exit':1,'first_comparison_failed_assertion':'exact_original_root_tube_endpoints_match',
 'reason_exact_equality_not_required':'independent rounded interval reconstructions; exact rational overlap verified',
 'original_pair_exclusion_claimed':False}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
