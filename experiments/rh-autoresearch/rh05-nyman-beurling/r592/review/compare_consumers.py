"""Compare independently saved consumers without equating their outer balls."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def interval(x):return arb(x[0]).union(arb(x[1]))
def rational(x):return Q(int(x[0]),int(x[1]))
def main():
 ctx.prec=22000
 d=read(HERE/'independent_consumed.json');o=read(ROOT/'r592/native_child.json')
 ck(d['program_sha256']==sha(HERE/'independent_physical.py'),'independent_consumer_current_program')
 ck(o['program_sha256']==sha(ROOT/'r592/native_child.py'),'owner_consumer_current_program')
 ck(d['owner_source_sha256']==o['source_sha256']==sha(ROOT/'r592/refined_source.json'),'both_consume_same_owner_source')
 ck(d['input_sha256']==o['input_sha256'],'same_original_input')
 ck(d['common_cf_length']==o['new_common_cf_length']==2794,'same_common_cf_length')
 ck(d['digits_after2794']==o['new_common_digits_after_2794']==[],'same_no_new_common_digit')
 ck(d['next_digit_range']==o['unresolved_next_digit_range']==[15,20],'same_next_digit_range')
 a,b=map(rational,d['physical']['root_band']);c,e=map(rational,o['original_root_band'])
 ck(max(a,c)<min(b,e),'physical_tubes_overlap')
 ck(a<=c<e<=b,'independent_outer_union_tube_contains_owner_tube')
 ck(interval(d['physical']['complete_source_gap_consumer']['new_gap']).overlaps(interval(o['complete_source_gap_barrier'])),'same_denominator_gap_formula_overlaps')
 df=d['stage2794_fan'];of=o['fixed_stage2794_fan']
 ck(interval(df['reciprocal_phase']).overlaps(interval(of['root_reciprocal_phase'])),'same_joint_reciprocal_phase')
 ck(of['first_strictly_negative_index'] is None and df['unresolved_samples']==['16','17','18','19','20'],'both_leave_first_negative_unacquired')
 for n,row in of['samples'].items():
  ir=df['samples'][n]
  ck(row['center']==ir['center'],'same_exact_physical_child')
  ck(int(row['q'])==int(ir['full_q']),'same_full_reduced_physical_denominator')
  ck(interval(row['F']).overlaps(interval(ir['F'])),'physical_child_height_balls_overlap')
  ck(interval(row['D']).overlaps(interval(ir['D'])),'physical_child_normalized_heights_overlap')
  ck(row['sign']==ir['sign'],'all_direct_child_signs_agree')
 ck(not o['original_pair_exclusion_claimed'] and not d['original_pair_exclusion_claimed'],'neither_claims_original_pair_exclusion')
 out={'scope':'independent comparison of complete serialized physical consumers; not Lean',
  'program_sha256':sha(Path(__file__)),'owner_consumer_sha256':sha(ROOT/'r592/native_child.json'),
  'independent_consumer_sha256':sha(HERE/'independent_consumed.json'),
  'original_pair_exclusion_claimed':False,'initial_width_interval_overlap_exit':1,
  'width_comparison_uses_exact_endpoint_inclusion':True,
  'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
