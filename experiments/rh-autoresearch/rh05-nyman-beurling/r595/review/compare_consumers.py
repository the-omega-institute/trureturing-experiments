"""Compare independent saved physical results and owner outer unions.

Comparisons use raw containment, exact rational geometry and overlapping
enclosures, without requiring equality of independently outer-unioned balls.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNTS[n]+=1
def iv(p):return arb(p[0]).union(arb(p[1]))
def rationals(p):return tuple(Q(int(x[0]),int(x[1])) for x in p)
def main():
 ctx.prec=22000
 owner=read(ROOT/'r595/native_child.json');raw=read(HERE/'independent_physical.json');consumed=read(HERE/'independent_consumed.json')
 source=read(ROOT/'r595/refined_source.json')
 ck(owner['program_sha256']==sha(ROOT/'r595/native_child.py'),'owner_consumer_program_identity')
 ck(owner['source_sha256']==sha(ROOT/'r595/refined_source.json'),'owner_source_identity')
 ck(consumed['owner_source_sha256']==sha(ROOT/'r595/refined_source.json'),'independent_consumed_same_owner_source')
 ck(raw['program_sha256']==consumed['program_sha256']==sha(HERE/'independent_physical.py'),'same_independent_consumer_program')
 ck(owner['input_sha256']==raw['input_sha256']==consumed['input_sha256']==source['input_sha256'],'same_original_input')
 ol,oh=rationals(owner['original_root_band']);rl,rh=rationals(raw['physical']['root_band']);cl,ch=rationals(consumed['physical']['root_band'])
 ck(max(ol,rl)<min(oh,rh),'independent_owner_raw_tubes_overlap')
 ck(cl<=ol<oh<=ch,'consumed_outer_tube_contains_owner_exact_tube')
 ck(cl<=rl<rh<=ch,'consumed_outer_tube_contains_independent_raw_tube')
 for d in (raw,consumed):
  ck(d['common_cf_length']==owner['new_common_cf_length']==2801,'same_common_cf_length')
  ck(d['digits_after2800']==owner['new_common_digits_after_2800']==[2],'same_new_common_digit')
  ck(d['next_digit_range']==owner['unresolved_next_digit_range']==[1,22],'same_unresolved_next_range')
  ds={r['stage']:r for r in d['physical']['centers']}
  for row in owner['centers']:
   alt=ds[row['stage']]
   ck(row['r']==alt['center'],'identical_exact_center')
   ck(row['q']==alt['q'] and row['qprev']==alt['qprev'],'identical_full_denominators')
   ck(row['epsilon']==alt['epsilon'] and row['digit']==alt['digit'],'identical_orientation_and_digit')
   for key in ('F','D','p'):ck(iv(row[key]).overlaps(iv(alt[key])),'center_readings_overlap')
   D,p=iv(alt['D']),iv(alt['p'])
   excluded=bool(D>0 or (D<0 and ((-D).log()+1-p<(arb(1)/4).log() or (-D).log()+1-p>(arb(3)/4).log())))
   ck(excluded,'each_acquired_center_middle_slab_excluded_with_correct_orientation')
  fan=d['stage2800_fan'];ownfan=owner['fixed_stage2800_fan']
  ck(fan['first_certified_negative_sample']==ownfan['first_strictly_negative_index']==3,'same_first_negative_index')
  ck(not fan['unresolved_samples'] and all(v['sign'] for v in ownfan['samples'].values()),'same_no_unresolved_integer_samples')
  ck(fan['uniform_negative_tail_acquired'] and iv(ownfan['uniform_negative_tail_upper'])<0,'same_uniform_negative_tail_certificate')
  ck(iv(fan['uniform_negative_tail_upper'])<0 and iv(ownfan['uniform_negative_tail_upper'])<0,'both_uniform_tail_upper_bounds_negative')
  ck(iv(fan['uniform_negative_normalized_height_floor'])>1 and iv(ownfan['uniform_negative_normalized_height_floor'])>1,'both_uniform_normalized_height_floors_above_one')
  ck(iv(fan['all_R_ge_two_gp_lower']).overlaps(iv(ownfan['all_R_ge_two_gp_lower'])),'same_uniform_derivative_lower_enclosure')
  if d is consumed:
   ck(iv(fan['uniform_negative_tail_upper']).upper()>=iv(ownfan['uniform_negative_tail_upper']).lower(),'consumed_outer_source_has_no_smaller_uniform_tail_upper')
   ck(iv(fan['uniform_negative_normalized_height_floor']).lower()<=iv(ownfan['uniform_negative_normalized_height_floor']).upper(),'consumed_outer_source_has_no_larger_height_floor')
  ck(fan['all_integer_center_slabs_excluded'] and ownfan['all_integer_negative_side_center_slabs_excluded'],'same_complete_integer_center_slab_screen')
  ck(fan['terminal_one_slab_excluded'],'terminal_one_center_height_excludes_slab')
  for n,row in ownfan['samples'].items():
   alt=fan['samples'][n]
   ck(row['center']==alt['center'] and row['q']==alt['full_q'],'same_exact_integer_child')
   ck(row['sign']==alt['sign'],'same_integer_child_sign')
   for key in ('F','D','p_negative'):ck(iv(row[key]).overlaps(iv(alt[key])),'integer_child_readings_overlap')
   ck(row['center_slab_excluded']==alt['center_slab_excluded'],'same_integer_child_slab_screen')
  ck(iv(d['physical']['complete_source_gap_consumer']['new_gap']).overlaps(iv(owner['complete_source_gap_barrier'])),'same_pair_gap_enclosures_overlap')
  ck(not d['original_pair_exclusion_claimed'] and not owner['original_pair_exclusion_claimed'],'no_original_pair_exclusion_claim')
 ck(not owner['Lean_verification_claimed'] and owner['verified_metric_delta']==0,'no_Lean_milestone_claim')
 out={'scope':'independent conditional source/physical comparison; no Lean acceptance',
  'program_sha256':sha(Path(__file__)),'owner_consumer_sha256':sha(ROOT/'r595/native_child.json'),
  'independent_raw_sha256':sha(HERE/'independent_physical.json'),'independent_consumed_sha256':sha(HERE/'independent_consumed.json'),
  'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values()),'pass':True,
  'outer_union_equality_required':False,'root_exclusion_claimed':False}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
