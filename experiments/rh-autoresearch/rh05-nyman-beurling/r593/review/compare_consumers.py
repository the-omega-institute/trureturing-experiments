"""Compare independently saved and owner-serialized physical consumers.

Outer unions need not be equal. Exact rational geometry, signs and
containment are checked at their mathematically appropriate strength.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNTS[n]+=1
def interval(p):return arb(p[0]).union(arb(p[1]))
def rationals(p):return tuple(Q(int(x[0]),int(x[1])) for x in p)
def main():
 ctx.prec=22000
 owner=read(ROOT/'r593/native_child.json');raw=read(HERE/'independent_physical.json');consumed=read(HERE/'independent_consumed.json')
 source=read(ROOT/'r593/refined_source.json')
 ck(owner['program_sha256']==sha(ROOT/'r593/native_child.py'),'owner_consumer_program_identity')
 ck(owner['source_sha256']==sha(ROOT/'r593/refined_source.json'),'owner_source_identity')
 ck(consumed['owner_source_sha256']==sha(ROOT/'r593/refined_source.json'),'independent_consumed_same_owner_source')
 ck(raw['program_sha256']==consumed['program_sha256']==sha(HERE/'independent_physical.py'),'same_independent_consumer_program')
 ck(owner['input_sha256']==raw['input_sha256']==consumed['input_sha256']==source['input_sha256'],'same_original_input')
 ol,oh=rationals(owner['original_root_band']);rl,rh=rationals(raw['physical']['root_band']);cl,ch=rationals(consumed['physical']['root_band'])
 ck(max(ol,rl)<min(oh,rh),'independent_owner_raw_root_tubes_overlap')
 ck(cl<=ol<oh<=ch,'consumed_outer_tube_contains_owner_exact_root_tube')
 ck(cl<=rl<rh<=ch,'consumed_outer_tube_contains_independent_raw_tube')
 for d in (raw,consumed):
  ck(d['common_cf_length']==owner['new_common_cf_length']==2799,'same_common_cf_length')
  ck(d['digits_after2794']==owner['new_common_digits_after_2794']==[17,2,2,1,1],'same_five_new_digits')
  ck(d['next_digit_range']==owner['unresolved_next_digit_range']==[1,4],'same_unresolved_next_range')
  ds={r['stage']:r for r in d['physical']['centers']}
  for row in owner['centers']:
   alt=ds[row['stage']]
   ck(row['r']==alt['center'],'identical_exact_center')
   ck(row['q']==alt['q'] and row['qprev']==alt['qprev'],'identical_full_denominators')
   ck(row['epsilon']==alt['epsilon'] and row['digit']==alt['digit'],'identical_orientation_and_digit')
   for key in ('F','D','p'):ck(interval(row[key]).overlaps(interval(alt[key])),'physical_center_readings_overlap')
   ck(row['center_slab_excluded']==alt['middle_slab_excluded'],'same_center_slab_screen')
  ck(d['stage2794_fan']['first_negative_index']==owner['fixed_stage2794_fan']['first_strictly_negative_index']==18,'same_first_negative_integer_index')
  ck(d['stage2794_fan']['all_integer_first_fan_middle_slabs_excluded'] and owner['fixed_stage2794_fan']['all_integer_negative_side_center_slabs_excluded'],'same_complete_integer_fan_slab_screen')
  ck(d['stage2794_fan']['terminal_one_slab_excluded'] and owner['fixed_stage2794_fan']['terminal_one_negative_side_slab_excluded'],'same_terminal_one_slab_screen')
  for n,row in owner['fixed_stage2794_fan']['samples'].items():
   alt=d['stage2794_fan']['samples'][n]
   ck(row['center']==alt['center'] and row['q']==alt['full_q'],'same_exact_fan_sample')
   ck(row['sign']==alt['sign'],'same_fan_sample_sign')
   ck(interval(row['F']).overlaps(interval(alt['F'])),'fan_sample_physical_readings_overlap')
  ck(interval(d['physical']['complete_source_gap_consumer']['new_gap']).overlaps(interval(owner['complete_source_gap_barrier'])),'same_pair_gap_enclosures_overlap')
  ck(not d['original_pair_exclusion_claimed'] and not owner['original_pair_exclusion_claimed'],'no_original_pair_exclusion_claim')
 ck(not owner['Lean_verification_claimed'] and owner['verified_metric_delta']==0,'no_Lean_milestone_claim')
 out={'scope':'bounded independent consumer comparison; conditional analytic suppliers and no Lean acceptance',
  'program_sha256':sha(Path(__file__)),'owner_consumer_sha256':sha(ROOT/'r593/native_child.json'),
  'independent_raw_sha256':sha(HERE/'independent_physical.json'),
  'independent_consumed_sha256':sha(HERE/'independent_consumed.json'),
  'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values()),'pass':True,
  'outer_union_equality_required':False,'root_exclusion_claimed':False}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
