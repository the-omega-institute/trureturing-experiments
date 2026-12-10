"""Compare completed owner output with the independently saved scalar output.

Only finite arithmetic is checked; infinite suppliers and physical bridges stay conditional.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROUND=HERE.parent;ROOT=ROUND.parent;COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ball(v):return arb(v[0]).union(arb(v[1]))
def st(v,n=120):return v.str(n,more=True)
def b(x):x=Q(x);return arb(x.numerator)/x.denominator

def main():
 ctx.prec=22000
 own=read(ROUND/'refined_source.json');ind=read(HERE/'independent_source.json')
 op=read(ROUND/'native_child.json');ip=read(HERE/'independent_physical.json')
 old=read(ROOT/'r604/refined_source.json')
 ck(own['program_sha256']==sha(ROUND/'refine_source.py'),'owner_current_source_identity')
 ck(ind['program_sha256']==sha(HERE/'independent_acquisition.py'),'independent_current_source_identity')
 ck(op['program_sha256']==sha(ROUND/'native_child.py') and op['source_sha256']==sha(ROUND/'refined_source.json'),'owner_physical_identity')
 ck(ip['program_sha256']==sha(HERE/'independent_acquisition.py') and ip['source_sha256']==sha(HERE/'independent_source.json'),'independent_physical_identity')
 ck(not ind['owner_r605_read'] and not ip['owner_r605_read'],'independent_results_saved_before_owner_read')
 ck(own['input_sha256']==ind['input_sha256']==sha(ROOT/'r519/input.json'),'one_input')
 ck(own['old_source_sha256']==ind['old_source_sha256']==sha(ROOT/'r604/refined_source.json'),'one_prior_source')
 ck((own['K_bits'],own['B_bits'],own['left'],own['right'],own['h'],own['strip_half_width'])==
    (448,464,27858,580,'1/90','3*pi/8'),'same_grid')
 ck(own['resumed_node_count']==600 and own['resumed_node_producer_sha256']=='f98f4557bd90a8436dbfbc504c228a5edd606fbfd5e83b70dc4bddec75695881','recorded_checkpoint_identity_and_count')
 mapping={'new_left':'new_left','new_cutoff':'new_cutoff','recover_r588':'recover400_408','recover_r590':'recover408_416',
          'recover_r593':'recover416_424','recover_r596':'recover424_432','recover_r602':'recover432_440'}
 ir={(r['stage'],r['j']):r for r in ind['rows']};seen=set();cached=0
 for index,row in enumerate(own['selected_nodes']):
  key=(mapping[row['stage']],row['j']);ck(key in ir and key not in seen,'same_distinct_node_key');seen.add(key)
  v=arb(row['value']);w=arb(ir[key]['value']);ck(w.contains(v),'independent_scalar_contains_owner_node')
  ck(v.rad()<arb('1e-300'),'owner_node_radius_target')
  if index<own['resumed_node_count']:cached+=1
 ck(len(seen)==795==len(ir),'all_795_nodes_present')
 ck(own['assertions']['resumed_finite_node_radius']==600 and own['assertions']['finite_node_radius']==195,'recorded_resume_and_fresh_execution_counts')
 ck(cached==600,'all_600_resumed_nodes_independently_checked')
 for key,val in own['parts'].items():
  ck(arb(ind['parts'][mapping[key]]).contains(arb(val)),'independent_scalar_contains_owner_part')
  ck((arb(val)/90).rad()<arb('1e-300'),'all_weighted_part_radius_targets')
 ck(arb(ind['correction']).contains(arb(own['correction'])),'independent_correction_contains_owner')
 ck(set(own['error_components'])==set(ind['error_components']) and len(own['error_components'])==11,'same_eleven_debits')
 for key,val in own['error_components'].items():
  ck(arb(val).overlaps(arb(ind['error_components'][key])),'corresponding_analytic_components_overlap')
  if key not in own['targeted_debit_keys'] and key in old['error_components']:
   ck(val==old['error_components'][key],'untargeted_old_debit_string_retained')
 ck(own['reverse_conversion_debit_already_in_baseline']==old['reverse_conversion_debit_already_in_baseline'],'finite_reverse_conversion_retained')
 ck(arb(ind['finite_grid']).overlaps(arb(own['finite_grid'])) and arb(ind['complete_source']).overlaps(arb(own['complete_source'])),'final_source_balls_overlap')
 for src,ph in [(own,op),(ind,ip)]:
  analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
  union=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
  radius=ph['complete_source_radius'] if src is own else ph['source_radius']
  ck(ball(radius).overlaps(union.rad()),'physical_source_outer_union_reproduced')
 ck(op['new_common_cf_length']==ip['common_cf_length']==2815 and
    op['new_common_digits_after_2811']==ip['new_common_digits_after2811']==[18,1,1,1] and
    op['unresolved_next_digit_range']==ip['next_digit_range']==[20,24],'same_complete_common_word')
 lo,hi=(Q(*map(int,v)) for v in op['original_root_band']);il,ih=(Q(*map(int,v)) for v in ip['original_root_band'])
 ck(max(lo,il)<min(hi,ih),'exact_original_root_bands_overlap')
 centers={c['stage']:c for c in ip['centers']}
 for c in op['centers']:
  d=centers[c['stage']]
  ck((c['r'],c['q'],c['qprev'],c['epsilon'])==(d['r'],d['q'],d['qprev'],d['epsilon']),'same_full_rational_center_orientation')
  ck(ball(c['F']).overlaps(ball(d['F'])) and ball(c['D']).overlaps(ball(d['D'])),'same_center_height_and_scaled_height')
 ck(op['centers'][0]['stage']==2811 and op['centers'][0]['epsilon']==-1,'actual_odd_parent_orientation')
 for n,row in op['stage2811_joint_branch']['samples'].items():
  d=ip['stage2811_children'][n]
  ck(row['center']==d['center'] and row['q']==d['q'] and row['sign']==d['sign'],'same_actual_odd_child_sign_and_denominator')
  ck(ball(row['F']).overlaps(ball(d['F'])),'same_actual_child_height')
 ck(ball(op['complete_source_gap_barrier']).overlaps(ball(ip['complete_source_gap_barrier'])) and
    op['gap_barrier_full_denominator']==ip['gap_barrier_full_denominator'],'same_actual_denominator_gap_barrier')
 ck(not own['original_pair_exclusion_claimed'] and not op['original_pair_exclusion_claimed'],'no_original_pair_exclusion_claim')
 # The future telescoping replacement retains a finite conversion allowance
 # in the R586 baseline AND the independent K367-to-K400 omitted increment.
 r586=read(ROOT/'r586/precise_grid.json');r573=read(ROOT/'r573/incremental_source.json')
 ck((r586['K_bits'],r586['retained_K_bits'],r586['new_difference_nodes'],r586['left'],r573['K_bits'],r573['split'])==
    (367,368,505,22804,400,-22300),'two_finite_differences_share_exact_505_nodes')
 ck(arb(r586['omitted_grid_difference_radius']).overlaps(arb(own['reverse_conversion_debit_already_in_baseline'])) and
    own['error_components']['omitted_increment']==old['error_components']['omitted_increment'],'both_distinct_conversion_omission_locations_retained')
 out={'scope':'independent finite comparison after independently saved acquisition; not Lean',
      'program_sha256':sha(Path(__file__)),'owner_source_sha256':sha(ROUND/'refined_source.json'),'independent_source_sha256':sha(HERE/'independent_source.json'),
      'owner_physical_sha256':sha(ROUND/'native_child.json'),'independent_physical_sha256':sha(HERE/'independent_physical.json'),
      'owner_source_assertions':own['total_assertions'],'independent_source_assertions':ind['source_total_assertions'],
      'owner_physical_assertions':op['total_assertions'],'independent_source_and_physical_assertions':ip['total_assertions'],
      'owner_finite_midpoint_minus_independent':st(arb(own['finite_grid']).mid()-arb(ind['finite_grid']).mid()),
      'owner_band_endpoint_difference':{'lower':st(b(lo-il)),'upper':st(b(hi-ih))},
      'all_795_owner_nodes_contained_in_independent_scalar_balls':True,'resumed_nodes_independently_checked':600,
      'future_505_replacement_required_allowances':{'finite_baseline_reverse_conversion':r586['omitted_grid_difference_radius'],
          'analytic_original_cutoff_omission':own['error_components']['omitted_increment'],
          'these_are_distinct_obligations_despite_equal_numeric_bound':True},
      'rejects':[],'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'owner_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
