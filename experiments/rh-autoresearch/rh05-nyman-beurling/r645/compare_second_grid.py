"""Compare completed independent second-grid and physical consumers.

Finite interval checks do not verify infinite physical realization or Lean.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys,math
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
COUNTS=Counter()
def read(p):return json.loads((HERE/p).read_text())
def sha(p):return hashlib.sha256((HERE/p).read_bytes()).hexdigest()
def ck(v,label):
 assert v,label
 COUNTS[label]+=1

def main():
 ctx.prec=60000
 inp=json.loads((HERE.parent/'r519/input.json').read_text())
 ck(math.gcd(int(inp['A']),int(inp['S']))==1 and 0<int(inp['A'])<int(inp['S']),
    'actual_phase_reduced_for_exact_rational_mean')
 src,owner,pre,review=[read(p) for p in ('refined_source.json','fixed_parent_level.json',
                         'review/second_grid_independent.json','review/review_second_source.json')]
 for obj,path in ((src,'second_interlaced_source.py'),(owner,'second_interlaced_source.py'),
                  (pre,'review/second_grid_independent.py'),(review,'review/review_second_source.py')):
  ck(obj['program_sha256']==sha(path),'executed_program_binding')
 ck(pre['owner_r645_artifacts_read'] is False,'independent_math_preceded_owner_results')
 ck(src['new_signed_nodes']==61488 and len(src['block_sha256'])==121,'complete_native_second_odd_bank')
 ck(len(review['samples'])==363,'all_saved_native_samples_independently_checked')
 ck(set(src['error_components'])==set(pre['error_components']) and len(src['error_components'])==20,
    'all_twenty_distinct_analytic_obligations')
 for key in src['error_components']:
  ck(arb(src['error_components'][key]).overlaps(arb(pre['error_components'][key])),
     'independent_analytic_component_agrees')
 ck(arb(src['analytic_radius']).overlaps(arb(pre['analytic_radius'])),'complete_analytic_radius_agrees')
 ck(owner['source_sha256']==review['source_sha256']==sha('refined_source.json'),'same_actual_completed_source')
 ck(review['owner_consumer_sha256']==sha('fixed_parent_level.json'),'independent_consumer_bound_to_owner')
 for field in ('same_T0_parent_level_bounds','actual_T_band'):
  for a,b in zip(owner[field],review[field]):ck(arb(a).overlaps(arb(b)),'independent_physical_consumer_agrees')
 ck(arb(owner['parent_straddle_log_window_lower']).overlaps(arb(review['parent_straddle_log_window_lower'])),
    'complete_straddle_window_agrees')
 for field in ('parent_T','parent_native_w','parent_physical_denominator_digits','parent_H_denominator_digits'):
  ck(owner[field]==review[field],'same_original_physical_parent')
 ck(owner['parent_endpoint_root_excluded']==review['parent_endpoint_excluded'],'same_endpoint_decision')
 ck(owner['parent_straddle_excluded']==review['parent_straddle_excluded'],'same_straddle_decision')
 ck(src['old_coarse_complete_source_unioned_into_fine'] is False,'obsolete_coarse_source_not_reintroduced')
 ck(src['full_infinite_source_tail_retained'] is True,'full_infinite_source_tail_retained')
 for obj in (src,owner,review):
  for field in ('physical_realization_verified','Lean_acceptance_claimed'):
   ck(obj[field] is False,'honest_unverified_infinite_and_formal_boundary')
 for field in ('original_pair_excluded','fixed_T0_changed','literal_N_changed'):
  ck(owner[field] is False,'unchanged_original_objects_and_no_pair_exclusion')
 # Outward display rules use exact rational decimal thresholds, not binary floats.
 f0,f1=map(arb,owner['same_T0_parent_level_bounds'])
 t0,t1=map(arb,owner['actual_T_band'])
 ck(f0<f1 and arb('2.47283410424860')<t0<t1<arb('2.47752168533030'),
    'strict_outward_inherited_T_cell')
 ck(arb('-5.73989347141800e-290')<f0<f1<arb('-1.19893402642826e-291'),
    'printed_parent_bounds_strictly_outward_and_negative')
 ck(arb('2.47374524595095')<t0<t1<arb('2.47660874591955'),
    'printed_original_root_T_band_strictly_outward')
 ck(owner['parent_level_separated'] is True and review['parent_sign']==-1,
    'independent_strict_negative_parent')
 ck(owner['parent_endpoint_root_excluded'] is True and owner['parent_straddle_excluded'] is True,
    'conditional_parent_endpoint_and_straddle_excluded')
 # The contour estimate uses a total two-horizontal-line L1 budget.
 boundary=5/(6*(3*arb.pi()/8).cos()**3)
 ck(boundary<24,'uniform_integrated_boundary_budget')
 out={'program_sha256':sha('compare_second_grid.py'),
      'input_sha256':{p:sha(p) for p in ('refined_source.json','fixed_parent_level.json',
                'review/second_grid_independent.json','review/review_second_source.json')},
      'same_T0_parent_level_bounds':owner['same_T0_parent_level_bounds'],
      'actual_T_band':owner['actual_T_band'],
      'conditional_parent_sign':review['parent_sign'],
      'parent_straddle_excluded':owner['parent_straddle_excluded'],
      'analytic_radius':src['analytic_radius'],'two_line_L1_bound':boundary.str(100,more=True),
      'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
      'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('total_assertions','conditional_parent_sign','parent_straddle_excluded')},indent=2))

if __name__=='__main__':main()
