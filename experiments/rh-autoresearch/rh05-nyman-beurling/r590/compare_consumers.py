"""Cross-check independent original-root consumers and next omission budget.

Finite directed evidence conditional on the retained analytic suppliers.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from flint import arb, ctx
import json,hashlib,sys
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def interval(v):return arb(v[0]).union(arb(v[1]))
def ab(v):v=Q(v);return arb(v.numerator)/v.denominator
def out(v):return v.str(110,more=True)
def main():
 ctx.prec=22000
 a=read(HERE/'native_child.json');b=read(HERE/'review/independent_consumed.json');p=b['physical'];s=read(HERE/'refined_source.json')
 for path,d in [(HERE/'native_child.py',a),(HERE/'review/independent_checks.py',b),(HERE/'refine_source.py',s)]:ck(d['program_sha256']==sha(path),'program_identity')
 ck(a['source_sha256']==b['refined_source_sha256']==sha(HERE/'refined_source.json'),'same_complete_source')
 al,ar=(Q(int(v[0]),int(v[1])) for v in a['original_root_band'])
 bl,br=(Q(int(v[0]),int(v[1])) for v in p['root_band'])
 ck(max(al,bl)<min(ar,br),'exact_original_root_tubes_intersect')
 endpoint_offset=max(abs(al-bl),abs(ar-br))/(ar-al)
 ck(endpoint_offset<Q(1,10**200),'endpoint_rounding_difference_below_1e_minus_200_of_width')
 ck(a['new_common_cf_length']==p['common_cf_length']==2792,'same_common_word_length')
 ck(a['new_common_digits_after_2787']==p['new_digits_after_2787']==[3,1,2,1,1],'same_new_common_digits')
 ck(a['unresolved_next_digit_range']==p['unresolved_next_digit_range']==[3,4],'same_unresolved_next_digit')
 for r in p['centers']:
  n=next(c for c in a['centers'] if c['stage']==r['stage'])
  ck(n['r']==r['center'] and n['q']==r['q'] and n['qprev']==r['qprev'],'same_full_reduced_physical_centers')
  for k in ('F','D','p'):ck(interval(n[k]).overlaps(interval(r[k])),'same_center_value_and_slope')
  ck(interval(n['u_root']).overlaps(interval(r['w_original_roots'])),'same_normalized_root_tube')
 x,y=a['fixed_phase_four'],p['phase_four']
 ck(x['center']==y['center'] and x['full_denominator']==y['full_q'],'same_fixed_phase_four_full_physical_point')
 ck(x['sign']==y['sign']==1 and interval(x['F_at_phase_four'])>0,'positive_fixed_center')
 ck(interval(x['F_at_phase_four']).overlaps(interval(y['F'])),'same_fixed_center_height')
 ck(x['branch']=='both_phase_lt_4' and y['branch']=='above_r4','same_strict_same_digit_branch')
 ck(interval(x['phase_original_roots'])<4 and interval(x['phase_original_roots'])>3,'same_reciprocal_phase_interval')
 ck(not a['original_root_exclusion_claimed'] and not p['original_pair_excluded'],'no_original_pair_exclusion')
 ck(interval(a['complete_source_gap_barrier']).overlaps(interval(p['complete_source_gap_consumer']['new_gap'])),'same_complete_source_gap_consumer')
 # Prospective budget only: no extra signed grid node is acquired here.
 old=read(ROOT/'r588/refined_source.json');a_input=read(ROOT/'r519/input.json')
 C2,C3=(ab(old['raw_prefix_bounds'][k]) for k in ('C2','C3'))
 aa=ab(Q(int(a_input['a_num']),int(a_input['a_den'])))
 n0=arb(2**400+1);t=(-arb(24626)/90).exp()
 ck(n0*t>3,'next_old_cutoff_tail_log_monotonicity')
 replacement=(C2+abs(aa)*C3/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 analytic=sum((arb(v).upper() for v in s['error_components'].values()),arb(0))
 inherited=arb(s['error_components']['omitted_r588_cutoff_increment'])
 prospective=analytic-inherited+replacement
 ck(replacement<arb('1e-252'),'next_remainder_target')
 ck(prospective<arb('1.105e-248'),'next_analytic_budget_target')
 result={'scope':'cross-comparison of finite conditional consumers; prospective next-node budget is not acquisition or Lean acceptance',
  'program_sha256':sha(Path(__file__)),'native_sha256':sha(HERE/'native_child.json'),
  'independent_sha256':sha(HERE/'review/independent_consumed.json'),'refined_source_sha256':sha(HERE/'refined_source.json'),
  'total_assertions':sum(COUNT.values()),'assertions':dict(COUNT),
  'first_comparison_exit':1,'first_failed_assertion':'exact_original_root_tube_endpoints_agree',
  'exact_endpoint_equality':a['original_root_band']==p['root_band'],
  'endpoint_offset_fraction_width':out(ab(endpoint_offset)),
  'native_assertions':a['total_assertions'],'independent_consume_assertions':b['total_assertions'],
  'fixed_phase_four_height':x['F_at_phase_four'],'fixed_phase_four_root_coordinates':x['u_original_roots'],
  'fixed_phase_four_reciprocal_phases':x['phase_original_roots'],
  'gap_barrier':a['complete_source_gap_barrier'],'last_center':{k:a['centers'][-1][k] for k in ('stage','digit','denominator_bits','alpha','F','D','p','u_root')},
  'unresolved_new_fan_n4_F':a['next_full_fan']['samples']['4']['F'],
  'inherited_r588_omission_fraction':out(inherited/analytic),
  'next_acquisition':{'same_K_bits':416,'same_B_bits':432,'same_left':25800,'same_h':'1/90',
    'signed_difference_K_bits':[400,408],'new_indices':[-24659,-24626],'nodes':34,
    'replacement_Abel_omission':out(replacement),'prospective_analytic_radius':out(prospective),
    'new_grid_nodes_already_computed':False},
  'original_pair_excluded':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
 (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
