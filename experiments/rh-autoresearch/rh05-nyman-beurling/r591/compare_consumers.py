"""Compare finite conditional consumers, exact orientations and next budget."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNTS[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def iv(x):return arb(x[0]).union(arb(x[1]))
def point(x):return Q(int(x[0]),int(x[1]))
def st(x):return x.str(110,more=True)
def main():
 ctx.prec=22000
 a=read(HERE/'native_child.json');b=read(HERE/'review/independent_consumed.json');p=b['physical']
 s=read(HERE/'refined_source.json');ia=read(HERE/'review/independent_acquisition.json')
 screen=read(HERE/'review/independent_fan_consumed.json')
 for d,path in [(a,HERE/'native_child.py'),(b,HERE/'review/consume_serialized.py'),(s,HERE/'refine_source.py'),(screen,HERE/'review/independent_fan.py')]:ck(d['program_sha256']==sha(path),'producer_program_hash')
 ck(a['source_sha256']==b['owner_source_sha256']==sha(HERE/'refined_source.json'),'same_serialized_source')
 ck(b['new_node_evaluations']==0,'cached_consume_did_not_reacquire_nodes')
 for x,y in zip(s['selected_nodes'],ia['signed_nodes'],strict=True):
  ck(x['j']==y['j'],'same_phase_grid_index')
  ck(arb(x['value']).contains(arb(y['flattened_difference'])),'scalar_ball_contains_independent_flattened_ball')
 ck(arb(s['correction']).contains(arb(ia['correction'])),'whole_correction_crosschecked')
 for k,v in ia['error_components'].items():ck(arb(s['error_components'][k]).overlaps(iv(v)),'all_serialized_debits_overlap')
 al,ar=map(point,a['original_root_band']);bl,br=map(point,p['root_band'])
 ck(max(al,bl)<min(ar,br),'exact_rational_tubes_intersect')
 offset=max(abs(al-bl),abs(ar-br))/(ar-al)
 ck(offset<Q(1,10**190),'endpoint_rounding_difference_below_1e_minus_190_of_width')
 ck(a['new_common_cf_length']==p['common_cf_length']==2794,'same_common_word_length')
 ck(a['new_common_digits_after_2792']==p['new_digits_after_2787'][5:]==[3,1],'same_two_new_digits')
 ck(a['unresolved_next_digit_range']==p['unresolved_next_digit_range']==[11,35],'same_next_unresolved_digit')
 ck(iv(a['complete_source_gap_barrier']).overlaps(iv(p['complete_source_gap_consumer']['new_gap'])),'same_latest_gap_bound')
 fixed=a['fixed_stage2792'];other=b['stage2792_fan']
 ck(fixed['r']==other['cut'] and fixed['q']==other['q'] and fixed['qprev']==other['qprev'],'same_original_even_cut')
 for n,r in fixed['samples'].items():
  rr=other['samples'][n]
  ck(r['sign']==rr['sign'],'all_six_child_signs_agree')
  ck(iv(r['F']).overlaps(iv(rr['F'])),'all_six_child_values_overlap')
 ck(fixed['first_strictly_negative_sample']==screen['first_negative_index']==4,'same_first_strict_negative_index')
 ck(screen['all_n_ge_one_slab_excluded'] and screen['terminal_one_slab_excluded'],'complete_fixed_even_fan_slab_screen')
 last=next(c for c in a['centers'] if c['stage']==2794);four=fixed['samples']['4']
 ck(last['r']==four['center'] and last['q']==four['q'],'terminal_one_is_same_physical_fourth_child')
 ck(int(last['q'])==4*int(fixed['q'])+int(fixed['qprev']),'terminal_one_full_denominator_identity')
 ck(int(last['qprev'])==3*int(fixed['q'])+int(fixed['qprev']),'terminal_one_preceding_denominator_identity')
 ck(last['epsilon']==1 and iv(last['p'])>0 and iv(four['negative_side_p'])<0,'opposite_orientations_at_same_center')
 ck(al>point(last['r']) and br>point(last['r']),'whole_both_root_tubes_on_positive_side')
 ck(iv(last['D']).overlaps(iv(four['D'])) and iv(last['D'])<-1,'same_negative_physical_center_height')
 C=(2*arb.pi()).log()-arb.const_euler()-1
 ck((iv(last['p'])+iv(four['negative_side_p'])+2*C).contains(0),'slope_enclosures_compatible_with_exact_side_flip')
 ck(not a['original_root_exclusion_claimed'] and not p['original_pair_excluded'] and not screen['original_pair_exclusion_claimed'],'no_original_pair_exclusion_claim')
 # Prospective next acquisition: parameters unchanged except 100 left nodes.
 spec=importlib.util.spec_from_file_location('r591_budget',ROOT/'r563/denominator_discrepancy.py')
 disc=importlib.util.module_from_spec(spec);spec.loader.exec_module(disc)
 inp=read(ROOT/'r519/input.json');x=Q(int(inp['A']),int(inp['S']));aa=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 bk=disc.budget(x,2**416);tl=(-arb(25900)/90).exp();mu=arb(1)/(6*arb(x.denominator)**2)
 left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(aa)*ab(bk['C3'])*tl**3/18
 analytic=sum((arb(v).upper() for v in s['error_components'].values()),arb(0))
 prospective=sum((arb(v).upper() for k,v in s['error_components'].items() if k!='left'),arb(0))+left.upper()
 print('prospective_next_analytic_radius',st(prospective),flush=True)
 ck(prospective<arb('2.808e-249'),'next_hundred_left_nodes_analytic_budget')
 ck(left<arb(s['error_components']['left']),'next_left_budget_smaller')
 out={'scope':'finite conditional consumer comparison and prospective budget; no Lean or original-pair exclusion',
  'program_sha256':sha(Path(__file__)),'native_sha256':sha(HERE/'native_child.json'),
  'independent_sha256':sha(HERE/'review/independent_consumed.json'),'source_sha256':sha(HERE/'refined_source.json'),
  'initial_comparison_schema_exit':1,'corrected_debit_schema':'serialized lower-upper endpoint pair',
  'endpoint_offset_fraction_width':st(ab(offset)),'fourth_child_F':four['F'],
  'new_digits_after2792':[3,1],'next_digit_range':[11,35],
  'gap_barrier':a['complete_source_gap_barrier'],'complete_fixed2792_fan_screen':True,
  'same_physical_center_opposite_orientation':True,'original_pair_excluded':False,
  'native_initial_optional_crossing_candidate_failed':not a['next_full_fan']['candidate_bracket_check']['initial_ratio_candidate_certified'],
  'next_acquisition':{'new_left_nodes':100,'new_indices':[-25900,-25801],
   'unchanged_K_bits':416,'unchanged_B_bits':432,'unchanged_h':'1/90',
   'initial_prospective_target_check_exit':1,'rejected_rounded_target':'2.807e-249',
   'prospective_left_debit':st(left),'prospective_total_analytic_radius':st(prospective),
   'current_left_fraction':st(arb(s['error_components']['left'])/analytic),
   'nodes_acquired':False,'sign_or_digit_resolution_guaranteed':False},
  'total_assertions':sum(COUNTS.values()),'assertions':dict(COUNTS)}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
