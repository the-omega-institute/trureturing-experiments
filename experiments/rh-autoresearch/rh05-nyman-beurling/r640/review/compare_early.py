"""Compare independent finite acquisitions and bound the fixed-allowance method.

The scalar-enclosure limitation says nothing about the actual sign of F.
Infinite reconstruction and Lean/kernel acceptance remain unverified.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
 assert v,k
 COUNT[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def agree(x,y,key,relative_digits=140):
 a,b=arb(x),arb(y)
 ck(a.overlaps(b),key+'_overlap')
 ck(abs(a-b)<max(arb('1e-450'),max(abs(a),abs(b))*arb(10)**(-relative_digits)),key+'_absolute_or_relative_agreement')
def main():
 ctx.prec=60000
 src=rd('r640/refined_source.json');out=rd('r640/fixed_parent_level.json')
 independent=rd('r640/review/independent_early_right.json');s=independent['source'];v=independent['consumer']
 old=rd('r638/refined_source.json')
 ck(src['program_sha256']==out['program_sha256']==sha(ROOT/'r640/historical_early_recovery.py'),'owner_program_bound')
 ck(independent['program_sha256']==sha(HERE/'independent_early_right.py'),'independent_program_bound')
 ck(src['input_sha256']==s['original_input_sha256']==sha(ROOT/'r519/input.json'),'unchanged_input_bound')
 ck(src['previous_source_sha256']==s['old_source_sha256']==sha(ROOT/'r638/refined_source.json'),'previous_source_bound')
 ck(out['source_sha256']==sha(ROOT/'r640/refined_source.json'),'owner_consumer_source_bound')
 for artifact in (src,out,independent):
  for key in ('dependency_sha256','supplier_sha256'):
   for p,digest in artifact.get(key,{}).items():ck(sha(ROOT/p)==digest,'every_current_dependency_hash_bound')
 ck(src['nodes']==len(s['selected_nodes'])==24,'same_24_actual_nodes')
 a={(r['stage'],r['j']):r for r in src['selected_nodes']}
 b={(r['stage'],r['j']):r for r in s['selected_nodes']}
 ck(a.keys()==b.keys(),'all_node_indices_equal')
 for k,r in a.items():
  ck((r['old_bits'],r['new_bits'])==(b[k]['old_bits'],b[k]['new_bits']),'all_node_cutoffs_equal')
  agree(r['value'],b[k]['value'],'independent_sevenjet_vs_owner_paired_node')
 targeted=set(src['parts'])
 ck(targeted==set(s['parts']) and len(targeted)==4,'same_four_targeted_obligations')
 for key in targeted:
  agree(src['parts'][key],s['parts'][key],'every_signed_stage_correction')
  t1,t2=src['stages'][key],s['stages'][key]
  ck((t1['old_bits'],t1['new_bits'],t1['old_last_j'],t1['last_j'],t1['nodes'])==(t2['old_bits'],t2['new_bits'],t2['old_last_j'],t2['new_last_j'],t2['nodes']),'all_stage_cutoffs_endpoints_counts_equal')
  agree(t1['complete_residual'],t2['tail'],'complete_remaining_tail')
  agree(t1['complete_mean_coefficient'],t2['mean'],'positive_rational_mean')
 untouched=set(old['error_components'])-targeted
 ck(len(untouched)==11,'eleven_untargeted_obligations')
 for key in untouched:
  ck(old['error_components'][key]==src['error_components'][key]==s['error_components'][key],'all_eleven_untargeted_allowances_byte_exact')
 agree(src['raw_finite_radius'],s['raw_finite_radius'],'retained_radius_outward_serializations',90)
 for key in ('correction','finite_grid','analytic_radius','complete_source'):
  agree(src[key],s[key],'same_'+key)
 for data in (src,s):
  ck(len(data['error_components'])==15 and all(arb(x)>0 for x in data['error_components'].values()),'all_fifteen_positive_allowances')
  ck(arb(data['raw_finite_radius'])>=arb(old['raw_finite_radius']),'inherited_arithmetic_radius_retained')
  ck(arb(old['complete_source']).contains(arb(data['complete_source'])),'same_source_nested_in_previous_source')
  ck(data['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'reverse_conversion_allowance_unchanged')
 ck(out['sign']==v['sign']=='unresolved','parent_sign_unresolved_in_both_programs')
 ck(out['parent_native_w']==v['parent_native_w']=='3471/16885' and out['parent_S']==v['parent_S']=='35/3','same_parent_native_coordinates')
 ck(out['physical_denominator_digits']==v['physical_denominator_digits']==1460,'physical_denominator_digits')
 ck(out['original_H_denominator_digits']==v['original_H_denominator_digits']==4095,'original_H_denominator_digits')
 for i in (0,1):agree(out['level_bounds'][i],v['level_bounds'][i],'full_parent_level_endpoint')
 for ownerkey,reviewkey in (('native_t_strip','native_t_band'),('V_strip','V_band'),('R_strip','R_band'),('S_strip','S_band')):
  for i in (0,1):agree(out[ownerkey][i],v[reviewkey][i],'same_'+ownerkey+'_endpoint',90)
 agree(out['transport_allowance'],v['transport_allowance'],'same_complete_transport',90)
 agree(out['complete_Green_allowance'],v['Green_allowance'],'same_complete_Green',90)
 agree(out['parent_straddle_log_window_lower'],v['parent_straddle_log_window_lower'],'same_complete_straddle_log_window',90)
 ck(not out['parent_endpoint_roots_conditionally_excluded'] and not out['parent_strict_straddles_conditionally_excluded'] and not v['parent_endpoint_and_straddle_conditionally_excluded'],'no_parent_exclusion_claimed')
 # Rebuild the narrower mathematical scalar enclosure before any complete-source
 # serialization union; widening that enclosure cannot establish a sign.
 inp,sm,phy=rd('r519/input.json'),rd('r519/smooth.json'),rd('r558/joint_supplier.json')
 p,D=map(int,out['parent']);point=Q(p,D)
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**4037
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
 d=ab(point-yc);transport=abs(d)*(arb(31)/2-abs(d).log())
 base=smooth-arb(src['finite_grid'])+Y*d+arb(0,green)+arb(0,transport.upper())
 U=sum((arb(x).upper() for k,x in src['error_components'].items() if k in untouched),arb(0))
 T=sum((arb(x).upper() for k,x in src['error_components'].items() if k in targeted),arb(0))
 margin=U-(abs(base.mid())+base.rad()+T)
 ck(margin>0,'every_possible_exact_four_tail_acquisition_still_spans_zero')
 minimal=base+arb(0,(U+T).upper())
 ck(minimal.contains(0),'narrower_preunion_scalar_enclosure_contains_zero')
 lo,hi=map(arb,out['level_bounds'])
 ck(lo+2*T<0<hi-2*T,'endpoint_optimistic_four_tail_margins_remain_both_signs')
 ck(arb(out['S_strip'][0])<arb(35)/3<arb(out['S_strip'][1]),'actual_native_band_still_crosses_same_parent')
 result={'scope':'finite comparison and limitation of scalar absolute enclosure only',
 'program_sha256':sha(Path(__file__)),
 'dependency_sha256':{p:sha(ROOT/p) for p in ('r640/historical_early_recovery.py','r640/refined_source.json','r640/fixed_parent_level.json','r640/review/independent_early_right.py','r640/review/independent_early_right.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r638/refined_source.json')},
 'remaining_four_tail_sum':st(T),'untouched_eleven_tail_sum':st(U),
 'base':st(base),'base_midpoint_absolute':st(abs(base.mid())),'base_radius':st(base.rad()),
 'uniform_optimistic_sign_margin':st(margin),
 'optimistic_lower_plus_two_T':st(lo+2*T),'optimistic_upper_minus_two_T':st(hi-2*T),
 'further_acquisition_only_from_four_residual_tails_cannot_separate_current_scalar_enclosure':True,
 'actual_parent_sign_determined':False,'actual_original_pair_excluded':False,
 'infinite_physical_reconstruction_verified':False,'Lean_acceptance_claimed':False,
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'compare_early.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:result[k] for k in ('remaining_four_tail_sum','untouched_eleven_tail_sum','base_midpoint_absolute','base_radius','uniform_optimistic_sign_margin','total_assertions')},indent=2))
if __name__=='__main__':main()
