"""Compare independently reconstructed serialized physical consumers.

Includes exact continued-fraction word identity and orientation boundary.
"""
from __future__ import annotations
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNT[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def iv(v):return arb(v[0]).union(arb(v[1]))
def frac(v):return Q(int(v[0]),int(v[1]))
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def main():
 ctx.prec=22000
 own=read(HERE/'independent_consumed.json');native=read(ROOT/'r591/native_child.json')
 phys=own['physical'];fixed=own['stage2792_fan'];of=native['fixed_stage2792']
 low,high=map(frac,phys['root_band']);nl,nh=map(frac,native['original_root_band'])
 ck(max(low,nl)<min(high,nh),'exact_rational_nonempty_tube_intersection')
 offset=max(abs(low-nl),abs(high-nh))/min(high-low,nh-nl)
 ck(offset<Q(1,10**200),'relative_endpoint_offset_below_1e_minus200')
 ck(phys['common_cf_length']==native['new_common_cf_length']==2794,'same_common_length')
 ck(phys['new_digits_after_2787']==native['new_common_digits_after_2787'],'same_complete_added_word')
 ck(native['new_common_digits_after_2792']==[3,1],'native_two_new_digits')
 ck(phys['unresolved_next_digit_range']==native['unresolved_next_digit_range']==[11,35],'same_next_digit_range')
 ck(fixed['q']==of['q'] and fixed['qprev']==of['qprev'] and frac(fixed['cut'])==frac(of['r']),'same_fixed_stage2792')
 for n in range(1,7):
  a,b=fixed['samples'][str(n)],of['samples'][str(n)]
  ck(frac(a['center'])==frac(b['center']) and a['full_q']==b['q'],'same_full_physical_child_point_and_denominator')
  ck(a['q_bits']==b['q_bits'],'same_child_denominator_bits')
  ck(a['sign']==b['sign'],'same_signed_child')
  for k in ('F','D'):ck(iv(a[k]).overlaps(iv(b[k])),'overlapping_child_value_and_normalization')
 ck(of['fourth_center_sign']==-1 and of['first_strictly_negative_sample']==4,'same_first_negative_child')
 ck(iv(fixed['reciprocal_phase']).overlaps(iv(of['root_reciprocal_phase'])),'same_reciprocal_phase_box')
 gap=phys['complete_source_gap_consumer']
 ck(gap['latest_stage']==native['gap_barrier_common_stage']==2794,'same_gap_stage')
 ck(gap['q_latest']==native['gap_barrier_full_denominator'],'same_gap_full_denominator')
 ck(iv(gap['new_gap']).overlaps(iv(native['complete_source_gap_barrier'])),'same_complete_source_gap_estimate')
 # [P,3,1]=[P,4]: both physical rational and full denominator agree;
 # the newly acquired even representation uses the opposite side.
 row=next(v for v in phys['centers'] if v['stage']==2794)
 nr=next(v for v in native['centers'] if v['stage']==2794)
 child=fixed['samples']['4'];neg=of['samples']['4']
 r=frac(row['center']);q=int(row['q']);q0,qp0=int(fixed['q']),int(fixed['qprev'])
 ck(r==frac(child['center'])==frac(nr['r']),'terminal_one_word_exact_same_physical_point')
 ck(q==int(child['full_q'])==4*q0+qp0==int(nr['q']),'terminal_one_word_exact_same_full_denominator')
 ck(row['epsilon']==nr['epsilon']==1,'surviving_representation_even_positive_orientation')
 ck(low>r and nl>r,'both_tubes_strictly_on_positive_side')
 C=(2*arb.pi()).log()-arb.const_euler()-1
 pplus=iv(row['p']);pminus=iv(neg['negative_side_p'])
 ck(pplus>0 and pminus<0,'opposite_sign_one_sided_slopes')
 ck(pplus.overlaps(-pminus-2*C),'same_point_opposite_slope_bridge')
 ck(iv(row['D']).overlaps(iv(child['D'])) and iv(nr['D']).overlaps(iv(neg['D'])),'same_point_same_normalized_value')
 # Independently reconstruct optional continuous-envelope bracket signs.
 # Only complete source amplitude 0<=M-Phi<=2M is used at these points.
 source=arb(read(ROOT/'r591/refined_source.json')['complete_source'])
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fanchor=smooth-source+arb(0,green)
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));M=arb.pi()**2/36
 def value(x):
  ck(abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1,'bracket_actual_physical_domain')
  h=ab(abs(x-yc));return Fanchor+Y*ab(x-yc)+arb(0,(14*h+h*(-h.log()+arb(3)/2)).upper())
 fan=native['next_full_fan'];alpha=Q(int(row['qprev']),q)
 ck(fan['even_stage']==2794,'optional_bracket_same_current_even_center')
 bounds=[]
 for Rstr in fan['some_continuous_R0_bracket']:
  R=Q(Rstr);w=1/R
  ck(0<w<Q(1,2) and w/(1-alpha*w)<1,'optional_bracket_complete_cylinder_domain')
  physical=arb(q)**3*value(r+w/(q*q))
  bounds.append((physical-2*M*ab(w)**3,physical))
 ck(bounds[0][0]>0 and bounds[1][1]<0,'optional_expanded_bracket_direct_physical_signs')
 ck(iv(fan['crossing_point_envelope_bounds']['R_left_E_lower']).overlaps(bounds[0][0]),'native_bracket_left_overlap')
 ck(iv(fan['crossing_point_envelope_bounds']['R_right_E_upper']).overlaps(bounds[1][1]),'native_bracket_right_overlap')
 ck(fan['candidate_bracket_check']['initial_ratio_candidate_certified'] is False,'initial_candidate_rejection_preserved')
 ck(fan['unique_continuous_crossing_claimed'] is False,'no_unproved_uniqueness_claim')
 out={'scope':'independent serialized physical-consumer comparison; no Lean acceptance',
 'program_sha256':sha(Path(__file__)),'native_sha256':sha(ROOT/'r591/native_child.json'),
 'independent_consumed_sha256':sha(HERE/'independent_consumed.json'),
 'relative_endpoint_offset':ob(ab(offset)),
 'same_physical_center_stage2794_and_fixed2792_child4':True,
 'same_full_denominator':True,'positive_side_surviving_pair':True,
 'negative_side_fan_screen_excludes_positive_side_pair':False,
 'slope_bridge':'p_plus=-p_minus-2C; exact written identity, numerical enclosures overlap',
 'optional_expanded_bracket_direct_signs_certified':True,
 'optional_bracket_bounds':[{'lower':ob(a),'upper':ob(b)} for a,b in bounds],
 'initial_ratio_candidate_rejection_retained':True,
 'original_pair_exclusion_claimed':False,'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k!='optional_bracket_bounds'},indent=2))
if __name__=='__main__':main()
