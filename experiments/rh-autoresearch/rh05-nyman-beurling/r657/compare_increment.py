"""Compare sealed independent acquisitions and rebuild the same-root band."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys,math
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(180,more=True)
def main():
 ctx.prec=60000
 src,par,ind=map(read,('r657/refined_source.json','r657/fixed_parent_level.json','r657/review/independent_increment.json'))
 old=read('r655/refined_source.json');ci=ind['consumer'];si=ind['source']
 ck(not ind['owner_r657_outputs_read'],'reviewer_acquisition_sealed_before_owner_read')
 ck(src['input_sha256']==old['input_sha256']==si['input_sha256'],'same_literal_original_input')
 ck(src['previous_source_sha256']==si['previous_source_sha256']==sha(ROOT/'r655/refined_source.json'),'same_literal_old_source')
 ck(src['new_signed_nodes']==ind['node_count']==2431,'both_full_actual_banks_acquired')
 worst=arb(0)
 for a,b in zip(src['nodes'],ind['nodes'],strict=True):
  ck(a['j']==b['j'] and a['coordinate']==b['coordinate'] and a['weight']==b['weight']=='1/360','all_node_addresses_and_actual_weights_identical')
  av,bv=arb(a['weighted_increment']),arb(b['weighted_value'])
  ck(av.overlaps(bv) and abs(av-bv)<arb('1e-650'),'all_independent_signed_nodes_agree')
  worst=max(worst,abs(av-bv).upper())
 ck([r['j'] for r in src['nodes']]==list(range(-123236,-120805)),'all_and_only_requested_indices')
 fields={'signed_added_block':'signed_added_block','full_infinite_source_tail':'new_infinite_tail','complete_left_increment_residual':'complete_left_grid','complete_right_increment_residual':'complete_right_grid','increment_strip_discretization':'complete_strip_discretization','composite_source_debit':'composite_source_debit'}
 for k,v in fields.items():
  a,b=arb(src[k]),arb(ind[v]);ck(a.overlaps(b),'signed_sum_and_each_complete_residual_agree')
 for k in ('K_bits','B_bits','h','strip_half_width','reverse_conversion_explicit_radius'):
  ck(src[k]==si[k],'cutoffs_grid_strip_and_reverse_uncertainty_agree')
 for k,v in src['error_components'].items():
  if k!='source':ck(v==si['error_components'][k]==old['error_components'][k],'nineteen_other_allowance_strings_identical')
  else:ck(arb(v).overlaps(arb(si['error_components'][k])),'new_complete_source_allowance_agrees')
 for k in ('finite_grid','complete_source','analytic_radius'):
  a,b=arb(src[k]),arb(si[k]);ck(a.overlaps(b),'complete_finite_and_source_carriers_agree')
  ck(abs(a.mid()-b.mid())<arb('1e-650'),'full_carrier_centres_agree')
 ck(arb(src['finite_grid']).rad()>=arb(old['finite_grid']).rad(),'inherited_finite_radius_not_dropped')
 ck(not src['old_coarse_complete_source_unioned_into_fine'] and not si['old_coarse_complete_source_unioned_into_fine'],'obsolete_coarse_source_not_reintroduced')
 def effective(z):
  er=sum((arb(v).upper() for v in z['error_components'].values()),arb(0))
  return (arb(z['finite_grid'])+arb(0,er.upper())).union(arb(z['complete_source']))
 eo,ei=effective(src),effective(si)
 ck(ei.contains(eo),'independent_outward_complete_source_contains_owner_carrier')
 extra=ei.rad()-eo.rad()
 ck(0<extra<arb('5e-296'),'physical_enclosure_difference_is_measured_serialization_radius')
 ck(arb(ci['parent_level_bounds'][0])<arb(par['parent_level_bounds'][0]) and arb(par['parent_level_bounds'][1])<arb(ci['parent_level_bounds'][1]),'independent_physical_parent_enclosure_contains_owner')
 for a,b in zip(par['parent_level_bounds'],ci['parent_level_bounds'],strict=True):
  ck(abs(abs(arb(a)-arb(b))-extra)<arb('1e-300'),'endpoint_difference_accounted_for_by_complete_source_rounding')
 ck(par['parent_level_contains_zero']==ci['parent_contains_zero']==True,'both_complete_parent_intervals_still_contain_zero')
 ck(par['parent_sign']==0 and not ci['parent_straddle_excluded'],'no_parent_sign_or_straddle_exclusion_claimed')
 ck(arb(par['parent_straddle_log_window_lower']).overlaps(arb(ci['parent_straddle_log_window_lower'])),'complete_straddle_window_agrees')
 for obj in (src,par,si,ci):
  ck(not obj['original_pair_excluded'] and not obj['physical_realization_verified'] and not obj['Lean_acceptance_claimed'],'no_infinite_physical_pair_or_Lean_completion_claim')
 # Root rebuild of the same-original-root band, independent of reviewer values.
 inp,sm,phy,nat=map(read,('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'))
 ck(math.gcd(int(inp['A']),int(inp['S']))==1 and 0<int(inp['A'])<int(inp['S']),'literal_original_phase_reduced_and_period_correct')
 cc=nat['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);u0=int(Q(*map(int,cc['r']))*q);u1=(u0*q0+1)//q
 B=5*q+q0;H=Q(34*q+7*q0,B);yc=Q(int(inp['y_num']),int(inp['y_den']))
 Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(10)**4037
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*sc)+arb(0,(1/(2*sc)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 errors=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
 source=(arb(src['finite_grid'])+arb(0,errors.upper())).union(arb(src['complete_source']))
 dx=ab(Q(5*u0+u1,B)-yc)
 ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'original_physical_window_at_same_anchor')
 fa=smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
 Q0=4*q+q0;E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
 tl=(-fa.upper()-2*E2)*arb(B)**2/Y;tu=(-fa.lower()+2*E2)*arb(B)**2/Y
 inverse=lambda t:(10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
 sl,su=inverse(tl),inverse(tu)
 fpeer=smooth-ei+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
 slp=inverse((-fpeer.upper()-2*E2)*arb(B)**2/Y)
 sup=inverse((-fpeer.lower()+2*E2)*arb(B)**2/Y)
 for a,b in zip((slp,sup),ci['actual_s_band'],strict=True):
  ck(abs(a-arb(b))<arb('1e-9'),'independent_same_root_band_recomputed_from_its_actual_serialized_carrier')
 ck(slp<sl<su<sup,'owner_same_root_band_nested_in_independent_outward_band')
 ck(arb('1.30021645567910')<sl<arb(4)/3<su<arb('1.36383406229735'),'current_same_root_band_still_crosses_parent')
 result={'scope':'agreement of directed finite evidence; no kernel or physical realization acceptance',
 'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in ('r657/source_increment.py','r657/refined_source.json','r657/fixed_parent_level.json','r657/review/independent_increment.py','r657/review/independent_increment.json')},
 'compared_nodes':2431,'largest_node_absolute_disagreement':st(worst),'owner_actual_V12_band':[st(sl.lower()),st(su.upper())],'independent_actual_V12_band':ci['actual_s_band'],
 'owner_parent_level_bounds':par['parent_level_bounds'],'independent_parent_level_bounds':ci['parent_level_bounds'],'parent_contains_zero':True,
 'owner_effective_source_radius':st(eo.rad()),'independent_effective_source_radius':st(ei.rad()),'extra_outward_serialization_radius':st(extra),
 'necessary_gap_log_lower':par['necessary_gap_log_lower'],'parent_straddle_excluded':False,'original_pair_excluded':False,
 'all_twenty_allowances_retained':True,'other_nineteen_strings_byte_exact':True,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
 'assertions':dict(C),'total_assertions':sum(C.values())}
 (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:result[k] for k in ('compared_nodes','largest_node_absolute_disagreement','owner_actual_V12_band','independent_actual_V12_band','parent_contains_zero','total_assertions')},indent=2))
if __name__=='__main__':main()
