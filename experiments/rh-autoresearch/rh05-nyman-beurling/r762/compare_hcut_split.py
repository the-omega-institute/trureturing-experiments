"""Exact comparison of sealed independent ten-block and physical evaluations."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb,ctx
from hcut_split_moment import envelope
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def rd(p):return json.loads((HERE/p).read_text())
def sha(p):return hashlib.sha256((HERE/p).read_bytes()).hexdigest()
def out(v):return v.str(650,more=True)

def main():
    # Saturation has a nonzero singleton, and an interior prescribed total can
    # preserve one endpoint under a fixed split. Original prefixes do not reset.
    d1,d2=Q(3,4),Q(5,36)
    ck(envelope(0,2,Q(1),Q(2))==(d1+d2,d1+d2),'positive_saturation_nonzero_singleton')
    ck(envelope(0,2,Q(1),Q(-2))==(-d1-d2,-d1-d2),'negative_saturation_nonzero_singleton')
    pl,ph=envelope(0,2,Q(1),Q(0))
    ck((pl,ph)==(-d1+d2,d1-d2),'two_site_interior_parent_extrema')
    l1,u1=envelope(0,1,Q(1),Q(1));l2,u2=envelope(1,2,Q(1),Q(-1))
    ck((l1+l2,u1+u2)==(ph,ph),'fixed_split_preserves_upper_boundary')
    ck(l1+l2>pl and u1+u2==ph,'not_every_interior_split_strict_on_both_sides')
    ck((2+1)*Q(1)-(1+1)*Q(1)-Q(0)==Q(1)!=Q(0),
       'nonzero_initial_original_prefix_contribution_required')
    p,r=rd('hcut_split_moment.json'),rd('review/ten_block_review.json')
    ck(sha('review/ten_block_review.py')=='c889e8e00e328ecc6bbfbaf750632464ff5d5ad863c6dbe53575806a5419ed28','sealed_independent_source')
    ck(sha('review/ten_block_review.json')=='d5761dfdc90c67354a0b93cf2953d48fc305cfb2e4329261aa77b42d2a127d4d','sealed_independent_result')
    ck(sha('hcut_split_moment.py')==p['program_sha256'],'primary_source_identity')
    ck(r['no_current_producer_source_or_result_or_note_read'],'independence_sealed_before_comparison')
    ck(Q(p['intersection_center_exact'])==Q(r['center_exact']),'exact_complete_center')
    ck(Q(p['intersection_radius_exact'])==Q(r['radius_exact']),'exact_complete_radius')
    ck(list(map(Q,p['intersection_bounds_exact']))==list(map(Q,r['intersection'])),'exact_complete_intersection')
    ck(len(p['blocks'])==len(r['blocks'])==10,'ten_blocks')
    for a,b in zip(p['blocks'],r['blocks'],strict=True):
      for ka,kb in [('a','a'),('b','b'),('sum_exact','S'),('lower','lo'),('upper','hi'),('center','center'),('radius','radius')]:
        ck(Q(a[ka])==Q(b[kb]),'same_exact_block_data')
    # Reviewer keys moments by their full original integer prefix coordinates.
    K=2**496
    coordinates={'K':K,'Wcut':9*K//8,'U':5*K//4,'T':3*K//2,'Vcut':7*K//4,'L':2*K,'Hcut':5*K//2,'R':3*K,'J':4*K,'M':8*K,'P':16*K}
    for label,N in coordinates.items():
      row=r['original_moments'][str(N)]
      for kind in ['X','Z','V']:
        ck(Q(p['moments_exact'][kind+'_'+label])==Q(row[kind]),'exact_original_moments')
    phy=r['physical_consumer']
    ck(p['all_twenty_original_components']==phy['all_twenty_original_components'],'same_twenty_occurrence_multiplicities')
    for key in ['all_retained_centers','all_retained_radii']:
      ck(len(p[key])==len(phy[key])==20,'twenty_signed_suppliers')
      for x,y in zip(p[key],phy[key],strict=True): ck(arb(x).overlaps(arb(y)),'outward_supplier_balls_compatible')
    direct=phy['intersected_reference_F']
    diff=[arb(direct['lower'])-arb(p['complete_parent_level_bounds'][0]),arb(p['complete_parent_level_bounds'][1])-arb(direct['upper'])]
    for z in diff:ck(0<z<arb('5e-306'),'direct_endpoint_inside_primary_outward_aggregation')
    anchors={Q(v['v']):v for v in r['anchor_rows']};common=0
    for row in p['anchor_rows']:
      if Q(row['v']) not in anchors:continue
      other=anchors[Q(row['v'])];common+=1
      ck(row['physical_denominator']==other['physical_denominator'],'same_full_physical_denominator')
      ck(row['Hphys_denominator']==other['Hphys_denominator'],'same_full_Hphys_denominator')
      ck(0<arb(other['lower'])-arb(row['lower'])<arb('5e-306'),'primary_lower_anchor_outward')
      ck(0<arb(row['upper'])-arb(other['upper'])<arb('5e-306'),'primary_upper_anchor_outward')
    ck(common>=5,'five_or_more_common_anchors')
    for key in ['both_actual_roots_same_W_required','both_original_equations_retained']:
      ck(p[key]==r[key]==True,'original_root_premises_retained')
    for key in ['universal_prefix_validity_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used']:
      ck(p[key]==r[key]==False,'no_added_acceptance_claim')
    ck(anchors[Q('50989/100000')]['sign']==0,'tighter_initial_upper_anchor_not_certified')
    ck(r['requested_band_certified'],'independent_required_signs')
    ck(anchors[Q(p['stronger_tested_conditional_band'][0])]['sign']==1 and anchors[Q(p['stronger_tested_conditional_band'][1])]['sign']==-1,'stronger_common_anchor_band')
    # Reject an erroneous prefix Hurwitz-zeta formula and quantify the actual
    # period scale before accepting a generic periodic continuation proposal.
    inp=json.loads((HERE.parent/'r519/input.json').read_text())
    period=int(inp['S']);g=Q(p['global_budget']['C2']);umax=Q(1,6)-Q(1,6*period**2)
    asymratio=umax*(period-1)/(2*g)
    candidate_ratio_lower=umax*period*(period-1)/(g*(2**512+1))
    ck(len(inp['S'])==1415,'actual_period_has1415_decimal_digits')
    ck(2**512<period,'local_cutoff_precedes_one_full_period')
    ck(asymratio>10**1410,'periodic_asymptotic_constant_exceeds_existing_global_budget')
    ck(candidate_ratio_lower>1,'proposed_complete_period_cap_is_larger_than_existing_continuation')
    ck(-Q(1,96)!=-Q(1,64),'prefix_zeta2_without_weight_difference_is_false')
    ck(-Q(1,32)*(Q(1,2)-Q(1,6))==-Q(1,96),'correct_prefix_weight_difference_recovers_period2_tail')
    oracle_controls={'period_decimal_digits':len(inp['S']),'period_bits':period.bit_length(),
       'US_over2g':out(arb(asymratio.numerator)/asymratio.denominator),
       'periodic_cap_ratio_lower_at_B':out(arb(candidate_ratio_lower.numerator)/candidate_ratio_lower.denominator),
       'A1_S2_K0_tail_over_pi_squared':'-1/96',
       'erroneous_prefix_formula_over_pi_squared':'-1/64',
       'correct_prefix_formula_requires_zeta2_difference':True}
    result={'scope':__doc__,'program_sha256':sha('compare_hcut_split.py'),'primary_source_sha256':sha('hcut_split_moment.py'),'primary_result_sha256':sha('hcut_split_moment.json'),'review_source_sha256':sha('review/ten_block_review.py'),'review_result_sha256':sha('review/ten_block_review.json'),'exact_ten_blocks_and_complete_interval_agree':True,'common_anchors':common,'physical_endpoint_aggregation_allowances':list(map(out,diff)),'requested_conditional_band_certified':True,'oracle_method_controls':oracle_controls,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'COMMON_ANCHORS',common,'MAX_OUTWARD_ALLOWANCE',max(diff).str(40))

if __name__=='__main__':main()
