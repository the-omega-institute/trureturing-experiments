"""Exact comparison of sealed independent eleven-block and physical evaluations."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb,ctx
from qcut_split_moment import envelope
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
    p,r=rd('qcut_split_moment.json'),rd('review/eleven_block_review.json')
    ck(sha('review/eleven_block_review.py')=='770d3a25a10bf9020596e81addcf5f78ac62afc6095aa79d77b7b2a2f2da58fd','sealed_independent_source')
    ck(sha('review/eleven_block_review.json')=='36111547ca5dbc52b1812de57aebbbb809655005148e8170f9ab3d4e00ef095e','sealed_independent_result')
    ck(sha('qcut_split_moment.py')==p['program_sha256'],'primary_source_identity')
    ck(r['no_current_producer_source_or_result_or_note_read'],'independence_sealed_before_comparison')
    ck(Q(p['intersection_center_exact'])==Q(r['center_exact']),'exact_complete_center')
    ck(Q(p['intersection_radius_exact'])==Q(r['radius_exact']),'exact_complete_radius')
    ck(list(map(Q,p['intersection_bounds_exact']))==list(map(Q,r['intersection'])),'exact_complete_intersection')
    ck(len(p['blocks'])==len(r['blocks'])==11,'eleven_blocks')
    for a,b in zip(p['blocks'],r['blocks'],strict=True):
      for ka,kb in [('a','a'),('b','b'),('sum_exact','S'),('lower','lo'),('upper','hi'),('center','center'),('radius','radius')]:
        ck(Q(a[ka])==Q(b[kb]),'same_exact_block_data')
    # Reviewer keys moments by their full original integer prefix coordinates.
    K=2**496
    coordinates={'K':K,'Wcut':9*K//8,'U':5*K//4,'Qcut':11*K//8,'T':3*K//2,'Vcut':7*K//4,'L':2*K,'Hcut':5*K//2,'R':3*K,'J':4*K,'M':8*K,'P':16*K}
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
    ck(anchors[Q('50989/100000')]['sign']==-1,'old_uncertified_upper_anchor_now_negative')
    ck(r['requested_band_certified'],'independent_required_signs')
    ck(anchors[Q(p['stronger_tested_conditional_band'][0])]['sign']==1 and anchors[Q(p['stronger_tested_conditional_band'][1])]['sign']==-1,'stronger_common_anchor_band')
    # Radius is even and concave in the prescribed sum: the zero-sum
    # radius is a worst-case design bound, not an endpoint-improvement bound.
    for a in range(4):
      for length in range(1,10):
        zlo,zhi=envelope(a,a+length,Q(1),Q(0))
        for j in range(-4*length,4*length+1):
          ss=Q(j,4);lo,hi=envelope(a,a+length,Q(1),ss)
          nl,nh=envelope(a,a+length,Q(1),-ss)
          ck(hi-lo==nh-nl,'radius_is_even_in_original_sum')
          ck(hi-lo<=zhi-zlo,'zero_sum_radius_is_worst_case')
        left=(a+1);right=(a+length+1);mid=Q(left+right,2)
        exact=Q(1,left**2)+Q(1,right**2)
        if length%2: exact-=1/(mid-Q(1,2))**2+1/(mid+Q(1,2))**2
        else: exact-=2/mid**2
        ck((zhi-zlo)/2==exact,'zero_sum_radius_even_odd_formula')
    def design(a,b,c):
      l1,h1=envelope(a,c,Q(1),Q(0));l2,h2=envelope(c,b,Q(1),Q(0))
      return (h1-l1+h2-l2)/2
    def F(A,B,z):return 4*(z/(A+z))**3+4*(z/(B+z))**3-1
    A,B=Q(4*K+1),Q(8*K+1)
    lroot,hroot=A,B
    for _ in range(100):
      mid=(lroot+hroot)/2
      if F(A,B,mid)>0:hroot=mid
      else:lroot=mid
    ck(F(A,B,lroot)<0<F(A,B,hroot),'unique_design_root_exact_rational_bracket')
    ck(hroot*hroot<A*B,'design_root_below_geometric_mean')
    cap=Q(p['local_budget']['C2']);parent=next(v for v in p['blocks'] if v['labels']==['J','M'])
    parentrad=Q(parent['radius'])
    candidate,midpoint=85*K//16,6*K
    ck((candidate-4*K)%2==0 and (8*K-candidate)%2==0,'candidate_even_child_lengths')
    rcan,rmid=cap*design(4*K,8*K,candidate),cap*design(4*K,8*K,midpoint)
    ck(rcan<rmid<parentrad,'dyadic_design_strictly_beats_midpoint_without_new_acquisition')
    # Better zero-sum design need not order actual signed arithmetic radii.
    def actual_radius(c):
      ss1=Q(min(c,4)-max(c-4,0));ss2=-ss1
      lo1,hi1=envelope(0,c,Q(1),ss1);lo2,hi2=envelope(c,8,Q(1),ss2)
      return (hi1-lo1+hi2-lo2)/2
    ck(design(0,8,2)<design(0,8,4),'forecast_ranks_cut2_before_cut4')
    ck(actual_radius(2)>actual_radius(4)==0,'actual_signed_radius_reverses_forecast_ranking')
    # Exact maximum over bounded dyadic planning grids, no new X/V evaluated.
    grid=list(range(65,128))
    best=min(grid,key=lambda j:design(4*K,8*K,j*K//16))
    ck(best==85,'selected_best_sixteenth_K_planning_cutoff')
    finebest=min(range(1025,2048),key=lambda j:design(4*K,8*K,j*K//256))
    ck(finebest==1363,'selected_best_256th_K_planning_cutoff')
    finer=1363*K//256;rfine=cap*design(4*K,8*K,finer)
    ck(rfine<rcan,'finer_dyadic_plan_beats_sixteenth_plan')
    planning={'scope':'Conditional minimum radius gain after valid child sums are acquired; not an acquired interval or a per-endpoint guarantee.',
      'block':['J','M'],'candidate_cutoff':'85*2^492','new_candidate_moments_acquired':False,
      'continuous_optimal_cutoff_over_K_bracket':[out((arb(v.numerator)/v.denominator-1)/K) for v in [lroot,hroot]],
      'candidate_radius_gain_lower_exact':str(parentrad-rcan),'candidate_radius_gain_lower':out(arb((parentrad-rcan).numerator)/(parentrad-rcan).denominator),
      'midpoint_radius_gain_lower_exact':str(parentrad-rmid),'midpoint_radius_gain_lower':out(arb((parentrad-rmid).numerator)/(parentrad-rmid).denominator),
      'additional_radius_gain_lower':out(arb((rmid-rcan).numerator)/(rmid-rcan).denominator),
      'grid_best_cutoff_over_K':'85/16','grid_range':'j/16,65<=j<=127','selected_next_cutoff':'1363*2^488','finer_grid':'j/256,1025<=j<=2047','finer_grid_best_over_K':'1363/256','selected_radius_gain_lower_exact':str(parentrad-rfine),'selected_radius_gain_lower':out(arb((parentrad-rfine).numerator)/(parentrad-rfine).denominator)}
    result={'scope':__doc__,'program_sha256':sha('compare_qcut_split.py'),'primary_source_sha256':sha('qcut_split_moment.py'),'primary_result_sha256':sha('qcut_split_moment.json'),'review_source_sha256':sha('review/eleven_block_review.py'),'review_result_sha256':sha('review/eleven_block_review.json'),'exact_eleven_blocks_and_complete_interval_agree':True,'common_anchors':common,'physical_endpoint_aggregation_allowances':list(map(out,diff)),'requested_conditional_band_certified':True,'next_acquisition_design':planning,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'COMMON_ANCHORS',common,'MAX_OUTWARD_ALLOWANCE',max(diff).str(40))
    print('DESIGN_ROOT_OVER_K',planning['continuous_optimal_cutoff_over_K_bracket'])
    print('CANDIDATE_GUARANTEED_RADIUS_GAIN',planning['candidate_radius_gain_lower'])
    print('MIDPOINT_GUARANTEED_RADIUS_GAIN',planning['midpoint_radius_gain_lower'])
    print('DESIGN_ADDITIONAL_GAIN',planning['additional_radius_gain_lower'])

if __name__=='__main__':main()
