"""Exact comparison of sealed independent twelve-block and physical evaluations."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb,ctx
from ocut_split_moment import envelope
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
    p,r=rd('ocut_split_moment.json'),rd('review/twelve_block_review.json')
    ck(sha('review/twelve_block_review.py')=='10761e45ecd4b84def89f87bdcc90bc72fefb475a0c238089d025cf5df8b42ca','sealed_independent_source')
    ck(sha('review/twelve_block_review.json')=='936e34da9e54f8add49fc359f196ed46b5ac6c6b8a590da3ecc6c766af01c754','sealed_independent_result')
    ck(sha('ocut_split_moment.py')==p['program_sha256'],'primary_source_identity')
    ck(r['no_current_producer_source_or_result_or_note_read'],'independence_sealed_before_comparison')
    ck(Q(p['intersection_center_exact'])==Q(r['center_exact']),'exact_complete_center')
    ck(Q(p['intersection_radius_exact'])==Q(r['radius_exact']),'exact_complete_radius')
    ck(list(map(Q,p['intersection_bounds_exact']))==list(map(Q,r['intersection'])),'exact_complete_intersection')
    ck(len(p['blocks'])==len(r['blocks'])==12,'twelve_blocks')
    for a,b in zip(p['blocks'],r['blocks'],strict=True):
      for ka,kb in [('a','a'),('b','b'),('sum_exact','S'),('lower','lo'),('upper','hi'),('center','center'),('radius','radius')]:
        ck(Q(a[ka])==Q(b[kb]),'same_exact_block_data')
    # Reviewer keys moments by their full original integer prefix coordinates.
    K=2**496
    coordinates={'K':K,'Wcut':9*K//8,'U':5*K//4,'Qcut':11*K//8,'T':3*K//2,'Vcut':7*K//4,'L':2*K,'Hcut':5*K//2,'R':3*K,'J':4*K,'Ocut':1363*K//256,'M':8*K,'P':16*K}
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
    ck(anchors[Q(p['conditional_target_band'][0])]['sign']==1 and anchors[Q(p['conditional_target_band'][1])]['sign']==-1,'both_requested_anchor_signs')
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
    # Sharp per-endpoint minimax with only parent mass. Normalized positive
    # mass t allocates u to first child, in [L,U]. Both child endpoint sums
    # strictly increase in u because every first-child weight is larger.
    for a in range(3):
      for r1 in range(1,6):
       for r2 in range(1,6):
        c,b=a+r1,a+r1+r2
        cap=Q(3,2)
        for j in range(4*(r1+r2)+1):
          t=Q(j,4);mass=cap*(2*t-r1-r2)
          lo,hi=envelope(a,b,cap,mass)
          L=max(Q(0),t-r2);U=min(Q(r1),t)
          endpoints=[]
          for u in [L,(L+U)/2,U]:
            s1=cap*(2*u-r1);s2=mass-s1
            ll,hh=envelope(a,c,cap,s1);ll2,hh2=envelope(c,b,cap,s2)
            endpoints.append((ll+ll2,hh+hh2))
          ck(endpoints[0][0]==lo and endpoints[2][1]==hi,'parent_mass_only_minimax_per_endpoint_gain_zero')
          if L<U:
            ck(endpoints[0][0]<endpoints[1][0]<endpoints[2][0] and endpoints[0][1]<endpoints[1][1]<endpoints[2][1], 'child_interval_endpoints_strictly_increase_with_left_mass')
            ck(endpoints[1][0]>lo and endpoints[1][1]<hi,'interior_child_mass_improves_both_endpoints')
    # Known endpoint q narrows feasible child masses; a coarse child envelope
    # forgets q and cannot use a uniqueness claim for the fully constrained LP.
    for a in range(2):
      for r1 in range(1,5):
       for r2 in range(1,5):
        c,b=a+r1,a+r1+r2
        for j in range(4*(r1+r2)+1):
          t=Q(j,4);mass=2*t-r1-r2
          for zz in range(5):
            z=Q(zz,4);q=2*z-1
            L=max(Q(0),t-r2,z);U=min(Q(r1),t,z+r1-1)
            if L>U:continue
            endpoint_pairs=[]
            for u in [L,(L+U)/2,U]:
              s1=2*u-r1;s2=mass-s1
              ck(abs(s1-q)<=r1-1 and abs(s2)<=r2,'pinned_coordinate_child_mass_feasibility')
              lo1,hi1=envelope(a,c,Q(1),s1);lo2,hi2=envelope(c,b,Q(1),s2)
              endpoint_pairs.append((lo1+lo2,hi1+hi2))
            ck(endpoint_pairs[0][0]<=endpoint_pairs[1][0]<=endpoint_pairs[2][0] and endpoint_pairs[0][1]<=endpoint_pairs[1][1]<=endpoint_pairs[2][1], 'pinned_coordinate_coarse_minimax_at_feasible_mass_endpoints')
    # Parent upper optimizer (1,1,-1,-1) has X_3=-1; the observed
    # array (1,0,0,-1) has X_3=0 but coarse child upper still equals parent.
    lo,hi=envelope(0,4,Q(1),Q(0))
    l1,h1=envelope(0,3,Q(1),Q(1));l2,h2=envelope(3,4,Q(1),Q(-1))
    ck(h1+h2==hi,'coordinate_mismatch_does_not_force_coarse_child_endpoint_gain')
    ck(sum([1,0,0,-1])==0 and sum([1,0,0])==1,'counterexample_uses_same_feasible_pinned_source')
    # The actual lower extremizer is -upper(-s), including its coordinate sign.
    low3,high3=envelope(0,2,Q(1),Q(-2));low4,high4=envelope(2,4,Q(1),Q(2))
    ck(low3+low4==lo,'lower_parent_extremizer_requires_negation')
    # Verify the radius forecast at the actual acquired split and the next
    # exact finite design. No fresh original arithmetic at planning cutoffs.
    ck(Q(p['current_split_guarantee_exact'])==Q(r['preacquisition_radius_gain_guarantee_exact']), 'same_preacquisition_radius_guarantee')
    actual_gain=Q(p['prior_radius_exact'])-Q(p['intersection_radius_exact'])
    ck(actual_gain>=Q(p['current_split_guarantee_exact'])>0,'observed_gain_pays_guarantee')
    best=max(p['next_split_forecasts'],key=lambda x:Q(x['guaranteed_radius_saving_exact']))
    ck(best==p['next_selected_split'] and best['labels']==['K','Wcut'] and Q(int(best['cutoff']),K)==Q(271,256),'next_finite_design_maximizes_guaranteed_radius_gain')
    result={'scope':__doc__,'program_sha256':sha('compare_ocut_split.py'),'primary_source_sha256':sha('ocut_split_moment.py'),'primary_result_sha256':sha('ocut_split_moment.json'),'review_source_sha256':sha('review/twelve_block_review.py'),'review_result_sha256':sha('review/twelve_block_review.json'),
      'exact_twelve_blocks_and_complete_interval_agree':True,'common_anchors':common,
      'physical_endpoint_aggregation_allowances':list(map(out,diff)),
      'requested_conditional_band_certified':True,'per_endpoint_parent_only_minimax_zero_controls':True,
      'next_acquisition_design':best,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'COMMON_ANCHORS',common,'MAX_OUTWARD_ALLOWANCE',max(diff).str(40))
    print('NEXT_GUARANTEED_RADIUS_GAIN',best['guaranteed_radius_saving'])
if __name__=='__main__':main()
