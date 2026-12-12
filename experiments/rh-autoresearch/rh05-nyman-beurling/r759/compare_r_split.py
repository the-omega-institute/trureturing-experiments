"""Exact comparison of sealed independent seven-block and physical evaluations."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb,ctx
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
    p,r=rd('r_split_moment.json'),rd('review/seven_block_review.json')
    ck(sha('review/seven_block_review.py')=='34d2132de29e0928d7d0f2e02d7223415310d85470e27eca7b16baa8ec593a6e','sealed_independent_source')
    ck(sha('review/seven_block_review.json')=='92e3f7aa0dda50229908d23fbdbedc02acdef6090a7b28f88cffdcfc6ffa6ece','sealed_independent_result')
    ck(sha('r_split_moment.py')==p['program_sha256'],'primary_source_identity')
    ck(r['no_current_producer_source_or_result_or_note_read'],'independence_sealed_before_comparison')
    ck(Q(p['intersection_center_exact'])==Q(r['center_exact']),'exact_complete_center')
    ck(Q(p['intersection_radius_exact'])==Q(r['radius_exact']),'exact_complete_radius')
    ck(list(map(Q,p['intersection_bounds_exact']))==list(map(Q,r['intersection'])),'exact_complete_intersection')
    ck(len(p['blocks'])==len(r['blocks'])==7,'seven_blocks')
    for a,b in zip(p['blocks'],r['blocks'],strict=True):
      for ka,kb in [('a','a'),('b','b'),('sum_exact','S'),('lower','lo'),('upper','hi'),('center','center'),('radius','radius')]:
        ck(Q(a[ka])==Q(b[kb]),'same_exact_block_data')
    # Reviewer keys moments by their full original integer prefix coordinates.
    K=2**496
    coordinates={'K':K,'U':5*K//4,'T':3*K//2,'L':2*K,'R':3*K,'J':4*K,'M':8*K,'P':16*K}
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
    ck(r['requested_band_certified'] and r['old_failed_upper_now_certified'],'independent_required_signs')
    ck(p['stronger_tested_conditional_band']==r['strongest_tested_band'],'stronger_common_anchor_band')
    result={'scope':__doc__,'program_sha256':sha('compare_r_split.py'),'primary_source_sha256':sha('r_split_moment.py'),'primary_result_sha256':sha('r_split_moment.json'),'review_source_sha256':sha('review/seven_block_review.py'),'review_result_sha256':sha('review/seven_block_review.json'),'exact_seven_blocks_and_complete_interval_agree':True,'common_anchors':common,'physical_endpoint_aggregation_allowances':list(map(out,diff)),'requested_conditional_band_certified':True,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'COMMON_ANCHORS',common,'MAX_OUTWARD_ALLOWANCE',max(diff).str(40))

if __name__=='__main__':main()
