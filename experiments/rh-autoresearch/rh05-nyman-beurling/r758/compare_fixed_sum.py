"""Compare independently sealed exact fixed-sum envelopes and physical consumers."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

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
    p,r=rd('fixed_sum_envelope.json'),rd('review/fixed_sum_review.json')
    ck(sha('review/fixed_sum_review.py')=='113d6336084f1debf2e238525b988a50aa7bac268389cc7b91423921d94d33c6','sealed_independent_source')
    ck(sha('review/fixed_sum_review.json')=='d12c047398824fde412e6f1035e02ab2c6b5b183958a6dae20509971b5681640','sealed_independent_result')
    ck(sha('fixed_sum_envelope.py')==p['program_sha256'],'primary_source_identity')
    ck(Q(p['intersection_center_exact'])==Q(r['center_exact']),'same_exact_complete_center')
    ck(Q(p['intersection_radius_exact'])==Q(r['radius_exact']),'same_exact_complete_radius')
    ck(list(map(Q,p['intersection_bounds_exact']))==list(map(Q,r['intersection'])),'same_exact_complete_intersection')
    ck(len(p['blocks'])==len(r['blocks'])==6,'six_original_blocks')
    for a,b in zip(p['blocks'],r['blocks'],strict=True):
        for ka,kb in [('a','a'),('b','b'),('sum_exact','S'),('lower','lo'),('upper','hi'),('center','center'),('radius','radius'),('saving','radius_saving')]:
            ck(Q(a[ka])==Q(b[kb]),'same_exact_block_data')
    phy=r['physical_consumer']
    ck(p['all_twenty_original_components']==phy['all_twenty_original_components'],'same_twenty_components_with_multiplicity')
    for key in ['all_retained_centers','all_retained_radii']:
        ck(len(p[key])==len(phy[key])==20,'twenty_original_signed_suppliers')
        for x,y in zip(p[key],phy[key],strict=True):
            ck(arb(x).overlaps(arb(y)),'outward_supplier_balls_compatible')
    direct=phy['intersected_reference_F']
    differences=[arb(direct['lower'])-arb(p['complete_parent_level_bounds'][0]),arb(p['complete_parent_level_bounds'][1])-arb(direct['upper'])]
    for v in differences:
        ck(0<v<arb('5e-306'),'direct_physical_endpoints_inside_primary_aggregation')
    anchors={Q(x['v']):x for x in r['anchor_rows']}
    common=0
    for row in p['anchor_rows']:
        if Q(row['v']) not in anchors:
            continue
        other=anchors[Q(row['v'])];common+=1
        ck(row['physical_denominator']==other['physical_denominator'],'same_full_physical_denominator')
        ck(row['Hphys_denominator']==other['Hphys_denominator'],'same_full_Hphys_denominator')
        ck(0<arb(other['lower'])-arb(row['lower'])<arb('5e-306'),'primary_lower_anchor_is_outward')
        ck(0<arb(row['upper'])-arb(other['upper'])<arb('5e-306'),'primary_upper_anchor_is_outward')
    ck(common==2,'two_common_blind_anchors')
    ck(p['requested_upper_certified']==r['requested_band_certified']==False,'requested_band_not_certified')
    for key in ['both_actual_roots_same_W_required','both_original_equations_retained']:
        ck(p[key]==r[key]==True,'preserved_original_root_premises')
    for key in ['universal_prefix_validity_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used']:
        ck(p[key]==r[key]==False,'no_extra_acceptance_claim')
    result={'scope':__doc__,'program_sha256':sha('compare_fixed_sum.py'),
            'primary_source_sha256':sha('fixed_sum_envelope.py'),'primary_result_sha256':sha('fixed_sum_envelope.json'),
            'sealed_review_source_sha256':sha('review/fixed_sum_review.py'),'sealed_review_result_sha256':sha('review/fixed_sum_review.json'),
            'exact_six_blocks_and_complete_interval_agree':True,
            'common_blind_anchors':common,
            'physical_endpoint_aggregation_allowances':list(map(out,differences)),
            'requested_band_certified':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'MAX_OUTWARD_ALLOWANCE',max(differences).str(35),flush=True)

if __name__=='__main__':main()
