"""Compare sealed independent original-prefix and complete physical enclosures."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000);ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(v):
    q=Q(v);return arb(q.numerator)/q.denominator
def st(v,n=220):return v.str(n,more=True)
def rd(p):return json.loads((HERE/p).read_text())
a=rd('four_block_moment.json');b=rd('review/four_block_review.json')
sealed={'review/four_block_review.py':'e5cc4b2334c3d5cc4d999ac7d68450d0a76a0b92fd245a6a757ef5e04f5f6c99',
        'review/four_block_review.json':'86e4eeacb8e30499f27c809f57a3431948e5cddf3a3921412f11b473a0360f54'}
for p,h in sealed.items():ck(sha(HERE/p)==h,'independent_source_result_seals')
for doc,p,key in [(a,'four_block_moment.py','dependency_sha256'),(b,'review/four_block_review.py','input_sha256')]:
    ck(sha(HERE/p)==doc['program_sha256'],'actual_program_identity')
    for dep,h in doc[key].items():ck(sha(ROOT/dep)==h,'literal_mathematical_input_identity')
t=b['original_tail'];v=b['physical_consumer']
for label,bits in zip(['K','L','J','M','P'],range(496,501),strict=True):
    m=t['original_moments'][str(2**bits)]
    for name in ['X','Z','V']:ck(Q(a['moments_exact'][name+'_'+label])==Q(m[name]),'exact_original_moments')
for i,block in enumerate(a['blocks']):
    other=t['complete_two_three_four_block_intervals'][-1]['blocks'][i]
    for key,j in [('a','a'),('b','b'),('median','m'),('weight','c'),('variation','D'),('sum_exact','S')]:
        ck(Q(block[key])==Q(other[j]),'four_original_block_sums_medians_weights_variations')
for left,right in zip(a['complete_intervals'][1:],t['complete_two_three_four_block_intervals'],strict=True):
    ck(left['blocks']==int(right['block_count']),'same_disjoint_block_counts')
    ck(Q(left['center'])==Q(right['center']) and Q(left['radius'])==Q(right['radius']),'exact_complete_two_three_four_block_enclosures')
for k in ['center','radius']:ck(Q(a['intersection_'+k+'_exact'])==Q(t['intersection_'+k+'_exact']),'exact_intersection_center_radius')
ck(list(map(Q,a['intersection_bounds_exact']))==list(map(Q,t['intersection_interval_exact'])),'exact_intersection_endpoints')
for key,other in [('local_budget','local_budget_at_original_B'),('global_budget','global_budget_at_Sminus1')]:
    ck(all(Q(z)==Q(t[other][k]) for k,z in a[key].items()),'same_original_prefix_budgets')
ck(a['all_twenty_original_components']==v['all_twenty_original_components'],'same_twenty_source_occurrences')
hs,rs=a['replaced_slots']['head'],a['replaced_slots']['composite_radius']
old=json.loads((ROOT/'r754/two_block_moment.json').read_text())
for i in range(20):
    ck(arb(a['all_retained_centers'][i]).overlaps(arb(v['all_retained_centers'][i])),'same_signed_head_with_multiplicity')
    ck(arb(a['all_retained_radii'][i]).overlaps(arb(v['all_retained_radii'][i])),'same_radius_with_multiplicity')
    if i!=hs:ck(a['all_retained_centers'][i]==old['all_retained_centers'][i],'every_other_head_literal')
    if i!=rs:ck(a['all_retained_radii'][i]==old['all_retained_radii'][i],'every_other_radius_literal')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=arb(v['intersected_reference_F']['lower']),arb(v['intersected_reference_F']['upper'])
ck(alo<blo<bhi<ahi,'independent_direct_physical_endpoints_inside_primary_ball')
maxdiff=max(abs(alo-blo).upper(),abs(ahi-bhi).upper())
ck(maxdiff<arb('2e-305'),'bounded_physical_magnitude_aggregation_difference')
arows={r['v']:r for r in a['anchor_rows']};compared=[];maxanchor=arb(0)
for r in v['anchors']:
    if r['v'] not in arows:continue
    other=arows[r['v']];f=r['conditional_uniform_F'];lo,hi=arb(f['lower']),arb(f['upper'])
    ck(arb(other['uniform_right_lower'])<lo and hi<arb(other['uniform_left_upper']),'blind_anchor_inside_primary_enclosure')
    for key in ['physical_denominator','Hphys_denominator']:ck(other[key]==r[key],'literal_original_full_denominators')
    ck(arb(other['physical_displacement']).overlaps(arb(r['physical_displacement'])),'same_exact_chart_displacement')
    maxanchor=max(maxanchor,abs(arb(other['uniform_right_lower'])-lo).upper(),abs(arb(other['uniform_left_upper'])-hi).upper())
    compared.append(r['v'])
ck(maxanchor<arb('2e-305'),'bounded_common_anchor_magnitude_aggregation_difference')
for q,positive in [('2543/5000',True),('319/625',False),('407/800',True)]:
    ck(q in compared,'requested_and_stronger_anchors_blindly_compared')
    ck(arb(arows[q]['uniform_right_lower'])>0 if positive else arb(arows[q]['uniform_left_upper'])<0,'required_uniform_exterior_sign')
ck(a['literal_N']==v['literal_N'] and a['gap_barrier_retained']==v['gap_barrier_retained'],'literal_N_and_gap_barrier')
ck(Q(319,625)-Q(2543,5000)==Q(9,5000),'requested_exact_gap')
ck(Q(319,625)-Q(407,800)==Q(33,20000),'stronger_exact_gap')
ck(a['strongest_tested_conditional_band']==['407/800','319/625'],'reported_tested_band')
ck(not b['independence']['r755_producer_source_or_result_or_notes_read'],'independent_result_sealed_before_producer_read')
ck(a['source_read_snapshot']==b['requested_fixed_input_commit'],'same_fixed_inherited_source_snapshot')
ck(all(not a[k] for k in ['universal_prefix_validity_verified','physical_source_realization_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used']),'claim_boundaries_explicit')
out={'scope':'sealed independent exact four-block and physical comparison','program_sha256':sha(Path(__file__)),'sealed_independent_hashes':sealed,'primary_program_sha256':sha(HERE/'four_block_moment.py'),'primary_result_sha256':sha(HERE/'four_block_moment.json'),'maximum_physical_endpoint_difference':st(maxdiff),'maximum_blind_anchor_difference':st(maxanchor),'blind_common_anchors':compared,'conditional_requested_band':['2543/5000','319/625'],'conditional_stronger_band':['407/800','319/625'],'conditional_stronger_gap_upper':'33/20000','source_read_snapshot':a['source_read_snapshot'],'inherited_supplier_commit_metadata':v['inherited_supplier_commit_metadata'],'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'model_diversity_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('COMPARISON_CHECKS',out['total_checks'],'COMMON_BLIND_ANCHORS',len(compared),'MAX_ENDPOINT_DIFF',st(maxdiff,35),flush=True)
