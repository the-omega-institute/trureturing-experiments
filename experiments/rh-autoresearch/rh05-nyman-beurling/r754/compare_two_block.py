"""Compare sealed independent two-block data and directed physical consumers."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000);ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(v):
    q=Q(v);return arb(q.numerator)/q.denominator
def st(v,n=220):return v.str(n,more=True)
def read(p):return json.loads((HERE/p).read_text())
a=read('two_block_moment.json');b=read('review/block_moment_review.json')
sealed={'review/block_moment_review.py':'dc4b4d2f1aa7958e5a2eb688d320602ea35d54302c89d8c2c91248e6d8891f08',
        'review/block_moment_review.json':'66eaf6c6d30f9e4497275bb781bf5e200d79da34446282c400e2b3c3b24dea3c'}
for p,h in sealed.items():ck(sha(HERE/p)==h,'independent_source_result_seals')
for doc,p,key in [(a,'two_block_moment.py','dependency_sha256'),(b,'review/block_moment_review.py','input_sha256')]:
    ck(sha(HERE/p)==doc['program_sha256'],'actual_program_identity')
    for dep,h in doc[key].items():ck(sha(ROOT/dep)==h,'literal_mathematical_input_identity')
t=b['original_tail'];v=b['physical_consumer']
for k,z in a['moments_exact'].items():
    other=t['L_original_moments']['Z'] if k=='Z_L' else t[k+'_exact']
    ck(Q(z)==Q(other),'exact_original_X_Z_V_and_block_sums')
for k,j in [('two_block_center_exact','block_center_exact'),('two_block_radius_exact','block_radius_exact'),('intersection_center_exact','intersection_center_exact'),('intersection_radius_exact','intersection_radius_exact')]:
    ck(Q(a[k])==Q(t[j]),'exact_complete_signed_center_and_radius')
ck(list(map(Q,a['intersection_bounds_exact']))==list(map(Q,t['intersection_interval_exact'])),'exact_intersection_endpoints')
for i,keys in [(0,['m','c','absolute_kernel']),(1,['second_m','second_c','second_absolute_kernel'])]:
    for key,j in zip(['median','weight','variation'],keys,strict=True):
        ck(Q(a['blocks'][i][key])==Q(t[j]),'both_exact_medians_weights_and_variations')
for key,other in [('local_budget','local_budget_at_B'),('global_budget','global_budget_at_Sminus1')]:
    ck(all(Q(z)==Q(t[other][k]) for k,z in a[key].items()),'same_original_prefix_budgets')
ck(a['all_twenty_original_components']==v['all_twenty_original_components'],'same_twenty_source_occurrences')
hs,rs=a['replaced_slots']['head'],a['replaced_slots']['composite_radius']
old=json.loads((ROOT/'r753/block_moment.json').read_text())
for i in range(20):
    ck(arb(a['all_retained_centers'][i]).overlaps(arb(v['all_retained_centers'][i])),'same_signed_head_with_multiplicity')
    ck(arb(a['all_retained_radii'][i]).overlaps(arb(v['all_retained_radii'][i])),'same_radius_with_multiplicity')
    if i!=hs:ck(a['all_retained_centers'][i]==old['all_retained_centers'][i],'every_other_head_retained_literally')
    if i!=rs:ck(a['all_retained_radii'][i]==old['all_retained_radii'][i],'every_other_radius_retained_literally')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=arb(v['intersected_reference_F']['lower']),arb(v['intersected_reference_F']['upper'])
ck(alo<blo<bhi<ahi,'direct_independent_physical_inside_primary_aggregate_ball')
maxdiff=max(abs(alo-blo).upper(),abs(ahi-bhi).upper())
ck(maxdiff<arb('2e-305'),'quantified_physical_aggregation_difference')
arows={r['v']:r for r in a['anchor_rows']};compared=[];maxanchor=arb(0)
for r in v['anchors']:
    if r['v'] not in arows:continue
    other=arows[r['v']];f=r['conditional_uniform_F'];lo,hi=arb(f['lower']),arb(f['upper'])
    ck(arb(other['uniform_right_lower'])<lo and hi<arb(other['uniform_left_upper']),'blind_anchor_inside_primary_enclosure')
    for k in ['physical_denominator','Hphys_denominator']:
        ck(other[k]==r[k],'literal_original_full_denominator')
    ck(arb(other['physical_displacement']).overlaps(arb(r['physical_displacement'])),'same_chart_displacement')
    maxanchor=max(maxanchor,abs(arb(other['uniform_right_lower'])-lo).upper(),abs(arb(other['uniform_left_upper'])-hi).upper())
    compared.append(r['v'])
ck(maxanchor<arb('2e-305'),'quantified_all_common_blind_anchor_aggregation_differences')
for q,positive in [('61/120',True),('1021/2000',False),('2543/5000',True),('10209/20000',False)]:
    ck(q in compared,'requested_and_stronger_anchor_independently_compared')
    ck(arb(arows[q]['uniform_right_lower'])>0 if positive else arb(arows[q]['uniform_left_upper'])<0,'required_uniform_exterior_sign')
ck(a['literal_N']==v['literal_N'] and a['gap_barrier_retained']==v['gap_barrier_retained'],'literal_N_and_gap_barrier_retained')
ck(Q(1021,2000)-Q(61,120)==Q(13,6000),'requested_exact_gap')
ck(Q(10209,20000)-Q(2543,5000)==Q(37,20000),'stronger_exact_gap')
ck(not b['independence']['r754_owner_implementation_or_result_read'],'independent_result_sealed_before_owner_read')
ck(a['source_read_snapshot']==b['requested_fixed_input_commit'],'same_fixed_source_snapshot')
out={'scope':'sealed independent exact two-block comparison','program_sha256':sha(Path(__file__)),'sealed_independent_hashes':sealed,'primary_program_sha256':sha(HERE/'two_block_moment.py'),'primary_result_sha256':sha(HERE/'two_block_moment.json'),'maximum_physical_endpoint_difference':st(maxdiff),'maximum_blind_anchor_difference':st(maxanchor),'blind_common_anchors':compared,'conditional_requested_band':['61/120','1021/2000'],'conditional_stronger_band':['2543/5000','10209/20000'],'conditional_stronger_gap_upper':'37/20000','source_read_snapshot':a['source_read_snapshot'],'inherited_supplier_commit_metadata':v['inherited_supplier_commit_metadata'],'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'model_diversity_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('COMPARISON_CHECKS',out['total_checks'],'BLIND_COMMON_ANCHORS',len(compared),'MAX_ENDPOINT_DIFF',st(maxdiff,35),flush=True)
