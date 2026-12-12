"""Compare sealed independent exact moments and complete physical endpoints.

Additional anchors use the sealed independent bounds after sealing and are
recorded separately from its blind nine-anchor implementation review.
"""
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
a=read('block_moment.json');b=read('review/block_moment_review.json')
sealed={'review/block_moment_review.py':'4188e2c3049f85e42164e84d9697b978d4851fa4b8ec00c4c8b5b52a48f678ad',
        'review/block_moment_review.json':'64d8af45bbfc4c2906e4d266a84b067af67b6dccc642d11d32c06b994e5862b1'}
for p,h in sealed.items():ck(sha(HERE/p)==h,'independent_source_result_seals')
for doc,p,key in [(a,'block_moment.py','dependency_sha256'),(b,'review/block_moment_review.py','input_sha256')]:
    ck(sha(HERE/p)==doc['program_sha256'],'actual_program_identity')
    for dep,h in doc[key].items():ck(sha(ROOT/dep)==h,'actual_mathematical_input_identity')
t=b['original_tail'];v=b['physical_consumer']
for k in ['X_K','Z_K','V_K','X_L','V_L','S_KL']:
    ck(Q(a['moments_exact'][k])==Q(t[k+'_exact']),'independent_exact_original_endpoints_weighted_moments_block_sum')
ck(Q(a['moments_exact']['Z_L'])==Q(t['L_original_moments']['Z']),'independent_exact_original_ZL')
for k in ['block_center_exact','block_radius_exact','intersection_center_exact','intersection_radius_exact']:
    ck(Q(a[k])==Q(t[k]),'independent_complete_signed_center_radius')
ck(list(map(Q,a['intersection_bounds_exact']))==list(map(Q,t['intersection_interval_exact'])),'exact_signed_intersection_endpoints')
for k,j in [('median_index','m'),('median_weight_exact','c'),('absolute_variation_exact','absolute_kernel')]:
    ck(Q(a[k])==Q(t[j]),'independent_exact_median_and_variation')
for k,j in [('local_budget','local_budget_at_B'),('global_budget','global_budget_at_Sminus1')]:
    for q in a[k]:ck(Q(a[k][q])==Q(t[j][q]),'independent_original_budget_values')
ck(a['all_twenty_original_components']==v['all_twenty_original_components'],'same_twenty_original_occurrences')
for i in range(20):
    ck(arb(a['all_retained_centers'][i]).overlaps(arb(v['all_retained_centers'][i])),'same_signed_head_with_multiplicity')
    ck(arb(a['all_retained_radii'][i]).overlaps(arb(v['all_retained_radii'][i])),'same_radius_with_multiplicity')
    if i!=19:
        ck(a['all_retained_centers'][i]==v['all_original_centers'][i] and a['all_retained_radii'][i]==v['all_original_radii'][i],
           'every_other_occurrence_literal')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=arb(v['intersected_reference_F']['lower']),arb(v['intersected_reference_F']['upper'])
ck(alo<blo<bhi<ahi,'independent_direct_physical_endpoints_inside_primary_ball')
maxdiff=max(abs(alo-blo).upper(),abs(ahi-bhi).upper())
ck(maxdiff<arb('2e-305'),'physical_aggregation_magnitude_rounding_quantified')
arows={r['v']:r for r in a['anchor_rows']};maxanchor=arb(0)
for r in v['anchors']:
    other=arows[r['v']];f=r['conditional_uniform_F']
    lo,hi=arb(f['lower']),arb(f['upper'])
    ck(arb(other['uniform_right_lower'])<lo and hi<arb(other['uniform_left_upper']),'every_blind_anchor_inside_primary_enclosure')
    for k in ['physical_denominator','Hphys_denominator']:
        ck(other[k]==r[k],'literal_original_denominator_match')
    ck(arb(other['physical_displacement']).overlaps(arb(r['physical_displacement'])),'same_full_chart_displacement')
    maxanchor=max(maxanchor,abs(arb(other['uniform_right_lower'])-lo).upper(),abs(arb(other['uniform_left_upper'])-hi).upper())
ck(maxanchor<arb('2e-305'),'all_blind_anchor_aggregation_differences_quantified')
# These anchors are computed AFTER sealing, separately from the blind review.
cc=v['full_original_chart']
print('CHART_KEYS',list(cc),flush=True)
P,R0,DD,E=map(int,[cc['P'],cc['R0'],cc['D60'],cc['E']])
def x(q):
    q=Q(q);return (P*q+R0)/(DD*q+E)
x0=x(1);m,M=arb(v['slope_lower']),arb(v['slope_upper']);eps=arb('1e-300')
newrad=Q(a['intersection_radius_exact']);rows=[]
for q in map(Q,['61/120','511/1000','1021/2000']):
    ds=aa(x(q)-x0);om=ds*(arb(3)/2-ds.log())
    lo=blo+m*ds-om-eps;hi=bhi+M*ds+om+eps
    if str(q) in arows:
        r=arows[str(q)]
        ck(arb(r['uniform_right_lower'])<lo and hi<arb(r['uniform_left_upper']),'supplementary_anchor_inside_primary_enclosure')
    if q==Q(61,120):ck(lo>0,'supplementary61over120_uniform_positive')
    if q==Q(511,1000):ck(hi<0,'supplementary511over1000_uniform_negative')
    floor=hi-2*aa(newrad)
    rows.append({'v':str(q),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
                 'same_global_residual_only_best_upper':st(floor.lower()),
                 'computed_after_sealing':True})
ck(Q(511,1000)-Q(61,120)==Q(1,375),'stronger_conditional_gap_width_exact')
ck(v['literal_N']==a['literal_N'] and v['gap_barrier_retained']==a['gap_barrier_retained'],'literal_N_and_original_gap_barrier')
ck(not b['independence']['r753_owner_implementation_or_result_read'],'blind_review_owner_results_not_read')
out={'scope':'sealed independent exact comparison with separately labelled supplementary anchors',
     'program_sha256':sha(Path(__file__)),'sealed_independent_hashes':sealed,
     'primary_program_sha256':sha(HERE/'block_moment.py'),'primary_result_sha256':sha(HERE/'block_moment.json'),
     'maximum_physical_endpoint_difference':st(maxdiff),'maximum_blind_anchor_difference':st(maxanchor),
     'blind_common_anchors':len(v['anchors']),'supplementary_after_sealing':rows,
     'conditional_stronger_band':['61/120','511/1000'],'conditional_stronger_gap_upper':'1/375',
     'source_checkout_read_snapshot':a['trureturing_input_commit'],
     'inherited_supplier_commit_metadata':v['inherited_supplier_commit_metadata'],
     'fresh_supplier_to_Lean_linkage_verified':False,
     'no_Lean_acceptance':True,'no_original_pair_exclusion':True,'no_model_diversity_claim':True,
     'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('COMPARISON_CHECKS',out['total_checks'],'MAX_ENDPOINT_DIFF',st(maxdiff,35),flush=True)
for r in rows:print(r['v'],arb(r['uniform_right_lower']).str(26),arb(r['uniform_left_upper']).str(26),flush=True)
