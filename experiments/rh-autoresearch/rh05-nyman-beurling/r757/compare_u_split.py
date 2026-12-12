"""Exact comparison of separately sealed U-split implementations."""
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
def aa(z):
    z=Q(z);return arb(z.numerator)/z.denominator
def st(z,n=220):return z.str(n,more=True)
a=json.loads((HERE/'u_split_moment.json').read_text())
b=json.loads((HERE/'review/u_split_review.json').read_text())
sealed={'review/u_split_review.py':'5521bbf71b9516122fdd170be687a7fa26a057c1505b1f84b00f4a3b7aa6a18f','review/u_split_review.json':'e261e5a1ae2ec26ac06d4bf9a31ac365a8615132df847d61c81e62fc5f595277'}
for p,h in sealed.items():ck(sha(HERE/p)==h,'independent_source_result_seals')
for doc,src,key in [(a,'u_split_moment.py','dependency_sha256'),(b,'review/u_split_review.py','historical_dependency_sha256')]:
    ck(sha(HERE/src)==doc['program_sha256'],'program_identity')
    for p,h in doc[key].items():ck(sha(ROOT/p)==h,'historical_input_identity')
K=2**496
for label,N in zip(['K','U','T','L','J','M','P'],[K,5*K//4,3*K//2,2*K,4*K,8*K,16*K],strict=True):
    for name in ['X','Z','V']:ck(Q(a['moments_exact'][name+'_'+label])==Q(b['original_moments'][str(N)][name]),'exact_original_X_Z_V')
for left,right in zip(a['blocks'],b['new']['blocks'],strict=True):
    for key,other in [('a','a'),('b','b'),('median','m'),('weight','c'),('variation','D'),('sum_exact','S')]:ck(Q(left[key])==Q(right[other]),'exact_split_block_data')
for key in ['center','radius']:ck(Q(a['intersection_'+key+'_exact'])==Q(b['intersection'][key]),'complete_intersection_center_radius')
ck(list(map(Q,a['intersection_bounds_exact']))==list(map(Q,b['intersection']['interval'])),'exact_intersection_endpoints')
ck(Q(a['split_radius_saving_exact'])==Q(b['radius_saving_exact']),'exact_full_radius_saving')
for key in ['local_budget','global_budget']:ck(all(Q(v)==Q(b[key][k]) for k,v in a[key].items()),'same_original_prefix_budgets')
v=b['physical_consumer'];old=json.loads((ROOT/'r756/split_block_moment.json').read_text())
ck(a['all_twenty_original_components']==v['all_twenty_original_components'],'all_twenty_occurrences_with_multiplicity')
hs,rs=a['replaced_slots']['head'],a['replaced_slots']['composite_radius']
for i in range(20):
    ck(arb(a['all_retained_centers'][i]).overlaps(arb(v['all_retained_centers'][i])),'same_signed_head')
    ck(arb(a['all_retained_radii'][i]).overlaps(arb(v['all_retained_radii'][i])),'same_radius')
    if i!=hs:ck(a['all_retained_centers'][i]==old['all_retained_centers'][i],'other_heads_literal')
    if i!=rs:ck(a['all_retained_radii'][i]==old['all_retained_radii'][i],'other_radii_literal')
alo,ahi=map(arb,a['complete_parent_level_bounds']);blo,bhi=arb(v['intersected_reference_F']['lower']),arb(v['intersected_reference_F']['upper'])
ck(alo<blo<bhi<ahi,'independent_direct_physical_endpoints_in_primary_ball')
maxdiff=max(abs(alo-blo).upper(),abs(ahi-bhi).upper());ck(maxdiff<arb('1e-305'),'outward_magnitude_aggregation_difference_retained')
arows={r['v']:r for r in a['anchor_rows']};compared=[];maxanchor=arb(0)
for r in v['anchors']:
    if r['v'] not in arows:continue
    other=arows[r['v']];f=r['conditional_uniform_F'];lo,hi=arb(f['lower']),arb(f['upper'])
    ck(arb(other['uniform_right_lower'])<lo and hi<arb(other['uniform_left_upper']),'blind_anchor_inside_primary_bounds')
    for key in ['physical_denominator','Hphys_denominator']:ck(other[key]==r[key],'full_original_denominators')
    ck(arb(other['physical_displacement']).overlaps(arb(r['physical_displacement'])),'same_chart_displacement')
    maxanchor=max(maxanchor,abs(arb(other['uniform_right_lower'])-lo).upper(),abs(arb(other['uniform_left_upper'])-hi).upper());compared.append(r['v'])
for r in b['additional_anchors']:
    if r['v'] not in arows:continue
    other=arows[r['v']]
    ck(arb(other['uniform_right_lower'])<arb(r['lower']) and arb(r['upper'])<arb(other['uniform_left_upper']),'additional_blind_anchor_inside_primary_bounds')
    compared.append(r['v'])
ck(maxanchor<arb('1e-305'),'bounded_blind_anchor_aggregation_difference')
for q,positive in [('509/1000',True),('5101/10000',False)]:
    ck(q in compared,'requested_anchors_independently_computed')
    ck(arb(arows[q]['uniform_right_lower'])>0 if positive else arb(arows[q]['uniform_left_upper'])<0,'requested_uniform_exterior_signs')
ck(a['literal_N']==b['literal_N'] and a['gap_barrier_retained']==b['gap_barrier_retained'],'literal_N_and_gap_barrier')
ck(Q(5101,10000)-Q(509,1000)==Q(11,10000),'requested_gap_exact')
ck(Q(20403,40000)-Q(5091,10000)==Q(39,40000),'stronger_tested_gap_exact')
ck(a['strongest_tested_conditional_band']==['5091/10000','20403/40000'],'reported_tested_band')
ck(b['no_current_producer_source_or_result_or_note_read'],'independent_result_sealed_before_producer_read')
ck(a['source_read_snapshot']==v['requested_fixed_input_commit'],'inherited_source_read_snapshot_matches')
ck(all(not a[k] for k in ['universal_prefix_validity_verified','physical_source_realization_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used']),'explicit_claim_boundaries')
def leading(a,b):return 1/a**2+1/b**2-8/(a+b)**2
oldD=leading(Q(1),Q(2));splitD=leading(Q(1),Q(3,2))+leading(Q(3,2),Q(2))
ck((oldD,splitD,oldD-splitD)==(Q(13,36),Q(9077,44100),Q(1712,11025)),'first_split_leading_coefficients')
next1=leading(Q(1),Q(3,2))-leading(Q(1),Q(5,4))-leading(Q(5,4),Q(3,2))
next2=leading(Q(3,2),Q(2))-leading(Q(3,2),Q(7,4))-leading(Q(7,4),Q(2))
ck(next1==Q(19136,245025) and next2==Q(37568,1863225),'literal_U_split_and_old_alternative_coefficients')
out={'scope':'sealed independent U-split comparison','program_sha256':sha(Path(__file__)),'sealed_hashes':sealed,'primary_program_sha256':sha(HERE/'u_split_moment.py'),'primary_result_sha256':sha(HERE/'u_split_moment.json'),'maximum_physical_endpoint_difference':st(maxdiff),'maximum_blind_anchor_difference':st(maxanchor),'blind_common_anchors':sorted(set(compared)),'conditional_requested_band':['509/1000','5101/10000'],'primary_stronger_tested_band':a['strongest_tested_conditional_band'],'primary_stronger_tested_gap_upper':'39/40000','radius_reduction_percent':st(100*(1-aa(Q(a['intersection_radius_exact'])/Q(a['prior_radius_exact'])))),'first_split_leading_coefficients':list(map(str,[oldD,splitD,oldD-splitD])),'next_split_leading_savings':list(map(str,[next1,next2])),'next_split_leading_gain_ratio':str(next1/next2),'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'model_diversity_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('COMPARISON_CHECKS',out['total_checks'],'COMMON_BLIND_ANCHORS',len(set(compared)),'MAX_ENDPOINT_DIFF',st(maxdiff,35),'NEXT_COEFFICIENTS',next1,next2,flush=True)
