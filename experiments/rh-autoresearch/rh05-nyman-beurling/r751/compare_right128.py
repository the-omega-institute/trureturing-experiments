"""Compare independently sealed RIGHT128 source and physical enclosures."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())
def st(v,n=180):return v.str(n,more=True)
def rightfloor(row):
    return row['RIGHT128_only_best_upper'] if 'RIGHT128_only_best_upper' in row else row['same_residual_only_best_uppers']['RIGHT128']
a,b=rd('right128.json'),rd('review/right128_review.json')
ck(sha(HERE/'review/right128_review.py')=='0a8feaaad2a17ba7a3691df2d05929037e9308fd8e778b3dfc502f52e40eeead',
   'sealed_independent_source')
ck(sha(HERE/'review/right128_review.json')=='4ce611b9406ee14af19df707a0d9c828eab34aea7574d2408d2846908b580013',
   'sealed_independent_result')
for doc,p in [(a,'right128.py'),(b,'review/right128_review.py')]:
    ck(sha(HERE/p)==doc['program_sha256'],'actual_program_identity')
    for q,h in doc['dependency_sha256'].items():
        ck(sha(HERE.parent/q)==h,'actual_mathematical_input_identity')
for key in ['new_node_count','first_head_j','last_head_j','first_strict_remaining_j','spacing','weight']:
    ck(a[key]==b[key],'same_actual_grid_and_physical_weight')
ck(a['total_head_terms']==b['cumulative_head_terms']==128,'same_complete_RIGHT128_bank')
for x,y in zip(a['nodes'],b['nodes'],strict=True):
    ck(x['j']==y['j'] and x['coordinate']==y['coordinate'] and x['weight']==y['weight'],
       'same32_original_nodes')
    ck(arb(x['value']).contains(arb(y['value'])),'independent_sevenjet_inside_paired_node')
ck(arb(a['fresh_signed_head']).contains(arb(b['fresh_signed_head'])),
   'independent_fresh_head_enclosed')
ck(arb(a['signed_head']).overlaps(arb(b['signed_head'])),'outward_cumulative_heads_overlap')
for x,y in [('selected_complete_remainder','complete_strict_remainder'),
            ('integral_cap','complete_integral_cap'),('geometric_cap','complete_geometric_cap'),
            ('strict_next_ratio','complete_geometric_ratio'),('new_composite_radius','complete_composite_radius')]:
    ck(arb(a[x]).overlaps(arb(b[y])),'same_entire_tail_and_composite_suppliers')
ck(a['all_twenty_original_components']==b['all_twenty_original_components']
   and len(a['all_retained_centers'])==len(a['all_retained_radii'])==20,
   'same_twenty_occurrence_consumer')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=map(arb,b['complete_parent_level_bounds'])
ck(alo<blo<bhi<ahi<0,'independent_direct_endpoints_inside_primary_ball')
endpoint_difference=max(abs(alo-blo).upper(),abs(ahi-bhi).upper())
ck(endpoint_difference<arb('1.5e-305'),'complete_endpoint_rounding_difference')
arows={r['v']:r for r in a['anchor_rows']};brows={r['v']:r for r in b['anchor_rows']}
common=sorted(set(arows)&set(brows),key=Q)
for v in common:
    x,y=arows[v],brows[v]
    ck(x['physical_denominator']==y['physical_denominator']
       and x['Hphys_denominator']==y['Hphys_denominator'],'literal_original_full_denominators')
    ck(arb(x['window_coordinate']).overlaps(arb(y['window_coordinate'])),
       'same_original_window_anchor')
    for key in ['uniform_right_lower','uniform_left_upper']:
        ck(abs(arb(x[key])-arb(y[key]))<arb('1.5e-305'),'uniform_exterior_sign_agreement')
    ck(abs(arb(rightfloor(x))-arb(rightfloor(y)))<arb('1e-470'),
       'same_fixed_complement_stopping_floor')
for doc in [a,b]:
    rows={r['v']:r for r in doc['anchor_rows']}
    ck(arb(rows['1013/2000']['uniform_right_lower'])>arb('4.05776e-299'),
       'stronger_positive_uniform_exterior_sign')
    ck(arb(rows['81/158']['uniform_left_upper'])<arb('-5.50834e-300'),
       'requested_negative_uniform_exterior_sign')
    ck(arb(rightfloor(rows['61/119']))<0,
       'RIGHT128_refinement_not_floor_blocked_at61_119')
    ck(arb(rightfloor(rows['21/41']))>arb('3.68518e-298'),
       'RIGHT128_alone_floor_blocked_at21_41')
    ck(doc['literal_N']=='ceil(1/(2Delta))' and doc['both_anchored_errors_retained']
       and not doc['Lean_acceptance_claimed'] and not doc['original_pair_excluded']
       and not doc['universal_prefix_validity_verified']
       and not doc['physical_source_realization_verified'],'all_original_conditional_boundaries')
width=Q(81,158)-Q(1013,2000)
ck(width==Q(973,158000)>0,'exact_conditional_chart_band_width')
out={'scope':'independent directed RIGHT128 comparison, not Lean acceptance',
     'program_sha256':sha(Path(__file__)),'primary_program_sha256':sha(HERE/'right128.py'),
     'primary_result_sha256':sha(HERE/'right128.json'),
     'review_program_sha256':sha(HERE/'review/right128_review.py'),
     'review_result_sha256':sha(HERE/'review/right128_review.json'),
     'node_count':32,'common_anchor_count':len(common),'common_anchors':common,
     'maximum_physical_endpoint_difference':st(endpoint_difference),
     'conditional_chart_band':['1013/2000','81/158'],'conditional_width':str(width),
     'Lean_acceptance_claimed':False,'original_pair_excluded':False,
     'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
