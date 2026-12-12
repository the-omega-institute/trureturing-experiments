"""Compare sealed independent direct coefficients and complete physical bounds."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.set_int_max_str_digits(100000)
ctx.prec=60000
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())
def st(x):return x.str(180,more=True)
review_source='b8ff15d0702ba130c8ddd55eaa0eb05b3b5761a603218e4f5ef77b2201058847'
review_result='c194cf5880fe5215ed8f44d69e9b6019acffd34f328b7a9601014862d8c2f33e'
ck(sha(HERE/'review/native_right_review.py')==review_source,'independent_source_seal')
ck(sha(HERE/'review/native_right_review.json')==review_result,'independent_result_seal')
a,b=rd('native_right.json'),rd('review/native_right_review.json')
for doc,source in [(a,'native_right.py'),(b,'review/native_right_review.py')]:
    ck(sha(HERE/source)==doc['program_sha256'],'current_program_identity')
    for path,digest in doc['dependency_sha256'].items():
        ck(sha(ROOT/path)==digest,'current_supplier_identity')
    ck(doc['K_bits']==488 and doc['weight']=='1/360' and doc['index_step']==4 and doc['spacing']=='1/90',
       'native_carrier_and_physical_weight')
    ck(not doc['Lean_acceptance_claimed'] and not doc['original_pair_excluded'] and not doc['shift61_used']
       and not doc['universal_prefix_validity_verified'] and not doc['physical_source_realization_verified']
       and doc['verified_milestone_delta']==0,'claim_strength_boundary')
ck(a['last_acquired_j']==b['new_j']==2356 and a['first_strict_omitted_j']==b['first_strict_remaining_j']==2360,
   'strict_acquired_endpoint')
av,bv=arb(a['signed_new_head']),arb(b['native_node'])
ck(av.overlaps(bv) and abs(av-bv)<arb('1e-900'),'paired_and_direct_four_agree')
ck(arb(b['complete_finite_K_after_n4_cap'])<arb('1e-1504'),'entire_finite_K_not_four_term_truncation')
ar,br=arb(a['complete_strict_remainder']),arb(b['complete_native_strict_remainder'])
ck(ar.overlaps(br) and abs(ar-br)<arb('1e-475'),'complete_strict_grid_caps_agree')
for key in ['LEFT448_head_retained','LEFT448_remainder_retained','RIGHT96_head_retained','RIGHT96_remainder_retained',
            'all_twenty_original_components','retained_gap_barrier','literal_N','both_anchored_errors_retained']:
    ck(a[key]==b[key],'retained_actual_supplier_identity')
parent_diff=[]
for i,(outer,inner) in enumerate(zip(a['complete_parent_level_bounds'],b['complete_parent_level_bounds'],strict=True)):
    outer,inner=arb(outer),arb(inner)
    ck(abs(outer-inner)<arb('1e-304'),'physical_endpoint_ball_vs_direct_difference')
    ck(outer<inner if i==0 else inner<outer,'independent_endpoint_inside_producer_ball')
    parent_diff.append(st(abs(outer-inner).upper()))
rows={r['v']:r for r in b['anchor_rows']}
for row in a['anchor_rows']:
    other=rows[row['v']]
    ck(row['denominator_digits']==other['denominator_digits'],'full_denominator_sizes')
    for key in ['window_coordinate','physical_displacement','uniform_right_lower','uniform_left_upper']:
        x,y=arb(row[key]),arb(other[key])
        if key.startswith('uniform'):
            ck(abs(x-y)<arb('1e-304'),'uniform_margin_implementation_agreement')
        else:ck(x.overlaps(y),'exact_chart_coordinate_agreement')
    ck(arb(row['uniform_right_lower'])<arb(other['uniform_right_lower'])
       and arb(other['uniform_left_upper'])<arb(row['uniform_left_upper']),'independent_anchor_bounds_inside_producer')
for doc in [a,b]:
    rows2={r['v']:r for r in doc['anchor_rows']}
    ck(arb(rows2['503/1000']['uniform_right_lower'])>0 and arb(rows2['18/35']['uniform_left_upper'])<0,
       'requested_both_uniform_signs')
    ck(arb(rows2['63/125']['uniform_right_lower'])>0,'stronger_positive_uniform_sign')
    ck(arb(rows2['101/200']['uniform_right_lower'])<0<arb(rows2['101/200']['uniform_left_upper']),
       'failed_stronger_sign_is_inconclusive')
    ck(arb(rows2['19/37']['uniform_left_upper'])>2*ar,'native_RIGHT_tail_only_stopping_floor')
ck(Q(18,35)-Q(63,125)==Q(9,875),'stronger_conditional_chart_width')
out={'scope':'sealed independent direct-four versus full Euclidean/jet node and complete physical reconstruction',
     'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(HERE/p) for p in
      ['native_right.py','native_right.json','review/native_right_review.py','review/native_right_review.json']},
     'independent_source_seal':review_source,'independent_result_seal':review_result,
     'node_discrepancy_cap':st(abs(av-bv).upper()),'parent_endpoint_discrepancies':parent_diff,
     'complete_twenty_occurrences_retained':True,'shared_Arb_exact_input_and_inherited_suppliers':True,
     'independent_node_uses_no_inherited_evaluator':True,'model_diverse_numerical_review_claimed':False,
     'Lean_acceptance_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'compare_native_right.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'],'node_diff',arb(out['node_discrepancy_cap']).str(25))
print('parent_endpoint_discrepancies',*[arb(v).str(25) for v in parent_diff])
