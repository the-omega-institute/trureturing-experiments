"""Compare sealed directed implementations and their complete physical consumers."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())
count=0
def ck(v,k):
    global count
    assert v,k
    count+=1
main,review=rd('left512.json'),rd('review/left512_review.json')
ck(sha(HERE/'review/left512_review.py')=='6a19b9bed285e5255f9b3a2e5f8acafabcb61195333da25a20a2b24009a984a9','independent_code_seal')
ck(sha(HERE/'review/left512_review.json')=='792d423295734157bdb75eb1f15d9e1878ca23d263076733ee06717771742166','independent_result_seal')
for doc,p in [(main,'left512.py'),(review,'review/left512_review.py')]:
    ck(sha(HERE/p)==doc['program_sha256'],'own_program_identity')
    for rel,digest in doc['dependency_sha256'].items():
        ck(sha(HERE.parent/rel)==digest,'direct_dependency_identity')
for k in ['new_node_count','last_head_j','first_strict_remaining_j','cumulative_head_terms',
          'spacing','weight','literal_N','gap_barrier_retained','all_twenty_original_components']:
    ck(main[k]==review[k],'same_literal_'+k)
ck(main['last_head_j']==-123748 and main['first_strict_remaining_j']==-123749,'actual_acquired_and_strict_endpoints')
for p,r in zip(main['nodes'],review['nodes'],strict=True):
    ck(p['j']==r['j'] and p['coordinate']==r['coordinate'] and p['weight']==r['weight'],'same_fresh_physical_node')
    ck(arb(p['value']).contains(arb(r['value'])),'independent_finite_source_node_contained')
ck(arb(main['fresh_signed_head']).contains(arb(review['fresh_signed_head'])),
   'independent_fresh_head_contained')
# Each cumulative head encloses the same inherited uncertain input. Decimal
# radius rounding can enlarge either enclosure independently; inclusion of
# one rounded cumulative ball in the other is not a mathematical obligation.
ck(arb(main['signed_head']).overlaps(arb(review['signed_head'])), 'cumulative_uncertain_heads_overlap')
ck(abs(arb(main['signed_head']).mid()-arb(review['signed_head']).mid())<arb('1e-899'),
   'cumulative_head_midpoint_rounding_bounded')
for p,r in [('selected_complete_remainder','complete_strict_remainder'),
            ('global_finite_cubic_cap','complete_global_cubic_cap'),('new_composite_radius','complete_composite_radius')]:
    ck(arb(main[p]).overlaps(arb(review[r])),'complete_infinite_radius_agrees')
diffs=[]
for i,(p,r) in enumerate(zip(main['complete_parent_level_bounds'],review['complete_parent_level_bounds'],strict=True)):
    ck(arb(p)<arb(r) if i==0 else arb(r)<arb(p),'direct_parent_endpoint_inside_ball')
    delta=abs(arb(p)-arb(r));diffs.append(delta)
    ck(delta<arb('3e-305'),'parent_endpoint_rounding_difference')
mp={row['v']:row for row in main['anchor_rows']};rp={row['v']:row for row in review['anchor_rows']}
ck(mp.keys()==rp.keys(),'all_ten_common_anchors')
for v in mp:
    p,r=mp[v],rp[v]
    for k in ['physical_denominator','Hphys_denominator']:
        ck(p[k]==r[k],'same_full_denominator')
    for k in ['window_coordinate','physical_displacement']:
        ck(arb(p[k]).overlaps(arb(r[k])),'same_anchor_in_original_W')
    ck(arb(p['LEFT_only_best_upper']).overlaps(arb(r['LEFT_remainder_only_best_upper'])),'same_individual_supplier_stopping_floor')
    ck(arb(p['uniform_right_lower'])<arb(r['uniform_right_lower']),'main_positive_lower_conservative')
    ck(arb(p['uniform_left_upper'])>arb(r['uniform_left_upper']),'main_negative_upper_conservative')
for rows in [mp,rp]:
    ck(arb(rows['101/200']['uniform_right_lower'])>0,'requested_positive')
    ck(arb(rows['253/500']['uniform_right_lower'])>0,'stronger_tested_positive')
    ck(arb(rows['39/76']['uniform_left_upper'])<0,'requested_negative')
    ck(arb(rows['20/39']['uniform_left_upper'])>0,'next_anchor_certificate_inconclusive')
ck(arb(mp['20/39']['LEFT_only_best_upper'])<0,'LEFT_only_next_anchor_not_excluded')
ck(arb(mp['21/41']['LEFT_only_best_upper'])>0,'LEFT_only_later_anchor_obstruction')
ck(Q(39,76)-Q(101,200)==Q(31,3800),'exact_requested_width')
ck(Q(39,76)-Q(253,500)==Q(17,2375),'exact_stronger_width')
next_count=576
next_cap=sum((arb(v)*(-arb(p)*next_count/360).exp()
              for p,v in enumerate(review['strict_direct_cap_terms'],1)),arb(0))
ck(0<next_cap<arb(main['selected_complete_remainder']),'prospective_complete_cap_only')
ck(-123748-next_count==-124324,'prospective_acquisition_endpoint')
out={'program_sha256':sha(Path(__file__)),'main_sha256':sha(HERE/'left512.json'),
     'independent_code_sha256':sha(HERE/'review/left512_review.py'),
     'independent_result_sha256':sha(HERE/'review/left512_review.json'),
     'common_anchors':list(mp),'maximum_parent_endpoint_difference':max(diffs).str(180,more=True),
     'requested_conditional_width':'31/3800','stronger_conditional_width':'17/2375',
     'prospective_only':{'fresh_nodes':next_count,'first_new_j':-123749,'last_new_j':-124324,
                         'first_strict_remaining_j':-124325,'complete_direct_cap':next_cap.str(180,more=True),
                         'nodes_acquired':False,'future_anchor_sign_certified':False},
     'checks':count,'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'compare_left512.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
