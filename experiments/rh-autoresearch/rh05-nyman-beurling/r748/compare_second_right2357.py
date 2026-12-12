"""Compare separately sealed implementations without treating ball centers as exact."""
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())
count=0
def ck(p,k):
 global count
 assert p,k
 count+=1
main=rd('second_right2357.json');review=rd('review/second_right2357_review.json')
ck(sha(HERE/'review/second_right2357_review.py')=='55821d585b70a2f15d25e3b4100251bd65c8c5aa6cd57732407c8ac5839bc893','independent_code_seal')
ck(sha(HERE/'review/second_right2357_review.json')=='0c5240004aef6bd31757239e3191144b20c6782a3329da7c45ada9508e6bd3c5','independent_result_seal')
for doc,p in [(main,'second_right2357.py'),(review,'review/second_right2357_review.py')]:
 ck(doc['program_sha256']==sha(HERE/p),'own_program_identity')
 for rel,h in doc['dependency_sha256'].items():ck(sha(HERE.parent/rel)==h,'direct_dependency_identity')
ck(main['new_node_count']==1 and review['new_j']==main['last_acquired_j']==2357,'one_same_native_node')
ck(main['first_strict_omitted_j']==review['first_strict_remaining_j']==2359,'same_strict_complete_endpoint')
for k in ['K_bits','index_step','spacing','weight','literal_N','gap_barrier_retained','all_twenty_original_components']:
 ck(main[k]==review[k],'same_literal_'+k)
ck(arb(main['signed_new_head']).contains(arb(review['native_node'])),'direct_finite_source_node_contained')
for m,r in [('complete_strict_remainder','complete_strict_remainder'),('strict_ratio','strict_geometric_ratio')]:
 ck(arb(main[m]).overlaps(arb(review[r])),'complete_tail_agrees_'+m)
differences=[]
for i,(m,r) in enumerate(zip(main['complete_parent_level_bounds'],review['complete_parent_level_bounds'],strict=True)):
 ck(arb(m)<arb(r) if i==0 else arb(r)<arb(m),'direct_endpoint_inside_ball')
 diff=abs(arb(m)-arb(r));differences.append(diff)
 ck(diff<arb('3e-305'),'parent_rounding_difference_bounded')
mr={r['v']:r for r in main['anchor_rows']};rr={r['v']:r for r in review['anchor_rows']}
for v in sorted(mr.keys()&rr.keys()):
 a,b=mr[v],rr[v]
 for k in ['physical_denominator','Hphys_denominator']:ck(a[k]==b[k],'full_exact_denominator')
 for k in ['window_coordinate','physical_displacement','second_right_only_best_upper']:
  ck(arb(a[k]).overlaps(arb(b[k])),'exact_anchor_or_floor_agrees')
 ck(arb(a['uniform_right_lower'])<arb(b['uniform_right_lower']),'positive_margin_conservative')
 ck(arb(a['uniform_left_upper'])>arb(b['uniform_left_upper']),'negative_margin_conservative')
for d in [mr,rr]:
 ck(arb(d['101/200']['uniform_right_lower'])>0,'requested_positive')
 ck(arb(d['58/113']['uniform_left_upper'])<0,'requested_negative')
 ck(arb(d['20/39']['second_right_only_best_upper'])>0,'fixed_complement_stopping_obstruction')
out={'program_sha256':sha(Path(__file__)),'main_sha256':sha(HERE/'second_right2357.json'),'independent_code_sha256':sha(HERE/'review/second_right2357_review.py'),'independent_result_sha256':sha(HERE/'review/second_right2357_review.json'),'common_anchors':sorted(mr.keys()&rr.keys()),'maximum_parent_endpoint_difference':max(differences).str(180,more=True),'checks':count,'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'compare_second_right2357.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
