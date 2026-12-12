"""Compare sealed independently authored complete source reconstructions."""
from collections import Counter
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
a=json.loads((HERE/'second_cubic.json').read_text())
b=json.loads((HERE/'review/second_odd_review.json').read_text())
for p,h in [('review/second_odd_review.py','15b8e505f7469088649c41ef4d66735072f8d3709664f80ae5c4175f3a22898f'),('review/second_odd_review.json','66c2ff63d1adc2093b52ca2e79a36c9d194a7213d53de5a8b86d0ada43738483')]:
    ck(sha(HERE/p)==h,'review_seal_before_producer_access')
for d in [a,b]:
    for p,h in d['dependency_sha256'].items():ck(sha(HERE.parent/p)==h,'all_current_dependency_hashes')
for ka,kb in [('selected_complete_cubic_remainder','new_second_odd_left_cap'),('point_width_ratio','point_width_ratio')]:
    ck(arb(a[ka]).overlaps(arb(b[kb])),'independent_complete_cap_or_width_overlap')
for x,y in zip(a['complete_parent_level_bounds'],b['complete_parent_level_bounds'],strict=True):
    ck(arb(x).overlaps(arb(y)),'both_full_physical_parent_endpoints')
by={r['v']:r for r in b['anchor_rows']}
for row in a['anchor_rows']:
    other=by[row['v']]
    for k,kb in [('displacement','distance'),('window_coordinate','window'),('level_lower','lower'),('level_upper','upper'),('uniform_left_upper','uniform_left_upper'),('fixed_second_odd_left_only_certificate_floor','second_odd_left_only_floor')]:
        ck(arb(row[k]).overlaps(arb(other[kb])),'independent_anchor_or_endpoint_floor')
    ck(row['denominator_digits']==other['denominator_digits'],'literal_physical_and_Harg_denominators')
    if row['v'] in ['8/15','9/17']:
        ck(arb(row['uniform_left_upper'])<0,'both_conditional_uniform_root_screens')
    if row['v']=='1/2':ck(arb(row['fixed_second_odd_left_only_certificate_floor'])>arb('2.2209e-296'),'strict_fixed_supplier_stopping_floor')
ck(a['new_node_count']==b['new_node_count']==0,'no_reacquisition')
ck(not a['Lean_acceptance_claimed'] and not b['Lean_acceptance_claimed'],'no_Lean_acceptance')
out={'scope':'complete original-source and endpoint comparison','program_sha256':sha(Path(__file__)),'input_sha256':{p:sha(HERE/p) for p in ['second_cubic.py','second_cubic.json','review/second_odd_review.py','review/second_odd_review.json']},'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'compare_second.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('numeric_summary',json.dumps({r['v']:{k:arb(r[k]).str(22) for k in ['level_upper','uniform_left_upper','fixed_second_odd_left_only_certificate_floor']} for r in a['anchor_rows']}))
