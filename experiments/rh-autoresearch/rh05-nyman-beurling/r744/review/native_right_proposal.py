"""Next-supplier bounds only; no evaluation of the native RIGHT2356 source."""
from collections import Counter
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
ctx.prec=4096
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def st(v):return v.str(200,more=True)
old=rd('r696/refined_source.json')
base=rd('r645/refined_source.json')
second=rd('r742/second_right_discrete.json')
ck(old['historical_integrand_K_bits']==488 and base['K_bits']==488 and base['right']==2352,'fullK488_native_boundary')
ck(old['historical_right_last_included_j']==2352 and old['first_strict_omitted_j']==2356
   and old['right_coset_index_step']==4 and old['right_coset_coordinate_spacing']=='1/90','strict_native_coset')
ck(second['last_acquired_j']==2355 and second['first_strict_omitted_j']==2357
   and second['index_step']==2 and second['weight']=='1/360','second_odd_coset_separate')
ck((2356-2352)%4==0 and 2356%2==0,'candidate_not_in_second_odd_coset')
def W(j):
    t=(arb(j)/360).exp()
    return 5*t**3*(-t).exp()/(17280*(-(-t).expm1())**2)
def R(j):
    t=(arb(j)/360).exp()
    return 5*(-t).exp()*(t*t+2*t+2)/(192*(-(-t).expm1())**2)
head_cap=W(2356)
old_remainder=R(2356)
old_total=head_cap+old_remainder
ck(arb(old['error_components']['right']).contains(old_total),'old_complete_unsigned_right_reproduced')
ck(arb(old['first_head_absolute_cap']).contains(head_cap)
   and arb(old['complete_after_head_tail']).contains(old_remainder),'old_head_and_tail_reproduced')
T=(arb(2360)/360).exp()
h=arb(1)/90
q=h.exp()
ratio=(3*h-T*(q-1)).exp()
ck(T>3 and 0<ratio<1,'strict_discrete_geometric_domain')
new_tail=W(2360)/(1-ratio)
ck(0<new_tail<old_remainder,'complete_native_strict_remainder_improved')
minimum_gain=old_total-new_tail-head_cap
maximum_gain=old_total-new_tail+head_cap
ck(0<minimum_gain<maximum_gain,'rigorous_gain_range_without_source_value')
primary=json.loads((HERE/'left448_review.json').read_text())
row=next(r for r in primary['anchor_rows'] if r['v']=='18/35')
current_upper=arb(row['uniform_left_upper'])
needed_signed_value=current_upper+new_tail-old_total
ck(-head_cap<needed_signed_value<head_cap,'candidate_can_but_need_not_certify_18_35')
paths=['r696/refined_source.json','r696/refine_right_tail.py','r645/refined_source.json',
       'r742/second_right_discrete.json','r744/review/left448_review.json']
out={'scope':'native fullK488 RIGHT2356 proposal; no actual native source evaluation',
 'program_sha256':sha(Path(__file__)),
 'dependency_sha256':{p:sha(ROOT/p) for p in paths},'native_K_bits':488,'last_acquired_j':2352,
 'proposed_new_j':2356,'proposed_next_strict_j':2360,'index_step':4,'spacing':'1/90','weight':'1/360',
 'old_head_absolute_cap':st(head_cap),'old_after_head_complete_remainder':st(old_remainder),
 'old_complete_right_radius':st(old_total),'proposed_complete_strict_tail_cap':st(new_tail),
 'proposed_strict_tail_ratio':st(ratio),'guaranteed_minimum_certificate_gain':st(minimum_gain),
 'maximum_possible_certificate_gain':st(maximum_gain),
 'required_signed_2356_lower_for_18_35':st(needed_signed_value),
 'actual_source_value_acquired':False,'primary_adopted':False,'Lean_acceptance_claimed':False,
 'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'native_right_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for k in ['proposed_complete_strict_tail_cap','guaranteed_minimum_certificate_gain','maximum_possible_certificate_gain','required_signed_2356_lower_for_18_35']:
    print(k,arb(out[k]).str(40))
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'native_right_proposal.json'))
