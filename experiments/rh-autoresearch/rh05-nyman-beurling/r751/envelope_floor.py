"""Complete sampled-envelope refinement and its fixed-complement stopping floor.

No additional physical source node is acquired. This is directed finite
evidence for a conditional analytic estimate, not a Lean result.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=5120
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x,n=180):return x.str(n,more=True)
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
d=json.loads((HERE/'right128.json').read_text())
D=aa(d['D']);n=2**488+1;h=w=aa(Q(1,360));T=(-120678*h).exp()
ck(n*T>3 and D>0,'whole_logarithmic_halfline_domain')
def caps(t):
    first=t*h.exp();r=(3*h-n*first*h.expm1()).exp()
    ck(0<r<1,'complete_strict_geometric_majorant')
    I=w/h*D*(-n*t).exp()*(t*t+2*t/n+2/arb(n)**2)
    G=w*D*n*first**3*(-n*first).exp()/(1-r)
    return I,G
prefix=arb(0);rows=[];previous=None
for m in range(129):
    t=T*(m*h).exp();I,G=caps(t);bound=prefix+min(I.upper(),G.upper())
    if previous is not None:
        ck(bound<previous,'complete_finite_envelope_cap_decreases')
    ck(prefix<bound,'all_caps_retain_positive_infinite_continuation')
    if m in [0,1,8,32,128]:
        rows.append({'explicit_envelope_terms':m,'complete_cap':st(bound),
                     'finite_prefix_lower':st(prefix.lower())})
    previous=bound
    if m<128:
        first=t*h.exp();prefix+=w*D*n*first**3*(-n*first).exp()
ck(prefix>0,'positive128_term_envelope_lower_sum')
radius=arb(d['selected_complete_remainder'])
ck(arb(rows[0]['complete_cap']).overlaps(radius),'same_current_complete_cap')
byv={r['v']:r for r in d['anchor_rows']}
floor=arb(byv['61/119']['individual_current_upper'])-radius+prefix.lower()
ck(floor>arb('4.5e-299'),'even_exact_same_envelope_cannot_certify61_119')
full=arb(d['retained_two_suppliers']['full_infinite_source_tail'])
current=arb(byv['21/41']['individual_current_upper'])
target=(full-current).lower()
ck(0<target<full,'full_K496_tail_contraction_target')
out={'scope':'complete positive-envelope caps and certificate stopping floor',
     'program_sha256':sha(Path(__file__)),'input_result_sha256':sha(HERE/'right128.json'),
     'strict_first_remaining_j':-120677,'new_physical_nodes_acquired':0,
     'envelope_rows':rows,'envelope_partial128_lower':st(prefix.lower()),
     'same_envelope_best_upper_floor_at61_119':st(floor.lower()),
     'full_K496_source_radius':st(full),'source_radius_needed_below_at21_41':st(target),
     'required_fractional_full_source_reduction':st((current/full).upper()),
     'oracle_reasoning':{'task_id':'576bb3e8-6b44-403e-b5dc-7e64fd858bef',
                         'native_exit':0,'terminal':'COMPLETE',
                         'observed_model_switcher':'gpt_6_pro','observed_model_effort':'pro',
                         'numerical_or_Lean_validation':False},
     'Lean_acceptance_claimed':False,'original_pair_excluded':False,
     'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'envelope_floor.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'],'ENVELOPE_FLOOR',st(floor,32),
      'FULL_SOURCE_TARGET',st(target,32),'REQUIRED_REDUCTION',st(current/full,32))
