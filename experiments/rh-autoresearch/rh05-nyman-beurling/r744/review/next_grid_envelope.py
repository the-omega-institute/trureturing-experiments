"""Diagnostic only: sum the pointwise minimum of two complete LEFT envelopes.

No new source values and no adoption into the primary LEFT448 certificate.
"""
from collections import Counter
from fractions import Fraction as F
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
def ab(q):
    q=F(q)
    return arb(q.numerator)/q.denominator
def st(v):return v.str(200,more=True)
inp=rd('r519/input.json')
prefix=rd('r737/signed_composite_left.json')['prefix_budgets']
K,L=2**488,2**496
S=int(inp['S'])
mu=ab(F(1,6*S*S))
a=abs(ab(F(int(inp['a_num']),int(inp['a_den']))))
c2=ab(prefix[str(L)]['C2'])
c3=ab(F(prefix[str(K)]['C3'])+F(prefix[str(L)]['C3']))
A,B,C3=mu/2,c2/arb(1).exp(),a*c3/6
D=mu*(L*(L+1)-K*(K+1))/4+c2*L+C3
h=w=ab(F(1,360))
T=ab(F(-123684,360)).exp()
ck(A>0 and B>0 and C3>0 and D>C3,'positive_coefficients')
root=(B+(B*B+4*A*(D-C3)).sqrt())/(2*(D-C3))
index=(T/root).log()/h
floor=index.floor().unique_fmpz()
ck(floor is not None and floor>=1,'exact_split_integer')
M=int(floor)
def signed_difference(t):return (D-C3)*t*t-B*t-A
ck(signed_difference(T*(-M*h).exp())>0,'last_direct_node_strict')
ck(signed_difference(T*(-(M+1)*h).exp())<0,'first_cubic_node_strict')
def geom(p):return T**p/(p*h).expm1()
direct=w*(A*geom(1)+B*geom(2)+C3*geom(3))
cubic=w*D*geom(3)
direct_head=w*(A*geom(1)*(1-(-M*h).exp())+B*geom(2)*(1-(-2*M*h).exp())
               +C3*geom(3)*(1-(-3*M*h).exp()))
cubic_tail=w*D*geom(3)*(-3*M*h).exp()
mixed=direct_head+cubic_tail
ck(0<mixed<direct<cubic,'mixed_improves_minimum_of_complete_totals')
gain=direct-mixed
main=json.loads((HERE/'left448_review.json').read_text())
ck(arb(main['selected_complete_remainder']).contains(direct),'primary_direct_cap_identity')
old=next(r for r in main['anchor_rows'] if r['v']=='18/35')
new_hi=arb(old['uniform_left_upper'])-gain
ck(new_hi>0,'mixed_cap_still_fails_18_35_negative_certificate')
rows=[]
for delta in [-2,-1,0,1,2]:
    m=M+delta
    bound=w*(A*geom(1)*(1-(-m*h).exp())+B*geom(2)*(1-(-2*m*h).exp())
               +C3*geom(3)*(1-(-3*m*h).exp())+D*geom(3)*(-3*m*h).exp())
    ck(bound>=mixed or abs(bound-mixed)<arb('1e-1200'),'adjacent_split_minimization')
    rows.append({'last_direct_k':m,'bound':st(bound)})
out={'scope':'diagnostic future pointwise-min strict grid only; not adopted in primary consumer',
 'program_sha256':sha(Path(__file__)),
 'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r737/signed_composite_left.json','r744/review/left448_review.json']},
 'last_direct_k':M,'first_cubic_k':M+1,'crossing_index':st(index),'T_times_L':st(T*L),
 'direct_cap':st(direct),'global_cubic_cap':st(cubic),'mixed_cap':st(mixed),'gain':st(gain),
 'mixed_to_direct_ratio':st(mixed/direct),'diagnostic_18_35_uniform_upper':st(new_hi),
 'diagnostic_18_35_negative_certified':False,'adjacent_split_bounds':rows,
 'no_new_source_values':True,'primary_adopted':False,'Lean_acceptance_claimed':False,
 'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'next_grid_envelope.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'],'split',M,M+1)
for k in ['T_times_L','mixed_cap','gain','mixed_to_direct_ratio','diagnostic_18_35_uniform_upper']:print(k,arb(out[k]).str(50))
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'next_grid_envelope.json'))
