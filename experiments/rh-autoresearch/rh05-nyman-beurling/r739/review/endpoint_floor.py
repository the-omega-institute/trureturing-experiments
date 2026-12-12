"""Independent stopping floor from explicit fixed-supplier endpoints.

Avoids subtracting radii from an already-rounded enclosing ball endpoint.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
    q=F(q)
    return arb(q.numerator)/q.denominator
def enc(x): return x.str(180,more=True)

ctx.prec=60000
old=rd('r738/signed_odd_left.json')
ind=rd('r738/review/odd_left_review.json')
review=rd('r739/review/cutoff_review.json')
src=rd('r696/refined_source.json')
sm=rd('r519/smooth.json')
phy=rd('r558/joint_supplier.json')
inp=rd('r519/input.json')
chart=rd('r611/native_child.json')['centers'][-1]
assert sha(HERE/'cutoff_review.py')=='46fc99f21a7fe01e8a0e8fb315c66a317f071a63dc62b83e192794fef0440eac'
assert sha(HERE/'cutoff_review.json')=='cfa50ecc7f7e4f8763721aa13ba3d442956d147660a240312d1d0ef4ff7e8b20'
signed=old['retained_twelve_signed_occurrences']
center_lower=arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in signed.values()),arb(0))+arb(old['LEFT224_head_retained']).lower()+arb(old['RIGHT96_head_retained']).lower()+arb(old['signed_head']).lower()
complement=(sum((arb(v[1]).upper() for v in signed.values()),arb(0))+sum((arb(v).upper() for v in old['six_untouched_components'].values()),arb(0))+arb(old['complete_composite_radius_retained']).upper()).upper()
K=2**488; S=int(inp['S']); a=F(int(inp['a_num']),int(inp['a_den']))
mu=F(1,6*S*S); C2,C3=F(review['C2_K']),F(review['C3_K'])
coefficient=mu*K*(K+1)/4+C2*(K-F(1,2))+abs(a)*C3/6
T=(arb(-122990)/360).exp()
rho=(arb(1)/360*aa(coefficient)*T**3/(arb(1)/30).expm1()).upper()
q,q0=int(chart['q']),int(chart['qprev'])
U0=F(*map(int,chart['r']))*q
assert U0.denominator==1
U0=int(U0); U1,rem=divmod(U0*q0+1,q)
D,E=166884076*q+34305871*q0,2768313*q+569074*q0
P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
assert rem==0 and P*E-R*D==-1 and D>0 and E>0
def x(v): return (P*v+R)/(D*v+E)
yc=F(int(inp['y_num']),int(inp['y_den']))
delta0=aa(x(F(1))-yc)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
M=Y+1+5/Y
smooth_hi=aa(F(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
transport=(abs(delta0)*(arb(31)/2-abs(delta0).log())).upper()
base=smooth_hi-center_lower+(Y*delta0).upper()+green+transport+complement
rows=[]
for v in map(F,['7/13','8/15','1/2']):
    delta=x(v)-x(F(1))
    assert delta==(1-v)/((D*v+E)*(D+E))>0
    distance=aa(delta)
    omega=distance*(arb(3)/2-distance.log())
    B=base+(M*distance).upper()+omega.upper()
    floor=B-rho
    rows.append({'v':str(v),'B':enc(B),'rho':enc(rho),'best_possible_remaining_odd_left_certificate_lower':enc(floor.lower())})
by={r['v']:r for r in rows}
assert arb(by['8/15']['best_possible_remaining_odd_left_certificate_lower'])>arb('3.47e-298')
assert arb(by['1/2']['best_possible_remaining_odd_left_certificate_lower'])>arb('3.22e-296')
out={'scope':'roundoff-safe endpoint certificate stopping floor with fixed complementary suppliers','program_sha256':sha(Path(__file__)),'original_review_source_sha256':sha(HERE/'cutoff_review.py'),'original_review_result_sha256':sha(HERE/'cutoff_review.json'),'definition':'B(v)=smooth_upper-sum(individual retained center supplier lower endpoints)+(Y*d0)_upper+green+transport_upper+sum(individual complementary supplier upper endpoints)+(M*delta)_upper+omega(delta)_upper; optimal unsigned-remainder-only certificate >= B(v)-rho','anchor_rows':rows,'radius_subtraction_from_enclosing_ball_used':False,'grouped_center_ball_lower_used':False,'all_twenty_occurrences_retained':True,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':9}
(HERE/'endpoint_floor.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
