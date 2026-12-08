"""Independent exact corridor/Farey and complete right-cusp loss checks."""
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb, ctx

ctx.prec = 700
s = F(1172726393265568745738781,3861021053645569703537428)
l = s + F(50635692473877626502203476191870975, 2**280)
h = s + F(50635692473877626502203552617031681, 2**280)

def stern_brocot(lo,hi):
    a,c,p,q=0,1,1,1
    jumps=[]
    while True:
        mid=F(a+p,c+q)
        if lo <= mid <= hi:
            return F(a,c),F(p,q),mid,jumps
        if mid < lo:
            num=lo.numerator*c-lo.denominator*a
            den=lo.denominator*p-lo.numerator*q
            k=(num-1)//den
            assert k>=1
            a,c=a+k*p,c+k*q
            jumps.append(('L',k))
        else:
            num=hi.denominator*p-hi.numerator*q
            den=hi.numerator*c-hi.denominator*a
            k=(num-1)//den
            assert k>=1
            p,q=p+k*a,q+k*c
            jumps.append(('R',k))
        assert p*c-a*q==1
        assert F(a,c)<lo<=hi<F(p,q)

left,right,mid,jumps=stern_brocot(l,h)
assert right.numerator*left.denominator-left.numerator*right.denominator==1
assert left<l<mid<h<right
assert mid.denominator==left.denominator+right.denominator
q=right.denominator
a0=right-l
b0=right-h
ds=q*a0
C=(1/ds).numerator//(1/ds).denominator
assert C*ds<1
nu_left=left.denominator*l-left.numerator
nu_right=right.numerator-right.denominator*h
nu=min(nu_left,nu_right)
R=mid.denominator
assert nu>0
# K>=ceil(1/nu) suffices for the strict exclusion distance.
K_min=(1/nu).numerator//(1/nu).denominator+1
assert F(1,K_min+1)<nu
K_actual_min=max(R,(1/nu).numerator//(1/nu).denominator)
assert F(1,K_actual_min+1)<nu
assert K_actual_min==R or F(1,K_actual_min)>=nu

def ar(x):
    return arb(x.numerator)/arb(x.denominator) if isinstance(x,F) else arb(x)

qq=ar(q);aa=ar(a0);bb=ar(b0)
parts=[2*(1+(qq/2).log()), (2*qq.log()+1)/qq,
       abs((1+bb.log())/qq),aa,
       (4+arb(97)/32*aa)*(arb.pi()**2/24)*qq**3*aa**2]
loss=sum(parts,arb(0))
cap=int(loss.ceil().unique_fmpz())
assert loss<cap

# Independent comparison valid for every A>=10^100. The original
# Y>exp(5000), q_c>sqrt(Y) imply Astar=(3/4)Y*q_c exceeds this.
assert 10*(R-C)>R and R<10**37
A_threshold=arb(10)**100
assert (A_threshold+1).log()<A_threshold/100
assert arb(97)/32*(arb.pi()**2/24)+arb(1)/2+R<A_threshold/100
assert 2*R<R*A_threshold/100
# log(A+1)/A decreases here, so the threshold bounds extend upward.
# Difference of log bounds is then <(-1/10+3/100)*R*A<0.

# Exhaustive bounded regressions: whenever a mediant is selected, every
# rational in the tested interval with bounded denominator pays c+q.
tests=0
for d in range(2,40):
    for n in range(1,d):
        x=F(n,d)
        for radius in (F(1,100),F(1,1000)):
            lo=max(F(1,10000),x-radius)
            hi=min(F(9999,10000),x+radius)
            ll,rr,mm,_=stern_brocot(lo,hi)
            assert rr.numerator*ll.denominator-ll.numerator*rr.denominator==1
            assert ll<lo<=mm<=hi<rr
            actual_min=None
            for den in range(1,min(70,mm.denominator)):
                # exact existence of an integer numerator in [den*lo,den*hi]
                low=(lo.numerator*den+lo.denominator-1)//lo.denominator
                high=hi.numerator*den//hi.denominator
                assert low>high
                edge=min(lo*den-(low-1),low-hi*den)
                actual_min=edge if actual_min is None else min(edge,actual_min)
                tests+=1
            if mm.denominator<=70:
                expected_min=min(ll.denominator*lo-ll.numerator,
                                 rr.numerator-rr.denominator*hi)
                assert actual_min==expected_min
                tests+=1

out={
    'left':[str(left.numerator),str(left.denominator)],
    'right':[str(right.numerator),str(right.denominator)],
    'mediant':[str(mid.numerator),str(mid.denominator)],
    'sharp_minimum_denominator':str(mid.denominator),
    'dstar':[str(ds.numerator),str(ds.denominator)],
    'floor_inverse_dstar':str(C),
    'rational_exclusion_distance':[str(nu.numerator),str(nu.denominator)],
    'rational_exclusion_sufficient_K':str(K_min),
    'rational_exclusion_minimal_K':str(K_actual_min),
    'R_over_C':ar(F(R,C)).str(55),
    'R_over_inverse_dstar':ar(R*ds).str(55),
    'loss_parts':[x.str(55) for x in parts],
    'loss':loss.str(55),'integer_loss_cap':cap,
    'rotation_strictly_stronger_for_A_at_least':'10^100',
    'rotation_log_bound_difference_over_RA_upper':'-7/100',
    'corridor_width':ar(h-l).str(55),
    'stern_brocot_jumps':jumps,
    'bounded_rational_exclusion_assertions':tests,
    'written_not_lean_verified':True,
    'uniqueness_claimed':False}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
