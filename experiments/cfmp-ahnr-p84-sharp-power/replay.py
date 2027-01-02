#!/usr/bin/env python3
"""Exact rational checks supporting the sharp P8.4 threshold theorem.
Analytic local rigidity, thick-halfspace tree and infinite MTP/BC are in proof.
No numerical circle-packing simulation or floating approximation is claimed.
"""
from fractions import Fraction as F
from math import factorial, ceil

# Radial truncated area integral/(2*pi) on [B,infinity). For
# t>=B, primitive of A^2/t^2 is -A^2/t. Check explicit split,
# exact endpoint continuity, and universal upper 2A.
integral=0
for a in range(1,101):
    for b in range(1,101):
        A,B=F(a,7),F(b,9)
        if A<=B:
            result=A*A/B
            assert result<=A
        else:
            result=A-B + A*A/A
            assert result==2*A-B
        assert 0<result<=2*A
        # Both split formulas agree at A=B.
        assert B*B/B==2*B-B
        integral+=1

# Angular constants: sqrt(3)<7/4 implies cos(pi/12)<39/40.
assert F(7,4)**2>3
assert (2+F(7,4))/4<F(39,40)**2
# Exp partial sums certify all inequalities used in proof.
def exp_lower(t,N):
    return sum(F(t)**i/factorial(i) for i in range(N+1))
assert exp_lower(8,4)>199
assert exp_lower(6,5)>132
assert exp_lower(4,4)>24
assert (F(199)-1)/(F(199)+1)==F(99,100)
assert F(39,40)/F(99,100)==F(65,66)
# Radius r0 bound (prior donor) exact rational margin.
assert F(9,19)*(1-F(19,100)**2)==F(86751,190000)>F(22,49)

# Lorentz shadow/sign comparison in rational exp(s), exp(t) variables.
# For s>=B=4 and a direction cos(theta)<=cos(pi/12)<39/40,
# the signed sinh distance is strictly positive; at exp(t)>132
# it exceeds the initial sinh s. Verify both exact inequalities
# for diverse panels, including near-worst directions.
walls=0
for Es in range(200,501,3): # exp(s) > e^4? stronger, tanh s bound
    cs,ss=(F(Es)+F(1,Es))/2,(F(Es)-F(1,Es))/2
    assert ss/cs>F(99,100)
    for Et in [1,2,3,7,13,37,131,132,133,200,1000]:
        ct,st=(F(Et)+F(1,Et))/2,(F(Et)-F(1,Et))/2
        for c in [F(-1),F(-1,2),F(0),F(9,10),F(39,40)]:
            actual=ss*ct-cs*st*c
            lower=ss*(ct-F(65,66)*st)
            assert actual>=lower>0
            if Et>=133:assert actual>ss
            walls+=1

# Exponential branching count: floor(e^(r-B)/12)>=e^(r-B)/24
# once e^(r-B)>=24; hence log N_r>r-B-4=r-8.
# Choose rational parameters using this conservative bound, with
# p approaching 3/2, and verify strictly positive BC and energy margins.
powers=0
for m in range(2,1002):
    p=F(3,2)-F(1,m)
    a=F(3,2)-F(1,2*m)
    assert max(F(1),p)<a<F(3,2)
    eps=F(1,8*m)
    gap=1-2*(1+eps)*(a-1)
    assert gap>0
    r=ceil(F(16)/gap)+8
    assert r>=8 and (r-8)/F(r)>2*(1+eps)*(a-1)
    lo=2*(1+eps)*r
    hi=F(r-8)/(a-1)
    beta=(lo+hi)/2
    assert beta-lo>0 and r-8-(a-1)*beta>0
    assert a-p>0 and a-1>0
    powers+=1
# Entire p<=1 range follows from finite ED. One explicit choice.
a,eps,r=F(5,4),F(1,4),100
beta=(2*(1+eps)*r+F(r-8)/(a-1))/2
assert beta>2*(1+eps)*r and r-8>(a-1)*beta
print("PASS",integral,"truncated integral panels;",walls,"Lorentz wall panels;",powers,"subcritical exponent parameter windows; exact endpoint and p<=1 checks")
