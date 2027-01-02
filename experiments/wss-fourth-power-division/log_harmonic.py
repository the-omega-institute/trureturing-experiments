from fractions import Fraction as F
from math import isqrt

# Actual accepted affine profiles, represented by (left,right,slope,offset).
q=[(F(4,3),F(5,3),F(1),-F(4,3)),
   (F(5,3),F(2),F(3,5),-F(2,3)),
   (F(2),F(5,2),F(1,10),F(1,3)),
   (F(5,2),F(10,3),F(1,30),F(1,2)),
   (F(10,3),F(5),-F(1,15),F(5,6)),
   (F(5),F(15,2),-F(1,10),F(1)),
   (F(15,2),F(15),-F(1,30),F(1,2))]
q1=[(F(4,3),F(5,3),F(1),-F(4,3)),
    (F(5,3),F(10,3),F(1,5),F(0)),
    (F(10,3),F(5),F(0),F(2,3)),
    (F(5),F(15),-F(1,15),F(1))]
alpha,beta=F(4,3),F(15)
def mass(profile):
    return sum(a*(h*h-l*l)/2+b*(h-l) for l,h,a,b in profile)
def scale_integral(profile,p,A,B):
    ans=F(0)
    for l,h,a,b in profile:
        L=max(A,F(p)/h);R=min(B,F(p)/l)
        if L<R: ans+=a*p*(1/L**2-1/R**2)/2+b*(1/L-1/R)
    return ans
for profile,I in [(q,F(34,9)),(q1,F(16,3))]:
    assert mass(profile)==I
    for l,h,a,b in profile:
        assert min(a*l+b,a*h+b)>=0
    for prev,cur in zip(profile,profile[1:]):
        l,h,a,b=prev;L,H,c,d=cur
        assert h==L and a*h+b==c*L+d
    assert profile[0][2]*alpha+profile[0][3]==0 and profile[-1][2]*beta+profile[-1][3]==0

# Full support mass for every p in [X,Y] and loss bounded for every outside p.
checks=0;boundary=0
for X in [F(1),F(5,3),F(17),F(41,2),F(113),F(250)]:
    for Y in [X,X+1,2*X,3*X+F(1,7),10*X]:
        A=X/beta;B=Y/alpha
        for p in range(1,int(Y*beta/alpha)+2):
            # include all integers to stress exact integral, primes are a subset.
            for profile,I in [(q,F(34,9)),(q1,F(16,3))]:
                v=scale_integral(profile,p,A,B)
                assert 0<=v<=I/p
                if X<=p<=Y: assert v==I/p;checks+=1
                else:boundary+=1
        for p in [X,Y]:
            for profile,I in [(q,F(34,9)),(q1,F(16,3))]:
                assert scale_integral(profile,p,A,B)==I/p
                checks+=1

C=F(89,27)-F(661,1638)-F(77,250)-F(73371,10**6)-F(13,540)-F(413,125000)
assert C==F(9041783,3640000)
eta_all=1-C/mass(q)
eta_class=1-C/(F(1,2)*mass(q1))
assert eta_all==F(42383953,123760000)>F(34246,100000)
assert eta_class==F(1994651,29120000)>F(6849,100000)
print('PASS exact log-scale Jacobian:',checks,'full support/endpoint checks;',boundary,'outside-bound checks; profile masses, class normalization, density fractions',eta_all,eta_class)
