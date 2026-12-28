"""Exact algebra/control for §17 two physical phase rigidity.
The analytic proof, not this finite replay, is the theorem.
"""
from fractions import Fraction as F
from itertools import product
import sympy as s
x,y,Z=s.symbols('x y Z')
D=(1+x*x)*(1+y*y); B=(1-x*x)*(1-y*y); z=x*y
C=(1-x*x)/(1+x*x); E=(1-y*y)/(1+y*y)
st=4*z/D; ce=B/D
p2=(1-z)**2*(D+4*z)**2/(B**2*D)
pc=(1-z)*(D+4*z)/D # p CE/(cos(theta) cos(phi))
A0=(1-x*x)**2/(1+x*x)+(1-y*y)**2/(1+y*y)-2*pc
B0=(1-x*x)**2/(x*x*(1+x*x))+(1-y*y)**2/(y*y*(1+y*y))+2*pc/z
assert s.cancel((1-p2)-(x+y)**2*(D-4)*(D-4*z*z)/(B*B*D))==0
assert s.cancel(A0-(x+y)**2*(D-4)/D)==0
assert s.cancel(B0-(x+y)**2*(D-4*z*z)/(z*z*D))==0
Ainv=(D-4*z*z)/B**2; Binv=z*z*(D-4)/B**2
assert s.cancel(Ainv-(1-p2)/A0)==0
assert s.cancel(Binv-(1-p2)/B0)==0
dot=(2*Ainv+2*Binv-1)/(2*(Binv-Ainv))
N=1+ce-ce**2-st**2
assert s.cancel(dot+N/(C+E))==0
pCosDelta=(1-z*z)*(D+4*z)/(B*D)
assert s.cancel(2*ce*pCosDelta*dot+(1+st)*N)==0
assert s.expand(Z*(s.Rational(3,2)-Z)**2-(Z-s.Rational(1,2))**2-(Z-1)*(4*Z**2-12*Z+1)/4)==0
def unit(q):
    return ((1-q*q)/(1+q*q),2*q/(1+q*q))
pts=[]
for j in range(-15,16):
    for k in range(1,13):
        p=unit(F(j,k))
        if p[0]*p[1]*(p[0]**2-p[1]**2)!=0 and p not in pts:pts.append(p)
n=0; caseI=0; caseII=0
for (c0,s0),(c1,s1) in product(pts,repeat=2):
    C=c0*c0-s0*s0; E=c1*c1-s1*s1
    S=2*c0*s0; T=2*c1*s1
    cd=c0*c1+s0*s1; sd=c0*s1-s0*c1
    cs=c0*c1-s0*s1; ss=s0*c1+s1*c0
    W=ss*ss; Z=cd*cd
    if not W or not Z or not sd or not C*E: continue
    assert C*E==Z-W and S*T==Z+W-1
    p=cs*(1+S*T)/(C*E)
    q2=1-p*p
    if q2>0 and cs:
        Au=(C*C/(c0*c0)+E*E/(c1*c1)-2*p*C*E/(c0*c1))/q2
        Bu=(C*C/(s0*s0)+E*E/(s1*s1)+2*p*C*E/(s0*s1))/q2
        if Au and Bu and Au!=Bu and C+E:
            dot=(2/Au+2/Bu-1)/(2*(1/Bu-1/Au))
            N=1+C*E-(C*E)**2-(S*T)**2
            assert dot==-N/(C+E)
            assert 2*C*E*p*cd*dot==-(1+S*T)*N
            caseI+=1
    # the algebraic same-product branch rotation identity check
    p_=cd*(1-S*T)/(C*E)
    assert p_*C*E*ss==(C*C*T+E*E*S)/2
    caseII+=1
    n+=1
assert F(24,1)-16*F(7,5)>0 # only a crude bound, no rounded sqrt used
# Check entire rational scalar grid where W,Z are inside the proof bands.
sg=0
for i in range(1,200):
    W=F(i,400)
    for j in range(1,i):
        Z=F(j,400)
        C=Z-W;S=Z+W-1
        if W>F(3,8):
            assert 1+C-C*C-S*S>W*(1-2*W)>0
            assert Z+W>0 and C<0
            sg+=1
print('PASS 8 symbolic identities,',n,'strict rational half-angle pairs,',caseI,'offset-dot controls,',caseII,'same-product controls,',sg,'sign panels')
