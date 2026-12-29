#!/usr/bin/env python3
# Exact rational root isolation and fixed-grid outward interval certificate.
import sympy as s
from fractions import Fraction
from math import isqrt
from itertools import product
X,Y,Z=s.symbols('X Y Z')
f=lambda x:(1-x)/(1+3*x)
R=lambda a,b:(9*a*b*(a+b-2)+3*(a+b)-2)**2-81*a*b*(1-a)**2*(1-b)**2
P=s.cancel(R(X,f(Y))*(3*Y+1)**4)
assert s.degree(P,X)==s.degree(P,Y)==4
Q=s.resultant(P.subs({X:Y,Y:Z},simultaneous=True),P.subs({X:Z,Y:X},simultaneous=True),Z)
assert s.degree(Q,X)==s.degree(Q,Y)==16
U=s.resultant(P,Q,Y)
assert s.degree(U,X)==128
assert int(U.subs(X,2))%1009==398
roots=[]
counts=[]
for fac,mul in s.factor_list(U)[1]:
    p=s.Poly(fac,X)
    n=p.count_roots(0,s.Rational(1,3))-int(p.eval(0)==0)-int(p.eval(s.Rational(1,3))==0)
    intervals=[(l,h) for (l,h),m in p.intervals(eps=s.Rational(1,10**55)) if 0<l<=h<s.Rational(1,3)]
    assert n==len(intervals)
    counts.append((p.degree(),mul,n))
    roots+=intervals
roots.sort()
assert len(roots)==10 and all(roots[j][1]<roots[j+1][0] for j in range(9))
print("exact nested degree128 resultant and ten distinct low roots PASS",counts,flush=True)
# Exact fixed-grid outward arithmetic; all stored bounds are integers / S.
S=10**45
class I:
    __slots__=('lo','hi')
    def __init__(self,lo,hi=None):
        if isinstance(lo,I):self.lo,self.hi=lo.lo,lo.hi;return
        if hi is None:hi=lo
        l=Fraction(lo);h=Fraction(hi)
        self.lo=(l.numerator*S)//l.denominator
        self.hi=-((-h.numerator*S)//h.denominator)
        assert self.lo<=self.hi
    @staticmethod
    def raw(l,h):
        a=object.__new__(I);a.lo=l;a.hi=h;assert l<=h;return a
    def __add__(a,b):
        b=I(b);return I.raw(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return I.raw(-a.hi,-a.lo)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);p=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi]
        return I.raw(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def inv(a):
        assert a.lo>0 or a.hi<0
        return I.raw((S*S)//a.hi,-((-S*S)//a.lo))
    def __truediv__(a,b):return a*I(b).inv()
    def __rtruediv__(a,b):return I(b)*a.inv()
    def sq(a):
        l=0 if a.lo<=0<=a.hi else min(a.lo*a.lo,a.hi*a.hi)
        h=max(a.lo*a.lo,a.hi*a.hi)
        return I.raw(l//S,-((-h)//S))
    def sqrt(a):
        assert a.lo>=0
        l=isqrt(a.lo*S);q=a.hi*S;h=isqrt(q)
        return I.raw(l,h+(h*h<q))
    def nz(a):return a.lo>0 or a.hi<0
    def __repr__(a):return f"[{a.lo}/{S},{a.hi}/{S}]"
def qi(x):return Fraction(int(x.p),int(x.q))
roots=[I(qi(l),qi(h)) for l,h in roots]
def fg(x,y,eps):
    return 9*x*y*(x+y-2)+3*(x+y)-2+eps*9*(x*y).sqrt()*(1-x)*(1-y)
pairs=[]
for i,x in enumerate(roots):
 for j,r in enumerate(roots):
    y=(1-r)/(1+3*r)
    for eps in [1,-1]:
        if not fg(x,y,eps).nz():pairs.append((i,j,eps,x,y))
assert [(i,j,e) for i,j,e,_,_ in pairs]==[(0,5,1),(1,4,-1),(2,6,1),(3,3,-1),(4,7,1),(5,8,1),(6,9,1),(7,1,-1),(8,0,-1),(9,2,1)]
print("200 exact physical sign/pair interval tests: retained ten pairs",flush=True)

def qmul(a,b):
    x,y,z,w=a; u,v,p,q=b
    return (x*u-y*v-z*p-w*q,x*v+y*u+z*q-w*p,x*p-y*q+z*u+w*v,x*q+y*p-z*v+w*u)
def conj(a):return(a[0],-a[1],-a[2],-a[3])
def make_coeff(x,y,e,eq):
    t1=x.sqrt();t2=y.sqrt();C1=(1-x).sqrt();C2=(1-y).sqrt()
    c1=((1+t1)/2).sqrt();s1=((1-t1)/2).sqrt()
    c2=((1+t2)/2).sqrt();s2=((1-t2)/2).sqrt()
    A=c1*c2+s1*s2;B=c1*c2-s1*s2;C=s1*c2+c1*s2;D=s1*c2-c1*s2
    nb=(I(0),C1,-t1,e*t1);nc=(I(0),C2,-t2,e*t2 if eq else -e*t2)
    return A,B,C,D,nb,nc
def forms(coeff,e,eq,u,v):
    A,B,C,D,nb,nc=coeff
    pa,qa,pb,qb=-D*v,-C*u,B*u,A*v
    if eq:pb,qb=(-pb-e*qb)/2,(e*pb-qb)/2
    else:pa,qa=(-pa-e*qa)/2,(e*pa-qa)/2
    m1,m2,m3,m4=B*pa,A*qa,C*qb,D*pb
    T=m1*m4-m2*m3;NP=m4*A*B-m2*C*D;NQ=m1*C*D-m3*A*B
    N=NP.sq()+NQ.sq()
    F=N*(u.sq()+v.sq())-2*T.sq()-2*T*((A*pa+D*qb)*NP+(B*qa+C*pb)*NQ)
    G=(A.sq()+B.sq())*T.sq()-(B.sq()*NP.sq()+A.sq()*NQ.sq())*(u.sq()+v.sq())+2*T*(A*pa*NP+B*qa*NQ)
    if F.nz():return 0
    if G.nz():return 1
    rr=[A*NP,B*NQ,C*NQ,D*NP]
    # Invert the minority twist on the common majority two rows.
    if eq:rr[2],rr[3]=(-rr[2]+e*rr[3])/2,(-e*rr[2]-rr[3])/2
    else:rr[0],rr[1]=(-rr[0]+e*rr[1])/2,(-e*rr[0]-rr[1])/2
    raw=[-D*v,-C*u,B*u,A*v]
    g=[N*x+2*T*y for x,y in zip(raw,rr)]
    rot=qmul(qmul(g,nc),conj(g))
    H=sum(x*y for x,y in zip(nb,rot))
    if H.nz():return 2
    return -1

totals=[0,0,0];maxdepth=0;boxes=0
for i,j,eps,x,y in pairs:
 for orient in [1,-1]:
    e=orient*I(3).sqrt();eq=eps==1
    coeff=make_coeff(x,y,e,eq)
    for chart in [0,1]:
        todo=[(-S,S,0)];local=[0,0,0]
        while todo:
            l,h,depth=todo.pop();boxes+=1;maxdepth=max(maxdepth,depth)
            w=I.raw(l,h);u,v=(I(1),w) if chart==0 else (w,I(1))
            result=forms(coeff,e,eq,u,v)
            if result>=0: local[result]+=1;totals[result]+=1;continue
            assert depth<80 and h-l>1, (i,j,eps,orient,chart,depth,l,h)
            m=(l+h)//2
            todo.extend([(l,m,depth+1),(m,h,depth+1)])
        print("pair",i,j,"chirp",eps,"root sign",orient,"chart",chart,"leaf F/G/H",local,flush=True)
print("EXACT ALL TRIANGLE GATES EXCLUDED",{"boxes":boxes,"leaves":totals,"maxdepth":maxdepth})
