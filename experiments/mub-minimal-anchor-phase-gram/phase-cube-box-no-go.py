from fractions import Fraction as F
from math import isqrt
from itertools import product
S=10**30
def down(q): return (q.numerator*S)//q.denominator
def up(q): return -((-q.numerator*S)//q.denominator)
def ceildiv(a,b): return -((-a)//b)
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):
            assert b is None; self.lo,self.hi=a.lo,a.hi;return
        self.lo=down(F(a));self.hi=up(F(a if b is None else b));assert self.lo<=self.hi
    @staticmethod
    def raw(a,b):
        z=object.__new__(I);z.lo,z.hi=a,b;assert a<=b;return z
    def __add__(self,o):
        o=I(o);return I.raw(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return I.raw(-self.hi,-self.lo)
    def __sub__(self,o):return self+-I(o)
    def __rsub__(self,o):return I(o)+-self
    def __mul__(self,o):
        o=I(o);t=[a*b for a in [self.lo,self.hi] for b in [o.lo,o.hi]]
        return I.raw(min(t)//S,ceildiv(max(t),S))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=I(o);assert o.lo*o.hi>0
        t=[F(a,b) for a in [self.lo,self.hi] for b in [o.lo,o.hi]]
        return I.raw(down(min(t)),up(max(t)))
    def __rtruediv__(self,o):return I(o)/self
    def __pow__(self,n):
        assert n>=0
        z=I(1)
        for _ in range(n):z=z*self
        return z
    def sqrt(self):
        assert self.lo>=0
        l=isqrt(self.lo*S);u=isqrt(self.hi*S)
        return I.raw(l,u+(u*u<self.hi*S))
    def gt(self,q):return F(self.lo,S)>F(q)
    def lt(self,q):return F(self.hi,S)<F(q)
    def sign(self):
        if self.lo>0:return 1
        if self.hi<0:return -1
        raise AssertionError(('not strict sign',self))
    def __repr__(self):return f'[{self.lo}/{S},{self.hi}/{S}]'
def icbrt(n):
    assert n>=0
    l,u=0,1
    while u**3<=n:u*=2
    while u-l>1:
        m=(l+u)//2
        if m**3<=n:l=m
        else:u=m
    return l
def cbrt(x):
    x=I(x);assert x.lo>=0
    l=icbrt(x.lo*S*S);u=icbrt(x.hi*S*S)
    return I.raw(l,u+(u**3<x.hi*S*S))
class Z:
    def __init__(self,a,b=0): self.re,self.im=I(a),I(b)
    def __add__(self,o):return Z(self.re+o.re,self.im+o.im)
    def __neg__(self):return Z(-self.re,-self.im)
    def __mul__(self,o):return Z(self.re*o.re-self.im*o.im,self.re*o.im+self.im*o.re)
    def scale(self,o):return Z(self.re*o,self.im*o)
    def conj(self):return Z(self.re,-self.im)
    def __pow__(self,n):
        z=Z(1)
        for _ in range(n):z=z*self
        return z
def tri(x,sgn):
    y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
    L0=y[0].sqrt();q=(y[2]-y[0]-y[1])/(2*L0);t=(y[1]-q*q).sqrt()*sgn
    assert L0.gt(0)
    return [Z(L0),Z(q,t),Z(-L0-q,-t)]
sq3=I(3).sqrt();c0=cbrt(2)
def certify_box(r):
    C=[c0]+[c0*(1+sq3*t) for t in r]
    faces=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]
    def minfaces(eps):
        vv=[];kk=[]
        for _,i,j in faces[:3]:
            u,w=r[i-1],r[j-1];p=u*w;assert p.lt(1)
            A=3+2*sq3*(u+w)+3*p
            v=3*(1-p)**2/(2*(A+(A*A+3*(1-p)**2).sqrt()))
            h=v/c0
            kA=-eps[i-1]*eps[j-1]*p.sqrt()
            ki=-eps[i-1]*(p+2*v*sq3*u/3).sqrt()
            kj=-eps[j-1]*(p+2*v*sq3*w/3).sqrt()
            vv.append([v,h*C[i],h*C[j]]);kk.append([kA,ki,kj])
        return vv,kk
    def xyz(v,k):
        d=(2*v).sqrt()
        return [(1+k-d)/2,(1+k)/2,(1+k+d)/2]
    def prodvector(v,k,epslarger):
        x=xyz(v,k);assert all(t.gt(0) and t.lt(1) for t in x)
        L=tri(x,-epslarger);N=tri([1-t for t in x],-epslarger)
        return [u*w for u,w in zip(L,N)],[2*t-1 for t in x]
    phase_signs=[]
    for eps in product([-1,1],repeat=3):
        vv,kk=minfaces(eps)
        PC,kC=prodvector(vv[0][0],kk[0][0],eps[1])
        PD,kD=prodvector(vv[1][0],kk[1][0],eps[2])
        kE=[2*t-1 for t in xyz(vv[2][0],kk[2][0])]
        RR=[u.conj()*w for u,w in zip(PC,PD)]
        ws=[u-v*w for u,v,w in zip(kE,kC,kD)]
        Q=sum((u.scale(w) for u,w in zip(RR,ws)),Z(0))
        inv=((RR[0]*RR[1]*RR[2]).conj()*Q**3).im
        assert inv.gt(F(1,10**11)) or inv.lt(-F(1,10**11)),(eps,inv)
        phase_signs.append((eps,inv.sign()))
    return phase_signs
def spans(lo,hi,n):
    lo,hi=F(lo),F(hi)
    return [(lo+(hi-lo)*i/n,lo+(hi-lo)*(i+1)/n) for i in range(n)]
n=0
for box in product(spans('0.00095','0.00105',5),spans('0.0038','0.0042',8),spans('9.8','10.2',8)):
    ss=certify_box([I(l,u) for l,u in box])
    n+=1
print('Exact entire closed box all eight signs phase inconsistent',n,'cells')
