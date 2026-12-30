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

# Fully nonminimal shape box, away from the zero-skew locus.
rw=F(1,10**10);cw=F(1,10**10)
r=[I(F(1,10)-rw,F(1,10)+rw),I(F(1,5)-rw,F(1,5)+rw),I(1-rw,1+rw)]
C=[c0*I(F(21,20)-cw,F(21,20)+cw)]+[c0*(1+sq3*t) for t in r]
assert (C[0]-c0).gt(0)
assert all((C[i+1]-C[i]).gt(0) for i in range(3))
faces=[(0,1,2),(0,1,3),(0,2,3)]
# Explicit proposed root brackets. The certificate checks opposite signs and separation.
centers=[
 [('7.901217527522',['-0.282204589876','-0.044525839144','0.326730429020']),
  ('9.032248998538',['-0.252408287623','-0.039824620919','0.292232908541'])],
 [('12.615619860642',['-0.216584752334','-0.034172434430','0.250757186764']),
  ('18.967129508787',['-0.149958195017','-0.023660190901','0.173618385918'])],
 [('13.911438394853',['-0.200974036591','-0.031709397885','0.232683434476']),
  ('27.673336111170',['-0.106749855619','-0.016842840515','0.123592696134'])]]
data=[]
for t,rr in zip(faces,centers):
 c,a,b=[C[i] for i in t];W=c+a+b;U=c*a+c*b+a*b;V=c*a*b
 coeff=[81*U*U-324*V*W+648*W,432*U*V-864*U-1728*W*W,5184*U*W,-3072*U*U-1536*V*W+3072*W,2048*U*V-4096*U+1024*W*W]
 def P(R):
    q=I(0)
    for v in coeff:q=q*R+v
    return q
 rows={};prev=None
 for cent,zcent in rr:
    e=F(1,1000000);lo=F(cent)-e;hi=F(cent)+e
    assert (I(lo)-8*b/3).gt(0)
    assert prev is None or prev<lo
    prev=hi
    assert P(I(lo)).sign()!=P(I(hi)).sign(),(t,cent,P(I(lo)),P(I(hi)))
    R=I(lo,hi);h=(72*W*R-96*U)/(128+27*R**3)
    vv=[h*x for x in [c,a,b]]
    mm=[(h**3*(x**3/2-1)/27).sqrt() for x in [c,a,b]]
    EE=[4*h*h*x*x/3-R*h*h*x+W*h-3*R*R*h*h/8 for x in [c,a,b]]
    kk=[E/(12*m) for E,m in zip(EE,mm)]
    d0=-kk[0]*(1+kk[0]**2-2*vv[0])/2-4*mm[0]
    sg=d0.sign()
    assert sg not in rows
    zz=[];zprev=None
    for cent in zcent:
      ee=F(1,1000000);l=F(cent)-ee;u=F(cent)+ee
      assert zprev is None or zprev<l
      zprev=u
      def f(x):return x**3-vv[0]*x/2-mm[0]
      assert f(I(l)).sign()!=f(I(u)).sign(),(t,cent,f(I(l)),f(I(u)))
      zz.append(I(l,u))
    rows[sg]=(kk,zz)
 assert set(rows)=={-1,1}
 data.append(rows)
def profile(rows,eps):
 k,z=rows[eps[0]*eps[1]*eps[2]]
 if eps[0]<0:z=[-v for v in z[::-1]]
 k=[v*e for v,e in zip(k,eps)]
 x=[(1+k[0])/2+z0 for z0 in z]
 assert all(t.gt(0) and t.lt(1) for t in x)
 return x,k[1],k[2]
def prodv(data):
 x,ki,kj=data;da=(kj-ki)/2;db=(kj+ki)/2
 y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
 u=[(1-x[(i+1)%3])*(1-x[(i+2)%3]) for i in range(3)]
 A1=y[2]-y[0]-y[1];B1=u[2]-u[0]-u[1];L=Z(A1,sq3*da);N=Z(B1,sq3*db)
 return [Z(4*y[0]*u[0]),L*N,(-Z(2*y[0])+(-L))*(-Z(2*u[0])+(-N))],[2*t-1 for t in x]
signs=[]
for eps in product([-1,1],repeat=4):
 X=[profile(rows,[eps[i] for i in t]) for rows,t in zip(data,faces)]
 PC,kC=prodv(X[0]);PD,kD=prodv(X[1]);kE=[2*t-1 for t in X[2][0]]
 RR=[u.conj()*v for u,v in zip(PC,PD)];w=[a-b*c for a,b,c in zip(kE,kC,kD)]
 Qv=sum((u.scale(t) for u,t in zip(RR,w)),Z(0));inv=((RR[0]*RR[1]*RR[2]).conj()*Qv**3).im
 assert inv.gt(0) or inv.lt(0),(eps,inv)
 signs.append((eps,inv.sign()))
print('Full nonminimal box: 6 disjoint physical root brackets, all 16 skew choices excluded',signs)
