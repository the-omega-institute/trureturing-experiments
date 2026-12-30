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
r=[I(F(1,1000)),I(F(1,250)),I(10)]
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
print('All eight global skew sign choices excluded by exact determinant cube invariant:',phase_signs)
# A concrete table nevertheless passes all four individual face realization criteria and every row Gram positivity test.
a,b,c=C[1:];W=a+b+c;U=a*b+a*c+b*c;V=a*b*c
coeff=[81*U*U-324*V*W+648*W,432*U*V-864*U-1728*W*W,5184*U*W,-3072*U*U-1536*V*W+3072*W,2048*U*V-4096*U+1024*W*W]
def pol(R):
    q=I(0)
    for v in coeff:q=q*R+v
    return q
lo,hi='64.808156594','64.808156595'
assert pol(I(lo)).sign()!=pol(I(hi)).sign()
R=I(lo,hi);assert (R-8*c/3).gt(0)
h=(72*W*R-96*U)/(128+27*R**3)
vv,kk=minfaces((-1,-1,-1))
v=[h*q for q in C[1:]]
mu=[-(h**3*(q**3/2-1)/27).sqrt() for q in C[1:]]
E=[4*h*h*q*q/3-R*h*h*q+W*h-3*R*R*h*h/8 for q in C[1:]]
ks=[e/(12*m) for e,m in zip(E,mu)]
# all-negative skew signs are admissible for nonminimal face (product negative)
d0=ks[0]*(1+ks[0]**2-2*v[0])/2+4*mu[0]
assert d0.lt(0)
vv.append(v);kk.append(ks)
# Rational proposed root intervals for nine nonminimal-anchor profiles; cubic sign certification, not numerical inference.
centers={
(1,0):['-0.34468375','0.00942623','0.33525752'],
(1,1):['-0.10017165','0.00273944','0.09743221'],
(1,3):['-0.10017055','0.00273941','0.09743114'],
(2,0):['-0.34998209','0.01884704','0.33113505'],
(2,2):['-0.09849979','0.00530436','0.09319543'],
(2,3):['-0.10171034','0.00547725','0.09623309'],
(3,1):['-0.48803281','0.24221974','0.24581307'],
(3,2):['-0.47262257','0.23457135','0.23805121'],
(3,3):['-0.48802745','0.24221708','0.24581037']}
rows=0
for i in range(4):
    prof=[]
    for j,t in enumerate(faces):
        if i not in t:continue
        k=kk[j][t.index(i)];v=vv[j][t.index(i)]
        if i==0:zz=[-(v/2).sqrt(),I(0),(v/2).sqrt()]
        else:
            mu=-(v**3*(F(1,2)-1/C[i]**3)/27).sqrt()
            zz=[];previous=None
            for cent in centers[i,j]:
                l=F(cent)-F(1,500000);u=F(cent)+F(1,500000)
                assert previous is None or previous<l
                previous=u
                def f(x):return x**3-v*x/2-mu
                assert f(I(l)).sign()!=f(I(u)).sign(),(i,j,l,u,f(I(l)),f(I(u)))
                zz.append(I(l,u))
        prof.append([k+2*z for z in zz])
    assert len(prof)==3
    for q in range(3):
        x,y,z=[v[q] for v in prof]
        assert all(t.gt(-1) and t.lt(1) for t in [x,y,z])
        det=1-x*x-y*y-z*z+2*x*y*z
        assert det.gt(F(1,1000)),(i,q,det)
        rows+=1
print('Exact all four individual face realizations, all 12 literal row Grams strictly PD with determinant >1/1000, yet no shape quartet by eight-branch invariant.')
