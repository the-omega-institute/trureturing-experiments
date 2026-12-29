import sympy as s
from fractions import Fraction
from math import isqrt
from itertools import product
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

def qmul(a,b):
    x,y,z,w=a; u,v,p,q=b
    return (x*u-y*v-z*p-w*q,x*v+y*u+z*q-w*p,x*p-y*q+z*u+w*v,x*q+y*p-z*v+w*u)
def conj(a):return(a[0],-a[1],-a[2],-a[3])

m=s.symbols('m')
G=24*m**12-320*m**10-592*m**9-468*m**8-408*m**7+156*m**6+1368*m**5+1398*m**4+180*m**3-414*m**2-184*m-11
ca=2*m**3+3*m+4;cb=2*m**3-3*m-2;q2=2*m*m+2*m-1;q4p=2*m**4+4*m+3
sext=8*m**6+8*m**5+8*m**4+4*m**3-17*m*m-26*m-12
dec=8*m**10+8*m**9+68*m**8+176*m**7+254*m**6+278*m**5+119*m**4-172*m**3-292*m**2-168*m-36
for poly in [ca,cb,q2,q4p,sext,dec]:assert s.Poly(poly,m).count_roots(-s.Rational(3,4),-s.Rational(1,2))==0
p=s.Poly(G,m)
assert p.count_roots(-s.Rational(3,4),-s.Rational(1,2))==1
roots=[(l,h)for (l,h),j in p.intervals(eps=s.Rational(1,10**60)) if -s.Rational(3,4)<l<h<-s.Rational(1,2)]
assert len(roots)==1
m=I(qi(roots[0][0]),qi(roots[0][1]))
z=(2+2*m-m.sq())/(3*(1-m.sq()))
dcon=(1+m+m.sq())/(1-m.sq())
qq=(2-9*z*(z-1).sq())/dcon.sq()
disc=(qq.sq()-4*z.sq()).sqrt()
x=(qq-disc)/2;y=(qq+disc)/2
t1=x.sqrt();t2=y.sqrt();C1=(1-x).sqrt();C2=(1-y).sqrt()
c1=((1+t1)/2).sqrt();s1=((1-t1)/2).sqrt();c2=((1+t2)/2).sqrt();s2=((1-t2)/2).sqrt()
A=c1*c2+s1*s2;B=c1*c2-s1*s2;C=s1*c2+c1*s2;D=s1*c2-c1*s2
w=-(2*m*m.sq()+3*m+4)/(2*m*m.sq()-2)
def cm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def ca(a,b):return(a[0]+b[0],a[1]+b[1])
assert x.lo>0 and x.hi<S//3 and y.lo>S//3 and y.hi<S
print('exact Sturm: unique residual mixed-side parameter root; other six polynomial factors nonzero')
for orient in [1,-1]:
 e=orient*I(3).sqrt()
 ratio=w/(A*B*e)
 u=1/(1+ratio.sq()).sqrt();v=ratio*u
 pa,qa,pb,qb=-D*v,-C*u,B*u,A*v;pb,qb=(-pb-e*qb)/2,(e*pb-qb)/2
 T=B*pa*D*pb-A*qa*C*qb;NP=D*pb*A*B-A*qa*C*D;NQ=B*pa*C*D-C*qb*A*B
 n=NP.sq()+NQ.sq()
 cs=(T.sq()/n).sqrt();P=cs*NP/T;Q=cs*NQ/T
 ds0=(1-cs.sq()).sqrt()
 om=[(I(1),I(0)),(I(-1)/2,e/2),(I(-1)/2,-e/2)]
 for sg in [1,-1]:
  ds=sg*ds0
  h=[]
  h.append((-D*v,-C*u,B*u,A*v))
  for ix in [1,-1]:
   re=P*cs-ix*Q*ds;im=Q*cs+ix*P*ds
   beta=cm((C*im,D*re),om[2])
   h.append((A*re,B*im,*beta))
  for j,k in [(0,1)]:
    al=(I(0),I(0));be=(I(0),I(0))
    for i in range(3):
     al=ca(al,cm(h[i][:2],om[(i*(k-j))%3]));be=ca(be,cm(h[i][2:],om[-i*(k+j)%3]))
    gg=(*al,*be)
    nb=(I(0),C1,-t1,(1 if j==0 else -1)*e*t1);nc=(I(0),C2,-t2,(1 if k==0 else -1)*e*t2)
    gate=sum(a*b for a,b in zip(nb,qmul(qmul(gg,nc),conj(gg))))
    assert (-5*S<gate.lo and gate.hi< -4*S) or (4*S<gate.lo and gate.hi<5*S)
    print('root sign',orient,'half-angle sign',sg,'actual B0-C1 strict rational band',(-5,-4) if gate.hi<0 else (4,5))
