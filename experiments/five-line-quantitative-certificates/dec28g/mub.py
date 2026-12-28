from fractions import Fraction as Q
from math import isqrt
class I:
  def __init__(self,a,b=None):
    self.a=Q(a);self.b=Q(a if b is None else b);assert self.a<=self.b
  def __add__(x,y):
    y=iv(y);return I(x.a+y.a,x.b+y.b)
  __radd__=__add__
  def __neg__(x):return I(-x.b,-x.a)
  def __sub__(x,y):return x+-iv(y)
  def __rsub__(x,y):return iv(y)+-x
  def __mul__(x,y):
    y=iv(y);z=[x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b];return I(min(z),max(z))
  __rmul__=__mul__
  def __truediv__(x,y):
    y=iv(y);assert not y.a<=0<=y.b
    return x*I(1/y.b,1/y.a)
  def __rtruediv__(x,y):return iv(y)/x
  def sq(x):
    a,b=x.a*x.a,x.b*x.b
    return I(0 if x.a<=0<=x.b else min(a,b),max(a,b))
  def sqrt(x):
    assert x.a>=0
    n=10**24
    def lo(y):return isqrt((y.numerator*n*n)//y.denominator)
    return I(Q(lo(x.a),n),Q(lo(x.b)+1,n))
def iv(x):return x if isinstance(x,I) else I(x)
def ca(x,y):return (x[0]+y[0],x[1]+y[1])
def cm(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def cj(x):return (x[0],-x[1])
def cs(x,v):return (x[0]*v,x[1]*v)
def z(a,b=0):return (iv(a),iv(b))
def sm(*args):
  r=z(0)
  for a in args:r=ca(r,a)
  return r
Z=(4-I(13).sqrt())/6
half=I(2).sqrt()/2
sqrt3=I(3).sqrt()
panels=0;checks=0;minabs=Q(100)
for sigc in (-1,1):
 for sigs in (-1,1):
  for delc in (-1,1):
   for dels in (-1,1):
    cS=half*sigc;sS=half*sigs;cD=Z.sqrt()*delc;sD=(1-Z).sqrt()*dels
    C=cS*cD+sS*sD;S=sS*cD-cS*sD
    E=cS*cD-sS*sD;T=sS*cD+cS*sD
    assert C.a*C.b>0 and E.a*E.b>0 and S.a*S.b>0 and T.a*T.b>0
    ct=((1+C)/2).sqrt();st=((1-C)/2).sqrt()*(1 if S.a>0 else -1)
    cp=ct*cD-st*sD;sp=st*cD+ct*sD
    p=cD*(1-S*T)/(C*E);q2=1-p.sq();assert q2.a>0
    A=C/ct;B=C/st;X=E/cp-p*A;Y=p*B-E/sp
    U=X.sq()/q2+A.sq();V=Y.sq()/q2+B.sq()
    PP=(4-V)/(U-V);assert PP.a>0 and PP.b<1
    for ep in (-1,1):
     for er in (-1,1):
      for eq in (-1,1):
       P=PP.sqrt()*ep;R=(1-PP).sqrt()*er;q=q2.sqrt()*eq
       a=(P*A-R*B)/2;b=(P*A+R*B)/2
       t=(P*X+R*Y)/(2*q);s=(R*Y-P*X)/(2*q)
       c=p*a+q*t;e=p*b-q*s;v=p*t-q*a;u=p*s+q*b
       d=z(C,S);f=z(E,T)
       lam=cs(cm(d,ca(z(a),cs(d,b))),-1/C)
       for eta in (-1,1):
        h=cm(z(cD,-sD),z(Q(-1,2),eta*sqrt3/2))
        D1=sm(z(u),cs(d,v),cs(cm(h,ca(z(s),cs(f,t))),-1))
        F1=sm(z(e),cs(d,-c),cm(h,ca(cs(f,a),z(-b))),cm(cm(lam,cj(h)),ca(cj(f),cs(cj(d),-1))))
        area=cm(D1,cj(F1))[1]
        assert area.a>2 or area.b < -2
        minabs=min(minabs,area.a if area.a>2 else -area.b);checks+=1
       panels+=1
print("PASS",panels,checks, "min abs area >",float(minabs))
