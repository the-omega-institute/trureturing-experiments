from fractions import Fraction as F
from random import Random
rng=Random(2929)
class C:
 def __init__(self,r=0,i=0):self.r=F(r);self.i=F(i)
 def __add__(a,b):
  if not isinstance(b,C):b=C(b)
  return C(a.r+b.r,a.i+b.i)
 __radd__=__add__
 def __neg__(a):return C(-a.r,-a.i)
 def __sub__(a,b):return a+-b
 def __rsub__(a,b):return -a+b
 def __mul__(a,b):
  if not isinstance(b,C):b=C(b)
  return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
 __rmul__=__mul__
 def cj(a):return C(a.r,-a.i)
 def norm(a):return a.r*a.r+a.i*a.i
 def __eq__(a,b):return a.r==b.r and a.i==b.i
 def __pow__(a,n):
  z=C(1)
  for _ in range(n):z=z*a
  return z
I=C(0,1);Z=C()
def unit():
 x=rng.randint(-15,15);y=rng.randint(1,15);return C(F(y*y-x*x,y*y+x*x),F(2*x*y,y*y+x*x))
def scalar():return F(rng.randint(-10,10),rng.randint(1,10))
def seq(a,p):return [C(a),p,p.cj()]
def con(A,B):return [sum((A[i]*B[(j-i)%3] for i in range(3)),C())for j in range(3)]
def add(A,B):return [a+b for a,b in zip(A,B)]
def scale(A,b):return [a*b for a in A]
def star(A):return [A[0].cj(),A[2].cj(),A[1].cj()]
checks=0
for _ in range(1000):
 p,d,h,f,eta=(unit() for _ in range(5));a,b,c,e,t,s,v,u=(scalar()for _ in range(8))
 x,y,z,w=seq(a,p),seq(b,p*d),seq(c,p*h),seq(e,p*h*f)
 alpha=add(x,[-I*t,Z,Z]);beta=add([C(s),Z,Z],scale(y,I))
 gamma=add(z,[-I*v,Z,Z]);delta=add([C(u),Z,Z],scale(w,I))
 P=con(star(alpha),gamma);Q=con(beta,star(delta));R=con(star(alpha),delta);S=scale(con(beta,star(gamma)),-1)
 relA=add(P,scale(Q,eta.cj()));relB=add(scale(R,eta),S)
 lam=p.cj()**3
 P0=C(a*c+t*v+2*h.r,t*c-v*a)
 Q0=C(b*e+s*u+2*(d.cj()*h*f).r,u*b-s*e)
 R0=C(u*a-t*e,a*e+t*u+2*(h*f).r)
 S0=C(-s*c+v*b,-(b*c+s*v+2*(d.cj()*h).r))
 pr=c+a*h+lam*h.cj();pi=t*h-v
 qr=e*d+b*h*f+lam*h.cj()*d.cj()*f.cj();qi=u*d-s*h*f
 rr=u-t*h*f;ri=e+a*h*f+lam*h.cj()*f.cj()
 sr=-s*h+v*d;si=-c*d-b*h-lam*h.cj()*d.cj()
 for A,A0,ar,ai in [(P,P0,pr,pi),(Q,Q0,qr,qi),(R,R0,rr,ri),(S,S0,sr,si)]:
  assert A[0]==A0 and A[1]==p*(ar+I*ai) and A[2]==p.cj()*(ar.cj()+I*ai.cj());checks+=3
 for A,B,Cv in [(P,Q,relA),(R,S,relB)]:
  for j in range(3):
   z=A[j]*B[j].cj();aff=A[j].norm()+B[j].norm()+2*z.r*eta.r-2*z.i*eta.i
   assert aff==Cv[j].norm();checks+=1
print('PASS',checks,'exact cyclic harmonic and affine mass equalities')