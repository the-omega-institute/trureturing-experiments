# Exact controls for common-normal rephasing and arbitrary-twist Fourier profiles.
# Standard-library Fraction field Q(sqrt(3),i); no numeric tolerances.
from fractions import Fraction as Q
from random import Random
from itertools import product
class R:
 def __init__(self,a=0,b=0):
  if isinstance(a,R): self.a,self.b=a.a,a.b
  else: self.a,self.b=Q(a),Q(b)
 def __add__(x,y): y=R(y);return R(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return R(-x.a,-x.b)
 def __sub__(x,y):return x+-R(y)
 def __rsub__(x,y):return R(y)+-x
 def __mul__(x,y):y=R(y);return R(x.a*y.a+3*x.b*y.b,x.a*y.b+x.b*y.a)
 __rmul__=__mul__
 def __truediv__(x,y):y=R(y);d=y.a*y.a-3*y.b*y.b;return x*R(y.a/d,-y.b/d)
 def __eq__(x,y):y=R(y);return x.a==y.a and x.b==y.b
class C:
 def __init__(self,r=0,i=0):
  if isinstance(r,C):self.r,self.i=r.r,r.i
  else:self.r,self.i=R(r),R(i)
 def __add__(x,y):y=C(y);return C(x.r+y.r,x.i+y.i)
 __radd__=__add__
 def __neg__(x):return C(-x.r,-x.i)
 def __sub__(x,y):return x+-C(y)
 def __rsub__(x,y):return C(y)+-x
 def __mul__(x,y):y=C(y);return C(x.r*y.r-x.i*y.i,x.r*y.i+x.i*y.r)
 __rmul__=__mul__
 def __truediv__(x,y):y=C(y);return x*y.cj()*C(R(1)/y.norm())
 def cj(x):return C(x.r,-x.i)
 def norm(x):return x.r*x.r+x.i*x.i
 def __eq__(x,y):y=C(y);return x.r==y.r and x.i==y.i
 def pow(x,n):
  q=C(1)
  for i in range(n):q=q*x
  return q
I=C(0,1);W=C(Q(-1,2),R(0,Q(1,2)))
def unit(k,l):return C(Q(k*k-l*l,k*k+l*l),Q(2*k*l,k*k+l*l))
def quat_mul(P,Q):
 a,b=P;c,d=Q
 return a*c-b*d.cj(),a*d+b*c.cj()
def star(P):return P[0].cj(),-P[1]
def rephase(l,r,P):a,b=P;return l*a*r,l*b*r.cj()
def four(z,k):return sum((z[i]*W.pow((k*i)%3) for i in range(3)),C(0))/3
def real_rows(a,p):return [R(a)+(p*W.pow((-i)%3)+(p*W.pow((-i)%3)).cj()).r for i in range(3)]
def flat(z,m):return all(four(z,k).norm()==m for k in range(3))
rng=Random(292956)
def ru():return unit(rng.randrange(1,30),rng.randrange(-25,26))
def rat():return Q(rng.randrange(-30,31),31)
def actual(type):
 p=ru()
 if type==0: # strict axis b=0, harmonic p^3=-conj d
  d=-p.pow(3).cj();a=d.r;b=R(0);t=d.i;s=R(1)
 elif type==1: # strict axis a=0, p^3=-conj d^2
  z=ru();d=z.pow(3);p=-z.cj().pow(2);a=R(0);b=d.r;t=R(1);s=d.i
 elif type==2: # critical C=0, arbitrary first mode
  d=I if rng.randrange(2) else -I;a=b=R(0);t=s=R(1)
 else: # real covariance endpoint
  d=C(1);p=C(-1);a=R(0);b=R(1);t=R(1);s=R(0)
 if rng.randrange(2):t=-t
 if rng.randrange(2):s=-s
 return a,b,t,s,p,d
def actual_rows(shape):
 a,b,t,s,p,d=shape
 x=real_rows(a,p);y=real_rows(b,p*d)
 out=[(C(x[i],-t),C(s,y[i])) for i in range(3)]
 assert all(q[0].norm()+q[1].norm()==6 for q in out)
 assert flat([q[0] for q in out],1) and flat([q[1] for q in out],1)
 return out
def check(U,V,eta,actual_flag):
 a,b,t,s,p,d=U;c,e,v,u,r,f=V;h=p.cj()*r;lam=p.cj().pow(3)
 x=real_rows(a,p);y=real_rows(b,p*d);z=real_rows(c,r);w=real_rows(e,r*f)
 AA=[(C(x[i],-t),C(s,y[i])) for i in range(3)]
 BB=[(C(z[i],-v),C(u,w[i])) for i in range(3)]
 if actual_flag:assert AA==actual_rows(U) and BB==actual_rows(V)
 P=[AA[i][0].cj()*BB[i][0] for i in range(3)]
 Qv=[AA[i][1]*BB[i][1].cj() for i in range(3)]
 Rv=[AA[i][0].cj()*BB[i][1] for i in range(3)]
 Sv=[-AA[i][1]*BB[i][0].cj() for i in range(3)]
 actualW=[quat_mul(star(AA[i]),(BB[i][0],eta*BB[i][1])) for i in range(3)]
 P0=C(a*c+t*v+2*h.r,t*c-v*a)
 Q0=C(b*e+s*u+2*(d.cj()*h*f).r,u*b-s*e)
 R0=C(u*a-t*e,a*e+t*u+2*(h*f).r)
 S0=C(-s*c+v*b,-(b*c+s*v+2*(d.cj()*h).r))
 Pr=C(c)+h*C(a)+lam*h.cj();Pi=h*C(t)-C(v)
 Qr=d*C(e)+h*f*C(b)+lam*h.cj()*d.cj()*f.cj();Qi=d*C(u)-s_as_C(s)*h*f
 Rr=C(u)-C(t)*h*f;Ri=C(e)+h*f*C(a)+lam*h.cj()*f.cj()
 Sr=-C(s)*h+C(v)*d;Si=-(d*C(c)+h*C(b)+lam*h.cj()*d.cj())
 for seq,z0,zr,zi in [(P,P0,Pr,Pi),(Qv,Q0,Qr,Qi),(Rv,R0,Rr,Ri),(Sv,S0,Sr,Si)]:
  assert four(seq,0)==z0
  assert four(seq,1)==p*(zr+I*zi)
  assert four(seq,2)==p.cj()*(zr.cj()+I*zi.cj())
 for k in range(3):
  Pk,Qk,Rk,Sk=[four(seq,k) for seq in (P,Qv,Rv,Sv)]
  assert four([q[0] for q in actualW],k)==Pk+eta.cj()*Qk
  assert four([q[1] for q in actualW],k)==eta*Rk+Sk
  for first,second,z in [(Pk,Qk,four([q[0] for q in actualW],k)),(Rk,Sk,four([q[1] for q in actualW],k))]:
   g=first*second.cj()
   assert z.norm()==first.norm()+second.norm()+2*g.r*eta.r-2*g.i*eta.i
 # Exact rephasing compatibility identity, using unrelated phases, arbitrary rows.
 L,H,J=ru(),ru(),ru()
 for i in range(3):
  assert quat_mul(star(rephase(L,H,AA[i])),rephase(L,J,BB[i]))==rephase(H.cj(),J,quat_mul(star(AA[i]),BB[i]))
def s_as_C(s):return C(s)
for i in range(500):
 U=(R(rat()),R(rat()),R(rat()),R(rat()),ru(),ru())
 V=(R(rat()),R(rat()),R(rat()),R(rat()),ru(),ru())
 check(U,V,ru(),False)
for i in range(400):
 U=actual(i%4);V=actual((i//4)%4)
 check(U,V,ru(),True)
print("PASS",900,"exact panels",400,"actual Incident pair panels",10800,"Fourier product coefficient identities",10800,"twisted direct Fourier and norm identities",2700,"quaternion relative rephasing identities")
