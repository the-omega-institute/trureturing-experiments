"""Exact rank-one Galois descent, norm-one orbit and ratio controls."""
from fractions import Fraction as F
from math import gcd
def vp(x,p):
 x=F(x)
 if not x:return 10**8
 a,b=abs(x.numerator),x.denominator;r=0
 while a%p==0:a//=p;r+=1
 while b%p==0:b//=p;r-=1
 return r
def mod(x,M):
 x=F(x);return x.numerator*pow(x.denominator,-1,M)%M
class K:
 # phi²=phi+1, integral basis 1,phi of Q(sqrt5).
 def __init__(self,a=0,b=0):self.a=F(a);self.b=F(b)
 def __add__(self,o):
  if not isinstance(o,K):o=K(o)
  return K(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return K(-self.a,-self.b)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  if not isinstance(o,K):o=K(o)
  return K(self.a*o.a+self.b*o.b,self.a*o.b+self.b*o.a+self.b*o.b)
 __rmul__=__mul__
 def conj(self):return K(self.a+self.b,-self.b)
 def norm(self):
  z=self*self.conj();assert z.b==0
  return z.a
 def inv(self):
  n=self.norm();assert n
  return self.conj()*F(1,n)
 def __truediv__(self,o):
  if not isinstance(o,K):o=K(o)
  return self*o.inv()
 def __rtruediv__(self,o):return K(o)*self.inv()
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  z=K(1);v=self
  while n:
   if n&1:z=z*v
   n//=2
   if n:v=v*v
  return z
 def __eq__(self,o):
  if not isinstance(o,K):o=K(o)
  return self.a==o.a and self.b==o.b
 def val(self,p):return F(vp(self.norm(),p),2)
 def rat(self):
  assert self.b==0
  return self.a
phi=K(0,1);pi=2*phi-1;gamma=phi+1
assert pi*pi==5 and gamma.norm()==1 and gamma.conj()==gamma**-1
def horner(coeff,y):
 z=K(0) if isinstance(y,K)else F(0)
 for i,c in sorted(coeff.items(),reverse=True):
  z+=c*y**i
 return z
# Literal Binet polynomial grouping, arbitrary signed/torsion roots, rational base.
rational=0
for q in (2,3,5):
 for es in [(0,1,2,4),(1,2,3,5),(0,3,7)]:
  roots=[(sgn*q**e,F((e+1)*sgn+(e*e),1))for e in es for sgn in (1,-1)]
  for r in (0,1):
   coeff={e:sum(c*l**r for l,c in roots if abs(l)==q**e)for e in es}
   for n in range(12):
    assert sum(c*l**(r+2*n)for l,c in roots)==horner(coeff,F(q*q)**n);rational+=1
# Literal quadratic projective descent and polynomial grouping, with independent
# rational common factor A=3 (absolute rank two) and A=1 (absolute rank one).
quad=0
for Cbase in (1,3,5):
 for D in (1,2,3):
  es=list(range(-D,D+1));roots=[]
  for e in es:
   for sgn in (1,-1):
    c=K(2+abs(e)+int(sgn<0)) if e==0 else (phi**abs(e) if e>0 else phi.conj()**abs(e))*(2+int(sgn<0))
    roots.append((e,sgn*Cbase*gamma**e,c))
  g=gamma**2;A=(Cbase*gamma**(-D))**2
  assert A.conj()==A*g**(2*D) and g.conj()==g**-1
  assert all(l*l==A*g**(e+D)for e,l,c in roots)
  for r in (0,1):
   coeff={e+D:sum((c*l**r for ee,l,c in roots if ee==e),K(0))for e in es}
   for n in range(9):
    x=sum((c*l**(r+2*n)for e,l,c in roots),K(0))
    assert x.b==0 and x.a.denominator==1
    assert x==A**n*horner(coeff,g**n);quad+=1
# Norm-one principal closure exact rational Cayley coordinate, p2,
# inert p3/p7, ramified p5. e may half-integral.
def cayley(b):return ((b-1)/(pi*(b+1))).rat()
def uncayley(u):return (1+u*pi)/(1-u*pi)
balls=metrics=zero_lifts=multiple=0
for p in (2,3,5,7):
 h=1
 while (gamma**h-1).val(p)<2:h+=1
 g=gamma**h;e=(g-1).val(p);dep=e-vp(2,p)-pi.val(p)
 assert dep.denominator==1;dep=int(dep);assert vp(cayley(g),p)==dep
 for r in range(1,4 if p<=3 else 3):
  nr=p**r;seen={};b=K(1)
  for n in range(nr):
   u=cayley(b);assert uncayley(u)==b and b.norm()==1
   assert vp(u,p)>=dep
   v=mod(u/F(p)**dep,nr);assert v not in seen
   seen[v]=(n,u);b*=g;balls+=1
  assert set(seen)==set(range(nr))
  for i in range(1,min(nr,12)):
   n,u=seen[i];m,w=seen[0]
   assert vp(u-w,p)==dep+vp(n-m,p);metrics+=1
  # Explicit algebraic norm-one point in ball, nonintegral globally by trace.
  beta=uncayley(F(p)**dep);trace=(beta+beta.conj()).rat()
  assert beta.norm()==1 and (beta-1).val(p)==e and trace.denominator>1
  # Trace polynomial has algebraic roots beta,beta^-1, so all interpolation
  # roots of this branch exist with exact multiplicity j.
  num,den=trace.numerator,trace.denominator
  n,u=seen[1%nr]
  assert vp(u-F(p)**dep,p)>=dep+r
  b=g**n
  assert (b-beta).val(p)>=e+r
  if b==beta:raise AssertionError('nonintegral beta cannot equal unit power')
  for j in (1,2,3,4):
   # Actual integer LRS: x_N = [den(trace gamma^N)-num]^j.
   v=den*(b+b.conj()).rat()-num
   factor=K(den)*(b-beta)*(b-beta.inv())/b
   assert factor==v and v.denominator==1
   assert vp(v**j,p)==j*(vp(den,p)+(b-beta).val(p)+(b-beta.inv()).val(p))
   # At beta itself, Laurent quadratic factor has exact simple root,
   # and jth power exact multiplicity j.
   assert den*(beta+beta.inv()).rat()==num and beta!=beta.inv()
   assert 1-beta**-2!=K(0)
   x=(2**(h*n))*v**j # independent projective common factor; integer literal term
   assert x.denominator==1
   multiple+=1
  zero_lifts+=1
# Split place: Hensel lift phi root mod11^K, exact cyclic-ball coverage.
split=0
p=11;Kprec=7;a=next(x for x in range(p)if (x*x-x-1)%p==0)
for r in range(1,Kprec):
 cand=[a+d*p**r for d in range(p)if ((a+d*p**r)**2-(a+d*p**r)-1)%p**(r+1)==0]
 assert len(cand)==1;a=cand[0]
u=(a+1)%p**Kprec;h=1
while pow(u,h,p*p)!=1:h+=1
e=vp(pow(u,h,p**Kprec)-1,p);assert 2<=e<Kprec
for r in (1,2):
 assert e+r<=Kprec
 M=p**(e+r);g=pow(u,h,M)
 seen={pow(g,n,M)for n in range(p**r)}
 assert seen=={1+p**e*n for n in range(p**r)};split+=len(seen)
# Good rational unit orbit, polynomial value images: exact ball and square cone.
unitpan=0
for p,q in [(3,2),(5,2),(7,3),(2,5)]:
 h=1
 while pow(q,h,p*p)!=1:h+=1
 g=q**h;e=vp(g-1,p)
 for r in (1,2,3):
  M=p**(e+r);vs={pow(g,n,M)-1 for n in range(p**r)}
  assert vs=={p**e*n for n in range(p**r)}
  assert {v*v%(p**(2*e+r))for v in vs}=={p**(2*e)*(n*n%(p**r))for n in range(p**r)}
  unitpan+=len(vs)
# Bad-prime fixed-shell common-base limits, actual two torsion branches and
# zero-slope/positive-slope plus positive/positive examples.
bad=0
for p in (2,3,5):
 q=p
 polys=[{0:1,1:1},{1:1,3:2},{2:3,4:1}]
 for a in polys:
  da=min(a);ca=a[da]
  for b in polys:
   db=min(b);cb=b[db]
   for n in range(8,19):
    for m in range(8,19):
     x=horner(a,F(q)**n);y=horner(b,F(q)**m)
     assert vp(x,p)==vp(ca,p)+da*n and vp(y,p)==vp(cb,p)+db*m
     if abs(vp(x/y,p))<=4:
      E=da*n-db*m;lead=F(ca,cb)*F(q)**E
      assert vp(x/y/lead-1,p)>=min(n,m)-1;bad+=1
print('PASS',rational,'rational torsion/Binet identities;',quad,'quadratic projective descent identities;',balls,'norm-one full-ball residues;',metrics,'Cayley metric controls;',zero_lifts,'nonrational algebraic-orbit root lifts;',multiple,'literal repeated polynomial root valuation controls;',split,'split principal residues;',unitpan,'rational polynomial-image residues;',bad,'bad-prime fixed-shell limits')
