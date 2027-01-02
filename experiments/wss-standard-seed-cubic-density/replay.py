"""Exact finite cubic dominant-recurrence and torsion-cancellation controls."""
from fractions import Fraction as F
from math import gcd
def vp(x,p):
 x=F(x)
 if not x:return 10**9
 a,b=abs(x.numerator),x.denominator;r=0
 while a%p==0:a//=p;r+=1
 while b%p==0:b//=p;r-=1
 return r
def unit(x,p,M):
 x=F(x)*F(p)**(-vp(x,p));return x.numerator*pow(x.denominator,-1,M)%M
def mod(x,M):
 x=F(x);return x.numerator*pow(x.denominator,-1,M)%M
def recurrence(mu,tr,norm,N):
 # (X-mu)(X²-tr X+norm)
 a=mu+tr;b=-(norm+mu*tr);c=mu*norm
 X=[F(0),F(0),F(1)]
 for n in range(3,N):X.append(a*X[-1]+b*X[-2]+c*X[-3])
 return X
def dominant(mu,tr,norm,N):
 X=recurrence(mu,tr,norm,N);C=F(1,mu*mu-tr*mu+norm)
 D=[x-C*mu**n for n,x in enumerate(X)]
 assert all(D[n]==tr*D[n-1]-norm*D[n-2]for n in range(2,N))
 return X,D,C
def closure_test(alpha,eta,p):
 T=1
 while vp(alpha**T-1,p)<2:T+=1
 e=vp(alpha**T-1,p)
 if e>=10**9:return []
 return [j for j in range(T)if vp(eta/alpha**j-1,p)>=e]
B=0;rep=0;ordinary=0
# Split non-torsion and repeated dominant fixtures. Verify exact identity on literal sequences.
for p,l1,l2,mu,yes in [(5,2,3,5,True),(2,3,1,2,False),(2,6,2,4,False),(3,3,6,9,True),(2,14,2,8,False)]:
 X,D,C=dominant(mu,l1+l2,l1*l2,120)
 A=F(1,(l1-l2)*(l1-mu));E=F(-1,(l1-l2)*(l2-mu))
 alpha=F(l1,l2);eta=F(l1-mu,l2-mu);assert bool(closure_test(alpha,eta,p))==yes
 for n,x in enumerate(X):
  assert x==A*l1**n+E*l2**n+C*mu**n
  assert D[n]==A*l2**n*(alpha**n-eta);B+=2
  if not yes and D[n]:
   if (p,l1,l2,mu)==(2,6,2,4):assert vp(D[n],p)%2==0
   if n>=10:
    assert vp(X[n]/D[n]-1,p)>=n-5;ordinary+=1
for p in (2,3,5):
 for l,mu in [(1,p),(p,p*p)]:
  X,D,C=dominant(mu,2*l,l*l,40)
  root=F(l,l-mu);assert vp(root,p)==0
  for n,x in enumerate(X):
   assert D[n]==l**n*(F(n,l*(l-mu))-F(1,(l-mu)**2));rep+=1
# Quadratic ring Q[L]/(L²-tr L+norm), irreducible ramified examples.
class Q2:
 def __init__(self,a,b=0):self.a=F(a);self.b=F(b)
 def __add__(self,o):
  if not isinstance(o,Q2):o=Q2(o)
  return Q2(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return Q2(-self.a,-self.b)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  if not isinstance(o,Q2):o=Q2(o)
  return Q2(self.a*o.a-self.b*o.b*norm,self.a*o.b+self.b*o.a+self.b*o.b*tr)
 __rmul__=__mul__
 def conj(self):return Q2(self.a+self.b*tr,-self.b)
 def inv(self):
  q=self*self.conj();assert q.b==0 and q.a
  return self.conj()*F(1,q.a)
 def __truediv__(self,o):
  if not isinstance(o,Q2):o=Q2(o)
  return self*o.inv()
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  z=Q2(1);v=self
  while n:
   if n&1:z=z*v
   n//=2
   if n:v=v*v
  return z
 def __eq__(self,o):
  if not isinstance(o,Q2):o=Q2(o)
  return (self.a,self.b)==(o.a,o.b)
 def val(self,p):
  q=self*self.conj();assert q.b==0
  return F(vp(q.a,p),2)
quad=0
for p,tr,norm,mu in [(3,3,6,3),(5,5,10,5),(2,2,6,2),(3,3,3,3)]:
 # Choose actual irreducible ramified minimal factor (discriminant odd valuation).
 if vp(tr*tr-4*norm,p)%2!=1:continue
 l=Q2(0,1);k=l.conj();a=l/k;eta=(l-mu)/(k-mu)
 X,D,C=dominant(mu,tr,norm,50)
 A=Q2(1)/((l-k)*(l-mu))
 for n in range(50):
  assert A*k**n*(a**n-eta)==Q2(D[n]);quad+=1
 if (p,tr,norm,mu)==(3,3,3,3):assert a**6==Q2(1)
 else:
  h=1
  while (a**h-1).val(p)<2:h+=1
  assert a**h!=Q2(1)
  e=(a**h-1).val(p)
  # Exact compact orbit cosets and one-level digit lift near any matching center.
  J=[j for j in range(h)if (eta/a**j-1).val(p)>=e]
  for j in J:
   roots=[j]
   for r in range(3):
    rr=[t+k*h*p**r for t in roots for k in range(p)if (a**(t+k*h*p**r)/eta-1).val(p)>=e+r+1]
    assert len(rr)==1;roots=rr;quad+=p
# Exhaustive torsion cancellations from concrete integer cubics and residue obstruction.
torsion=cosets=rawchecks=0
for p,h,r0,typ in [(2,4,3,'i'),(2,6,4,'unram'),(3,6,3,'zeta-'),(3,6,5,'zeta+')]:
 for z in range(1,5):
  for w in [1,5,7] if p==2 else [1,2,5]:
   mu=p**z*w
   if typ=='i':tr=mu;norm=mu*mu//2;AA=F(-mu**4,4);M=16
   elif typ=='unram':tr=3*mu//2;norm=3*mu*mu//4;AA=F(-27*mu**6,64);M=8
   elif typ=='zeta-':tr=2*mu;norm=4*mu*mu//3;AA=F(-64*mu**6,27);M=9
   else:tr=mu;norm=mu*mu//3;AA=F(-mu**6,27);M=9
   X,D,C=dominant(mu,tr,norm,140)
   assert [r for r in range(h)if D[r]==0]==[r0]
   for n in range(len(D)-h):
    assert D[n+h]==AA*D[n]
    if n%h==r0:assert X[n]==C*mu**n
    torsion+=2
   ar=vp(AA,p);br=h*z;BB=mu**h
   assert br>ar>=0;E=C*mu**r0
   if ar==0:
    assert typ=='unram' and z==1
    assert set(vp(D[r],p)for r in range(h)if r!=r0)=={0,1}
    continue
   g=gcd(ar,br);gam=F(BB)**(ar//g)/AA**(br//g)
   assert vp(gam,p)==0
   U={t for t in range(M)if t%p};H={1};v=mod(gam,M)
   while v not in H:H.add(v);v=v*mod(gam,M)%M
   ix=len(U)//len(H)
   de={r:vp(E/D[r],p)for r in range(h)if r!=r0}
   Kt=[sum((t-d)%g==0 for d in de.values())+sum((-t-d)%g==0 for d in de.values())for t in range(g)]
   assert sum(Kt)==2*(h-1) and min(Kt)<ix
   t0=min(range(g),key=lambda t:Kt[t]);target=t0+20*g
   # Explicit Bezout, unit coset centers in target stratum.
   i0=next(i for i in range(br//g)if (ar*i+g)%br==0);j0=(ar*i0+g)//br
   Cset=set()
   for r,d in de.items():
    for sign in (1,-1):
     tt=sign*target
     if (tt-d)%g:continue
     q=(tt-d)//g
     center=unit(F(E,D[r])*F(BB)**(j0*q)/AA**(i0*q),p,M)
     if sign<0:center=pow(center,-1,M)
     Cset|={center*c%M for c in H};cosets+=1
   assert len(Cset)<len(U)
   # Actual cross ratios in same shell, late enough to suppress larger slope.
   for i in range(40,len(X)):
    for j in range(40,len(X)):
     if (i%h==r0)==(j%h==r0):continue
     if X[i] and X[j] and vp(X[i],p)-vp(X[j],p)==target:
      assert unit(X[i]/X[j],p,M) in Cset;rawchecks+=1
assert rawchecks>0
print('PASS',B,'split dominant identities;',rep,'repeated root checks;',ordinary,'zero-free perturbation controls;',quad,'quadratic exact checks;',torsion,'torsion cancellation identities;',cosets,'missing-coset unit covers;',rawchecks,'actual late raw cross ratios')

# Non-torsion positive-minimum fixed-gap raw targets verified by exact modular
# orbit lifts, with explicit bound on subdominant error at both late indices.
fixed=0
for p,l1,l2,mu in [(3,3,6,9),(2,2,10,8)]:
 alpha=F(l1,l2);eta=F(l1-mu,l2-mu);A=F(1,(l1-l2)*(l1-mu));C=F(1,(mu-l1)*(mu-l2))
 T=1
 while vp(alpha**T-1,p)<2:T+=1
 e=vp(alpha**T-1,p);s=vp(l2,p)
 assert closure_test(alpha,eta,p)
 for rv in (-1,0,1):
  for u in (1,p-1)if p>2 else (1,):
   r=F(p)**rv*u;h=T
   while s*h<=rv:h+=T
   z=eta*(r-l2**h)/(r-l1**h);assert z!=eta
   js=[j for j in range(T)if vp(z/alpha**j-1,p)>=e];assert js
   n=js[0];depth=vp(z-eta,p)
   # Exact difference quotient requires precision well beyond both pole depths.
   K=max(e+1,2*depth+rv-s*h-vp(1-alpha**h,p)+4,depth+2)
   for ell in range(K-e):
    modulus=p**(e+ell+1)
    cand=[n+digit*T*p**ell for digit in range(p)if pow(mod(alpha,modulus),n+digit*T*p**ell,modulus)==mod(z,modulus)]
    assert len(cand)==1;n=cand[0]
   n+=T*p**(K-e)*100
   modulus=p**K;t=F(pow(mod(alpha,modulus),n,modulus))
   assert vp(t-z,p)>=K and vp(t-eta,p)==depth
   q=F(l2**h)*(alpha**h*t-eta)/(t-eta)
   assert vp(q/r-1,p)>=3
   # Difference quotient shows replacement of alpha^n by t is accurate to p^3 relative;
   # the raw mu^n / dominant d_n errors have known valuations.
   assert s*h+vp(alpha**h-1,p)+K-2*depth-rv>=3
   assert vp(C,p)+n*(vp(mu,p)-s)-vp(A,p)-depth>=3
   t2=F(pow(mod(alpha,modulus),n+h,modulus))
   assert vp(t2-eta,p)<K
   assert vp(C,p)+(n+h)*(vp(mu,p)-s)-vp(A,p)-vp(t2-eta,p)>=3
   fixed+=1
print('PASS',fixed,'non-torsion positive-slope actual raw fixed-gap congruence targets')
