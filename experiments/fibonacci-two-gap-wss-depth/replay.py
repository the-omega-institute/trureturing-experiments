from itertools import product
from sympy import primerange
from random import Random
R=Random(20270102)
def fibs(a,n,mod=None):
 u,v=0,1
 out=[u,v]
 for _ in range(1,n):
  u,v=v,a*v+u
  if mod:v%=mod
  out.append(v)
 return out
def vp(n,p):
 assert n
 k=0
 while n%p==0:n//=p;k+=1
 return k
def hrank(a,p):
 u,v=1,a%p
 h=1
 while u:
  u,v=v,(a*v+u)%p;h+=1
  assert h<=p+1
 return h
def proj(u,v,p,r):
 m=p**r
 # chart 0 finite (denominator unit), chart 1 reciprocal (numerator unit)
 if v%p:return (0,u*pow(v,-1,m)%m)
 assert u%p
 return (1,v*pow(u,-1,m)%m)
def allproj(p,r):
 m=p**r
 return {(0,x) for x in range(m)}|{(1,x) for x in range(0,m,p)}
def aff(u,v,jF,c):return jF*u+c*v,v
def powmat(A,n,mod):
 def mul(B,C):
  return tuple(sum(B[2*i+k]*C[2*k+j] for k in range(2))%mod for i in range(2) for j in range(2))
 B=(1,0,0,1)
 while n:
  if n%2:B=mul(B,A)
  A=mul(A,A);n//=2
 return B
def U(a,n,mod):
 if n==0:return 0
 return powmat((a,1,1,0),n,mod)[1]
def period_scalar(a,p,h):
 s=U(a,h-1,p)
 d=next(d for d in (1,2,4) if pow(s,d,p)==1)
 return h*d
# Actual Fibonacci orbital full residue fibers, depth/period, and union image.
fibpanels=lift=scalar=cover=dyad=mid=0
for p in primerange(3,102):
 h=hrank(1,p);e=vp(fibs(1,h)[h],p);pi=period_scalar(1,p,h)
 assert h<=p+1
 assert powmat((1,1,1,0),pi,p**e)==(1,0,0,1)
 s=U(1,h-1,p**e);assert s*s%p**e==pow(-1,h,p**e)
 for k in range(1,21):
  assert vp(fibs(1,h*k)[h*k],p)==e+vp(k,p)
  lift+=1
 for d in (0,1): # literal all projective residue classes at depths e and e+1
  r=e+d;m=p**r
  F=fibs(1,h*p**d+1,m)
  O={proj(F[n+1],F[n],p,r) for n in range(h*p**d)}
  assert len(O)==h*p**d
  for i in range(h):
   sub={proj(F[n+1],F[n],p,r) for n in range(i,h*p**d,h)}
   q=proj(F[i+1],F[i],p,e)
   expected={z for z in allproj(p,r) if (z[0],z[1]%p**e)==q}
   assert sub==expected
  fibpanels+=1
 # Full coverage exact finite ring at depth e+1 for actual p (e=1).
 j=pi*p**(e-1);m=p**(e+2)
 jf,c=U(1,j,m),U(1,j-1,m)
 assert vp(jf,p)==2*e-1 and c%p**e==1
 r=e+1;target=allproj(p,r);m=p**(r+2*e)
 # To avoid huge h*p^3 for larger p, exact formula verify depth-e orbit and affine pole algebra by powers.
 # (a) ball around 1 is actual finite residue fibre by prior test.
 # (b) for every target finite unit/residue at depth e+1 outside ball, preimage lies pole ball;
 # use unit denominator primitive representative, exact valuation of y-c.
 for chart,y in target:
  if chart==0:
   diff=(y-c)
   if diff%p**e==0:continue
   assert diff and vp(diff,p)<e
   assert vp(jf,p)-vp(diff,p)>=e
  else: # y here reciprocal, nonunit; x^{-1}=jf*y/(1-c*y)
   if y:assert vp(jf,p)+vp(y,p)-vp(1-c*y,p)>=e
  cover+=1
 if h%2:
  m=p**e;n=(h-1)//2
  x=U(1,n+1,m)*pow(U(1,n,m),-1,m)%m
  assert x*x%m==(-1)%m
  assert s%m==pow(-1,n+1,m)*x%m
  sol=[i for i in range(1,h) if (U(1,i+1,m)**2+U(1,i,m)**2)%m==0]
  assert sol==[n]
  mid+=1
 scalar+=1
# Dyadic literal all fibers at depths3..6, j24 pole complement.
for r in range(3,7):
 m=2**r;F=fibs(1,6*2**(r-3)+1,m)
 for i in range(6):
  q=proj(F[i+1],F[i],2,3)
  sub={proj(F[n+1],F[n],2,r) for n in range(i,6*2**(r-3),6)}
  assert sub=={z for z in allproj(2,r) if (z[0],z[1]%8)==q}
  dyad+=1
assert vp(fibs(1,24)[24],2)==5 and U(1,23,8)==1
# Truth of generic LTE/two-gap proof at actual non-Fibonacci Lucas, including genuine depth>=2.
lucas=deep=generalcover=0
for p in (3,5,7,11,13):
 for a in range(1,2*p*p+1):
  if a==1:continue
  h=hrank(a,p);e=vp(fibs(a,h)[h],p);w=vp(a,p)
  if e>3:continue
  pi=period_scalar(a,p,h);j=pi*p**(e+w-1)
  m=p**(2*e+w+1)
  jf,c=U(a,j,m),U(a,j-1,m)
  assert jf and vp(jf,p)==2*e+w-1 and c%p**(e+w)==1
  # x_{h−1} centre zero mod p^e, so gap2 indeed fills missing ball.
  assert U(a,h,p**e)==0 and U(a,h-1,p)%p
  for k in (1,2,3,p,p+1):
   assert vp(fibs(a,h*k)[h*k],p)==e+vp(k,p)
  lucas+=1
  if e>=2:
   deep+=1
   if h>2: # exact finite class counts for genuine higher-depth orbit
    m=p**e
    F=fibs(a,h+1,m)
    O={proj(F[n+1],F[n],p,e) for n in range(h)}
    assert len(O)==h and len({(z[0],z[1]%p) for z in O})==h
    # verify exact necessary/sufficient counting obstruction at k<e−1
    for k in range(e-1):
     j=h*p**k;c=U(a,j-1,m);jf=U(a,j,m)
     B={x for x in range(c%p**(k+1),m,p**(k+1))}
     O0={x for chart,x in O if chart==0}
     reg={ (jf*x+c)%m for x in O0}
     assert len(B.intersection(O0))<=1 and len(B.intersection(reg))<=1
     assert B-(O0|reg)
     generalcover+=1
print('PASS',fibpanels,'Fibonacci full orbit-depth panels;',lift,'actual LTE;',scalar,'scalar period;',mid,'odd midpoint;',cover,'pole-target valuation checks;',dyad,'dyadic full fibers;',lucas,'Lucas cases incl',deep,'genuine higher-depth;',generalcover,'higher-depth obstruction controls')
