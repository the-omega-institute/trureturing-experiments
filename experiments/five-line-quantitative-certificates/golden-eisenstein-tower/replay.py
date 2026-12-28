from fractions import Fraction as Q
from math import comb
from random import Random
rng=Random(20261229)
counts=dict(nonresonant=0,resonant=0,exact_grades=0,smith=0,tie_excess=0,coefficient_threshold=0,layer_count=0)
def ck(ok,k):assert ok,k;counts[k]+=1
INF=10**9
def vp(a,p):
 if a==0:return INF
 z=Q(a);x=z.numerator;y=z.denominator;t=0
 while x%p==0:x//=p;t+=1
 while y%p==0:y//=p;t-=1
 return t
def valvec(a,p,e):
 g=[e*vp(t,p)+i for i,t in enumerate(a) if t]
 assert g and len(set(g))==len(g)
 return min(g)
def mul(a,b,f):
 d=len(f)-1;c=[0]*(2*d-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for k in range(2*d-2,d-1,-1):
  for j in range(d):c[k-d+j]-=c[k]*f[j]
 return c[:d]
def power(a,n,f):
 d=len(f)-1;z=[1]+[0]*(d-1)
 while n:
  if n&1:z=mul(z,a,f)
  a=mul(a,a,f);n//=2
 return z
def smith(M,p):
 A=[list(map(Q,row))for row in M];d=len(A);out=[]
 for k in range(d):
  v,i,j=min((vp(A[i][j],p),i,j)for i in range(k,d)for j in range(k,d))
  assert v<INF
  A[k],A[i]=A[i],A[k]
  for row in A:row[k],row[j]=row[j],row[k]
  a=A[k][k];out.append(v)
  for i in range(k+1,d):
   c=A[i][k]/a
   for j in range(k+1,d):A[i][j]-=c*A[k][j]
 return out
def mult_matrix(a,f):
 d=len(f)-1;columns=[];b=a
 for j in range(d):
  columns.append(b)
  b=mul(b,[0,1]+[0]*(d-2),f)
 return [list(x)for x in zip(*columns)]
def cyclo(p,s):
 d=(p-1)*p**s;q=[0]*(d+1)
 for t in range(p):
  for i in range(t*p**s+1):q[i]+=comb(t*p**s,i)
 return q
def verify(p,f,limit,kind,s=None):
 e=len(f)-1
 assert f[-1]==1 and vp(f[0],p)==1 and all(t%p==0 for t in f[:-1])
 assert vp(sum(t*p**i for i,t in enumerate(f)),p)==1
 R=0
 while (p-1)*p**R<=e:R+=1
 m=None
 if s is not None:
  q=cyclo(p,s);diff=[q[i]-f[i]for i in range(e)]
  m=valvec(diff,p,e)
  ck((m>e)==(f[0]//p%p==1),'coefficient_threshold')
 y=[1,1]+[0]*(e-2)
 for r in range(limit+1):
  a=y[:];a[0]-=1
  b=valvec(a,p,e)
  if s is None:
   expected=p**min(r,R)+e*max(0,r-R)
  else:
   expected=p**r if r<=s else p**s+m+e*(r-s-1)
  ck(b==expected,'exact_grades')
  q0,r0=divmod(b,e)
  expected_smith=[q0]*(e-r0)+[q0+1]*r0
  actual=smith(mult_matrix(a,f),p)
  ck(actual==expected_smith,'smith')
  for j in range(q0+3):
   ck(sum(v>j for v in actual)==min(e,max(0,b-j*e)),'layer_count')
  y=power(y,p,f)
 counts[kind]+=1
 return m
# Random finite synthetic nonresonant Eisenstein polynomials.
for p in [3,7,11]:
 for e in range(2,10):
  s=0
  while (p-1)*p**s<e:s+=1
  if (p-1)*p**s==e:continue
  R=s
  for _ in range(3):
   f=[p*rng.choice([u for u in range(1,12)if u%p])]+[p*rng.randrange(-4,5)for i in range(1,e)]+[1]
   verify(p,f,min(R+2,3),'nonresonant')
# Exact resonance: every finite excess in bounded ranges, with one coefficient changed.
for p,s in [(3,0),(3,1),(7,0),(11,0)]:
 q=cyclo(p,s);e=len(q)-1
 for delta in range(2*e+3):
  k,i=divmod(delta,e);f=q[:];c=2 if i==0 and k==0 else 1
  f[i]-=c*p**(k+1)
  m=verify(p,f,s+2,'resonant',s)
  ck(m==e+delta,'tie_excess')
 # Random multi-coefficient perturbations, not only one changed coordinate.
 for _ in range(4):
  f=q[:]
  f[0]=p*rng.choice([u for u in range(-5,6)if u%p])
  for i in range(1,e):f[i]+=p*rng.randrange(-3,4)
  if f==q:f[1]+=p
  verify(p,f,s+2,'resonant',s)
print(counts)
