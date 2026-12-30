"""Exact arithmetic support for conditional subcritical maximal-class Lie tables."""
from itertools import product
from math import comb,ceil
import random
rng=random.Random(73019)
counts=dict(tables=0,jacobi=0,tame=0,recurrences=0,power_forcing=0,polynomial=0,census=0)
def prim(p):return next(g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)})==p-1)
def model(p,d,mixedX,h):
 n=d-3; N=d+1;X,Y=0,1;w=d;a=lambda i:2+i
 tab={}
 def setb(i,j,k,v=1):
  assert i!=j
  v%=p
  if v:tab[i,j]=(k,v);tab[j,i]=(k,-v%p)
 setb(X,Y,a(0))
 if mixedX:
  for i in range(n):setb(X,a(i),a(i+1))
  for i in range(n+1):setb(Y,a(i),w,h[i])
 else:
  for i in range(n):setb(Y,a(i),a(i+1))
  setb(X,a(n),w)
 for i in range(n+1):
  for j in range(i+1,n+1):
   if i+j<=n-1:
    v=(-1)**(i+1)*h[i+j+1] if mixedX else (-1)**i*int(i+j==n-1)
    setb(a(i),a(j),w,v)
 def bracket(i,j):return tab.get((i,j),(-1,0))
 def jac(i,j,k):
  V=[0]*N
  for a0,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
   l,v=bracket(b,c)
   if v:
    q,u=bracket(a0,l)
    if u:V[q]=(V[q]+u*v)%p
  return V
 for i,j,k in product(range(N),repeat=3):
  assert not any(jac(i,j,k));counts['jacobi']+=1
 chars=[0,1]+([1]*(n+1)+[2] if mixedX else list(range(1,n+2))+[n+1])
 g=prim(p)
 for (i,j),(k,v) in tab.items():
  assert pow(g,chars[i]+chars[j],p)*v%p==pow(g,chars[k],p)*v%p
  counts['tame']+=1
 assert bracket(Y if mixedX else X,a(n))==(w,1)
 counts['tables']+=1
def residual(p,d,F,mu):
 coeff=[comb(p**mu,j) for j in range(d)]
 coeff[0]-=1
 # Digit reduction by p*T^i = F(T)*T^i; includes absent top coefficient.
 for i in range(d):
  q,v=divmod(coeff[i],p);coeff[i]=v
  for j,f in enumerate(F):
   if i+j<d:coeff[i+j]+=q*f
 return coeff
for p in [7,11,13,17,19,23]:
 for d in range(5,p):
  n=d-3
  if d%2:
   free=list(range(0,n,2));hs=[[0]*n+[1]]
   for i in free:
    h=hs[0].copy();h[i]=1;hs.append(h)
   for _ in range(4):
    h=hs[0].copy()
    for i in free:h[i]=rng.randrange(p)
    hs.append(h)
   for h in hs:model(p,d,True,h)
   model(p,d,False,None)
   # Triangular power forcing matrix: rows [y,p a_i] (i=n-2,...,0)
   # plus [y,p y] have diagonal h_n=1.
   for h in hs:
    rows=[]
    for i in reversed(range(n-1)):
     rows.append([h[i+j+1] if i+j+1<=n else 0 for j in range(1,n+1)])
    rows.append([h[j] for j in range(1,n+1)])
    assert len(rows)==n
    for i,row in enumerate(rows):
     assert row[i]==1 and all(x==0 for x in row[i+1:]);counts['power_forcing']+=1
   # Continuation: literal antisymmetric midpoint coefficient obstructions.
   for sgn in [1,-1]:
    for b in range(p):
     B=[(sgn*b)%p]
     for i in range(n):B.append((sgn*(-1)**(i+1)*b-B[-1])%p)
     assert all(B[i]==sgn*(-1)**i*(i+1)*b%p for i in range(n+1))
     assert (B[n//2]==0)==(b==0)
     counts['recurrences']+=n+1
  else:
   # Mixed terminal impossible by repeated index and h_n=1.
   assert n%2==1 and 2*((n-1)//2)+1==n
  for mu in range(1,5):
   # include every possible first nonzero degree, zero tuple, random tails
   Fs=[[0]*d]
   for h in range(2,d-1):
    f=[0]*d;f[h]=rng.randrange(1,p)
    for j in range(h+1,d-1):f[j]=rng.randrange(p)
    Fs.append(f)
   for f in Fs:
    h=next((i for i,v in enumerate(f) if v),d)
    assert all(comb(p**mu,j)%(p**mu)==0 for j in range(1,d))
    # The literal input can include terms beyond actual degree m only if zero; d<p<=m.
    assert (not any(residual(p,d,f,mu)))==(mu*h+1>=d)
    counts['polynomial']+=1
   # Closed count exponent agrees with explicit first-nonzero-degree enumeration.
   H=max(2,(d-1+mu-1)//mu)
   nshort=1+sum((p-1)*p**(d-2-h) for h in range(2,d-1) if mu*h+1>=d)
   assert nshort==p**max(0,d-1-H);counts['census']+=1
print('PASS',counts)
