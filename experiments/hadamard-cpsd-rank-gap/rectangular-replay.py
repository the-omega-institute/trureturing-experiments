from math import gcd
from itertools import product
def tiles(R,C):
 p,q=len(R),len(C)
 if not p or not q:return []
 if p>q:return [(B,A)for A,B in tiles(C,R)]
 a,b=divmod(q,p)
 out=[(R,C[h*p:(h+1)*p])for h in range(a)]
 return out+tiles(R,C[a*p:])
panels=0;edges=0;cases=0
for p,q in product(range(1,31),repeat=2):
 R=tuple(range(p));C=tuple(range(q))
 T=tiles(R,C)
 assert all(len(A)==len(B)>0 for A,B in T)
 edge_count={(i,j):0 for i,j in product(R,C)}
 ar=[0]*p;br=[0]*q
 for A,B in T:
  for i,j in product(A,B):
   edge_count[i,j]+=1
  for i in A:ar[i]+=len(A)
  for j in B:br[j]+=len(B)
 assert all(v==1 for v in edge_count.values())
 assert ar==[q]*p and br==[p]*q
 assert sum(len(A)for A,B in T)==p+q-gcd(p,q)
 panels+=1;edges+=p*q
 if p<=q:
  # Every possible removed eigenspace size is a positive multiple of p.
  for m in range(p,q+1,p):
   if m==q:assert gcd(p,q)==p and p+q-gcd(p,q)==q
   else:assert m+(p+q-m-gcd(p,q-m))==p+q-gcd(p,q)
   cases+=1
print("PASS exact Euclidean Fourier-block incidences",panels,"panels",edges,"edges",cases,"lower recursion invariants")
