#!/usr/bin/env python3
"""Exact degree-eight obstruction to locally tracial selected-three-outcome triple states."""
from itertools import product,permutations
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import gcd
D=8;LET=tuple((i,a)for i in range(3)for a in [1,2])
def red(w):
 z=[]
 for i,a in w:
  if z and z[-1][0]==i:a=(a+z.pop()[1])%3
  if a:z.append((i,a))
 return tuple(z)
def charge(w):return tuple(sum(a for i,a in w if i==j)%3 for j in range(3))
def dag(w):return tuple((i,3-a)for i,a in w[::-1])
def norm(w):
 sd={};sc={};z=[]
 for i,a in w:
  if i not in sd:sd[i]=len(sd);sc[i]=a
  z.append((sd[i],a*sc[i]%3))
 return tuple(z)
@lru_cache(None)
def canonical(w):
 w=red(w)
 if any(charge(w)):return None
 return min(norm(w),norm(dag(w)))
def words(L,ch):
 def rec(w,C):
  if tuple(C)==ch:yield w
  if len(w)==L:return
  if sum(a!=b for a,b in zip(C,ch))>L-len(w):return
  for i,a in LET:
   if w and w[-1][0]==i:continue
   c=C.copy();c[i]=(c[i]+a)%3;yield from rec(w+((i,a),),c)
 yield from rec((),[0,0,0])
K={():0}
def key(w):
 w=canonical(w)
 if w is None:return None
 return K.setdefault(w,len(K))
def register(r):
 r={k:F(c)for k,c in r.items()if c}
 if r:
  c=r[max(r)];rows.add(tuple(sorted((k,v/c)for k,v in r.items())))
# Projective trace of selected local triple, using only cyclic reduction and loop recurrence.
@lru_cache(None)
def tr(w):
 if not w:return F(1)
 if len(w)==1:return F(1,3)
 n=len(w)
 for i in range(n):
  z=w[i:]+w[:i]
  if z[0]==z[1]:return tr(z[1:])
 if n>=3:
  for i in range(n):
   z=w[i:]+w[:i]
   if z[0]==z[2]:return tr(z[2:])/3
 if n==2:return F(1,9)
 assert n%3==0 and len(set(w))==3
 m=n//3;a,b=F(1,3),F(1,27)
 for _ in range(2,m+1):a,b=b,F(2,9)*b-F(1,27)*a
 return b
@lru_cache(None)
def cent(w):
 return sum(F(-1,3)**(len(w)-sum(mask))*tr(tuple(i for i,k in zip(w,mask)if k))for mask in product([0,1],repeat=len(w)))
def selected_patterns(L):
 def rec(w):
  yield w
  if len(w)==L:return
  for i in range(min(3,max(w,default=-1)+2)):
   if not w or w[-1]!=i:yield from rec(w+(i,))
 yield from rec(())
rows=set();N=0
# Pair Fourier compression and triple Fourier symmetric sum, complete symmetry representatives.
for f in [tuple((((0,k),)if k else ())+((1,1),)+(((0,(q-k)%3),)if (q-k)%3 else ())for k in range(3))for q in [0,1]]+[tuple(permutations(((0,1),(1,1),(2,1))))]:
 ch=tuple(-a%3 for a in charge(f[0]));n=0
 for W in words(D-3,ch):
  r=defaultdict(F)
  for w in f:
   k=key(W+w)
   if k is not None:r[k]+=1
  register(r);n+=1
 N+=n;print('source contexts',n)
print('source rows',len(rows),'keys',len(K),'total contexts',N)
# Every selected centered moment is the trace determined by the rank-free local identities.
n=0
for w in selected_patterns(D):
 if min((w.count(i)for i in set(w)),default=2)==1:continue
 r=defaultdict(F)
 for ex in product([1,2],repeat=len(w)):
  k=key(tuple(zip(w,ex)))
  if k is not None:r[k]+=1
 r[0]-=cent(w)*F(3)**len(w)
 register(r);n+=1
print('selected patterns',n,'distinct total rows',len(rows),'keys',len(K))
# Exact echelon relations.
P={}
for r in sorted(rows,key=lambda r:(len(r),r)):
 u=dict(r)
 while u:
  k=max(u);c=u[k]
  if k not in P:P[k]={j:a/c for j,a in u.items()};break
  for j,a in P[k].items():
   v=u.get(j,0)-c*a
   if v:u[j]=v
   else:u.pop(j,None)
assert 0 not in P
# q=Alt(U,V,W)-2 sum U^2[V,W]U^2 (cyclic).
A={}
for p in permutations(range(3)):
 sg=(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
 A[tuple((i,1)for i in p)]=sg
B={}
for i in range(3):
 j=(i+1)%3;k=(i+2)%3
 B[((i,2),(j,1),(k,1),(i,2))]=1;B[((i,2),(k,1),(j,1),(i,2))]=-1
def reduce_row(r):
 r={k:F(c)for k,c in r.items()if c};out={}
 while r:
  k=max(r);c=r[k]
  if k not in P:out[k]=r.pop(k);continue
  for j,a in P[k].items():
   v=r.get(j,0)-c*a
   if v:r[j]=v
   else:r.pop(j,None)
 return out
def moment_cross(A,B):
 r=defaultdict(F)
 for w,c in A.items():
  for v,d in B.items():
   k=key(dag(w)+v)
   assert k is not None
   r[k]+=F(c*d)
 return reduce_row(r)
aa=moment_cross(A,A);bb=moment_cross(B,B);ab=moment_cross(A,B);ba=moment_cross(B,A)
assert aa=={0:F(18)} and bb=={} and ab==ba=={0:F(9)}
q=A|{w:-2*c for w,c in B.items()}
assert moment_cross(q,q)=={0:F(-18)}
assert len(P)==63 and len(K)==71
print('PASS exact rank',len(P),'keys',len(K),'free normalized',len(K)-len(P)-1)
print('PASS Y(A*A)=18, Y(B*B)=0, Y(A*B)=Y(B*A)=9, Y((A-2B)*(A-2B))=-18')
