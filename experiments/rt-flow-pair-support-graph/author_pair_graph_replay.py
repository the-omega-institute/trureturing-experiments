#!/usr/bin/env python3
"""Exact graph factor-width-two leaf and unicyclic fill controls."""
from fractions import Fraction as F
from random import Random
rng=Random(29901)
def rank(A):
 B=[list(map(F,row)) for row in A];r=0
 for j in range(len(B[0])):
  k=next((i for i in range(r,len(B)) if B[i][j]),None)
  if k is None:continue
  B[r],B[k]=B[k],B[r];a=B[r][j];B[r]=[x/a for x in B[r]]
  for i in range(r+1,len(B)):
   a=B[i][j];B[i]=[x-a*y for x,y in zip(B[i],B[r])]
  r+=1
  if r==len(B):break
 return r
def E(i,j):return tuple(sorted((i,j)))
tree=cyclic=isolated=leaves=outside=boxes=0
for _ in range(650):
 n=rng.randrange(1,14);edges={E(i,j) for i in range(n) for j in range(i+1,n) if rng.randrange(4)==0}
 adj=[set() for i in range(n)]
 for i,j in edges:adj[i].add(j);adj[j].add(i)
 seen=set();comps=[]
 for start in range(n):
  if start in seen:continue
  Q=[start];seen.add(start);C=[];T=set()
  for i in Q:
   C.append(i)
   for j in adj[i]:
    if j not in seen:seen.add(j);Q.append(j);T.add(E(i,j))
  comps.append((C,T))
 w=[F(rng.randrange(1,10),rng.randrange(1,7)) for _ in range(n)]
 cost={e:F(rng.randrange(1,10),rng.randrange(1,8)) for e in edges}
 baseline=lambda i,j:cost[E(i,j)]*w[j]/w[i]
 slack=[F(0)]*n
 for C,T in comps:
  if len(C)==1 or rng.randrange(2):
   slack[rng.choice(C)]=F(rng.randrange(1,8),9)
 d=[sum(baseline(i,j) for j in adj[i])+slack[i] for i in range(n)]
 assert all(x>0 for x in d)
 for C,T in comps:
  es={E(i,j) for i in C for j in adj[i]}
  K=[[d[i] if i==j else -cost.get(E(i,j),F(0)) for j in C] for i in C]
  H=[[d[i] if i==j else cost.get(E(i,j),F(0)) for j in C] for i in C]
  positive=any(slack[i]>0 for i in C)
  assert rank(K)==len(C) if positive else rank(K)==len(C)-1
  if len(C)==1:isolated+=1
  iscycle=len(es)>=len(C)
  if iscycle:
   cyclic+=1;U=T|{next(iter(es-T))}
  else:
   tree+=1;U=T
   assert rank(H)==rank(K)
  D={i:d[i] for i in C}
  for i,j in es-U:
   D[i]-=baseline(i,j);D[j]-=baseline(j,i);outside+=1
  A={i:set() for i in C}
  for i,j in U:A[i].add(j);A[j].add(i)
  def inv():assert all(D[i]>=sum(baseline(i,j) for j in A[i]) for i in A)
  inv()
  while len(A)>1:
   v=next((i for i in A if len(A[i])==1),None)
   if v is None:break
   j=next(iter(A[v]));assert D[v]>0
   spend=cost[E(v,j)]**2/D[v]
   assert spend<=baseline(j,v)
   D[j]-=spend;A[j].remove(v);del A[v];leaves+=1;inv()
  if not iscycle:
   assert len(A)==1
   i=next(iter(A));assert (D[i]>0)==positive;assert D[i]>=0
  else:
   assert len(A)>=3 and all(len(adj0)==2 for adj0 in A.values())
   start=next(iter(A));order=[start];prev=None;u=start
   while True:
    nxt=next(j for j in A[u] if j!=prev)
    if nxt==start:break
    order.append(nxt);prev,u=u,nxt
   assert len(order)==len(A)
   for k,i in enumerate(order):
    j=order[(k-1)%len(order)];l=order[(k+1)%len(order)]
    lo=baseline(i,l);last=baseline(j,i)
    assert 0<lo<=D[i]
    Fl=D[i]-cost[E(i,j)]**2/last
    Fh=D[i]-cost[E(i,j)]**2/D[j]
    assert lo<=Fl<=Fh<D[i];boxes+=1
print('PASS',650,'graph panels',tree,'tree components',cyclic,'cyclic components',isolated,'isolated',leaves,'leaf eliminations',outside,'non-unicyclic edge factors',boxes,'cycle box rows')
