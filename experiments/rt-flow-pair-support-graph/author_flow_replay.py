#!/usr/bin/env python3
"""Exact stationary-flow dimension and real tight-row controls."""
from fractions import Fraction as F
from random import Random
rng=Random(290017)
def rank(A):
 B=[list(map(F,row)) for row in A];r=0
 if not B:return 0
 for j in range(len(B[0])):
  p=next((i for i in range(r,len(B)) if B[i][j]),None)
  if p is None:continue
  B[p],B[r]=B[r],B[p];q=B[r][j];B[r]=[x/q for x in B[r]]
  for i in range(r+1,len(B)):
   q=B[i][j]
   if q:B[i]=[x-q*y for x,y in zip(B[i],B[r])]
  r+=1
  if r==len(B):break
 return r
profiles=edges=cols=0
for _ in range(600):
 n=rng.randrange(1,13);E=[(i,j) for i in range(n) for j in range(i+1,n) if rng.randrange(3)==0]
 par=list(range(n))
 def root(i):
  while par[i]!=i:i=par[i]
  return i
 for i,j in E:par[root(i)]=root(j)
 c=len({root(i) for i in range(n)})
 arcs=[(i,i) for i in range(n)]+[p for i,j in E for p in [(i,j),(j,i)]]
 D=[[int(v==i)-int(v==j) for i,j in arcs] for v in range(n)]
 assert rank(D)==n-c
 assert len(arcs)-rank(D)==2*len(E)+c
 assert 2*len(E)+c<=n*n-n+1
 profiles+=1;edges+=len(E);cols+=len(arcs)
# Real ordered-row exact tight contacts of support one or two; actual Q>=0 proven by pair squares.
actual=0
for _ in range(450):
 n=rng.randrange(2,12);t=F(rng.randrange(1,9),10)
 i,j=sorted(rng.sample(range(n),2));x=[F(0)]*n;y=[F(0)]*n
 x[i]=F(rng.randrange(1,8),5);y[i]=F(rng.randrange(1,8),7)
 x[j]=F(rng.randrange(1,8),5);y[j]=y[i]*x[j]/(t*x[i])
 M=[[1 if a==b else 1/t if a<b else t for b in range(n)] for a in range(n)]
 Z=sum(a*b for a,b in zip(x,y));G=[[M[a][b]*y[a]**2*x[b]**2 for b in range(n)] for a in range(n)]
 assert sum(map(sum,G))==Z*Z
 for a in range(n):assert sum(G[a])==sum(row[a] for row in G)==Z*x[a]*y[a]
 actual+=1
# Actual nonsymmetrizable cyclic row with tight *full support* and nonzero flow circulation.
# Extreme M diag=2, next=1, previous=0 is valid by denominator clearing:
# f(p)<=1 iff sum pairwise ratios >=3 (AMGM). Its transpose too. Convex combos Q valid.
cyclic=0
for b in [F(i,100) for i in range(1,100) if i!=50]:
 c=1-b;M=[[2 if i==j else b if (j-i)%3==1 else c for j in range(3)] for i in range(3)]
 assert min(map(min,M))>0
 assert all(sum(row)==3 for row in M) and all(sum(row[i] for row in M)==3 for i in range(3))
 assert M[0][1]!=M[1][0] and M[0][1]*M[1][2]*M[2][0]!=M[1][0]*M[2][1]*M[0][2]
 for _ in range(15):
  p=[F(rng.randrange(1,12),7) for _ in range(3)]
  r=[sum(M[i][j]*p[j] for j in range(3)) for i in range(3)]
  assert sum(p[i]/r[i] for i in range(3))<=1
  cyclic+=1
print('PASS',profiles,'graphs',edges,'edges',cols,'coordinate columns',actual,'actual tight pair contacts',cyclic,'exact cyclic row gate controls')
