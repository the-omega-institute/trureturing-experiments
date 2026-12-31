from itertools import combinations_with_replacement
from fractions import Fraction as F
from collections import Counter
from random import Random
def canon(rows):
 a=[list(map(F,z))for z in rows];k=0
 for j in range(6):
  i=next((i for i in range(k,len(a))if a[i][j]),None)
  if i is None:continue
  a[k],a[i]=a[i],a[k];r=a[k][j];a[k]=[x/r for x in a[k]]
  for i in range(len(a)):
   if i!=k and a[i][j]:
    r=a[i][j];a[i]=[x-r*y for x,y in zip(a[i],a[k])]
  k+=1
  if k==len(a):break
 return tuple(tuple(row)for row in a[:k])
def prof(m):
 for a0 in range(m+1):
  a=[a0,m-a0]
  for b0 in range(m+1):
   for b1 in range(m-b0+1):
    b=[b0,b1,m-b0-b1]
    u=[i for i,x in enumerate(a)if x];v=[j for j,x in enumerate(b)if x]
    mat=[a[i]*b[j] for i in range(2)for j in range(3)]
    rows=[tuple(mat)]
    for i in u[1:]:
     for j in v[1:]:
      x=[0]*6
      for r,c,y in [(u[0],v[0],1),(i,j,1),(i,v[0],-1),(u[0],j,-1)]:
       x[r*3+c]+=y
      rows.append(tuple(x))
    assert len(rows)<=m
    yield canon(rows)
D={i:set(prof(i))for i in range(1,6)}
print('profiles',[(i,len(D[i]))for i in D])
H={0:{()}}
for d in range(1,6):
 H[d]=set()
 for m in range(1,d+1):
  for A in D[m]:
   for B in H[d-m]:
    C=canon(A+B)
    assert len(C)<=d
    H[d].add(C)
 print('spaces',d,len(H[d]),Counter(map(len,H[d])),flush=True)
def inside(W,L):
 # use rref to eliminate from vector
 x=list(map(F,W))
 for row in L:
  j=next(i for i,z in enumerate(row)if z)
  q=x[j]
  x=[a-q*b for a,b in zip(x,row)]
 return not any(x)

W=(1,5,3,2,5,2)
assert len(H[5])==1352
assert all(not inside(W,L)for L in H[5])
def normal(L):
 from math import lcm,gcd
 piv=[next(i for i,x in enumerate(row)if x)for row in L]
 f=next(i for i in range(6)if i not in piv);v=[F(0)]*6;v[f]=F(1)
 for i,j in enumerate(piv):v[j]=-L[i][f]
 l=lcm(*(x.denominator for x in v));v=[int(x*l)for x in v]
 g=gcd(*v);v=[x//g for x in v]
 if next(x for x in v if x)<0:v=[-x for x in v]
 return tuple(v)
maximal=[L for L in H[5]if len(L)==5]
ns=sorted(normal(L)for L in maximal)
assert len(ns)==27
assert all(sum(x*y for x,y in zip(n,W))!=0 for n in ns)
assert all(any(all(not sum(x*y for x,y in zip(n,row))for row in L)for n in ns)for L in H[5])
# Exact 5x5 weighted edge Gram, weighted outer products.
G=[[0]*5 for _ in range(5)]
for i in range(2):
 for j in range(3):
  w=W[3*i+j]
  for r in [i,j+2]:
   for s in [i,j+2]:G[r][s]+=w
assert G==[[9,0,1,5,3],[0,9,2,5,2],[1,2,3,0,0],[5,5,0,10,0],[3,2,0,0,5]]
assert all(sum(x*y for x,y in zip(row,(1,1,-1,-1,-1)))==0 for row in G)
# Analytic witness M=40000^2 is beyond the cofactor bound.
from math import factorial
C=factorial(5)*25**5
M=40000**2
assert M>C+1
print('PASS: tiny integer W',W,'27 maximal hyperplane normals nonzero, 1352 subspaces covered; cofactor bound',C)
