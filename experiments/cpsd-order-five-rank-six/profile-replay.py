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

def matmul(A,B):return [[sum(a*b for a,b in zip(row,col))for col in zip(*B)]for row in A]
def trace(A):return sum(A[i][i]for i in range(len(A)))
def direct(A,B):
 n,m=len(A),len(B)
 return [row+[F(0)]*m for row in A]+[[F(0)]*n+row for row in B]
def zero(n):return [[F(0)]*n for _ in range(n)]
def identity(n):return [[F(i==j)for j in range(n)]for i in range(n)]
def scale(A,x):return [[x*a for a in row]for row in A]
def sub(A,B):return [[a-b for a,b in zip(x,y)]for x,y in zip(A,B)]
def outer(v):return [[a*b for b in v]for a in v]
def gram(f):return [[trace(matmul(A,B))for B in f]for A in f]
def expected(W):
 G=[[F(0)]*5 for _ in range(5)]
 for i in range(2):
  for j in range(3):
   for r in [i,j+2]:
    for s in [i,j+2]:G[r][s]+=W[3*i+j]
 return G
def block(sq,P,bs):
 # P is an explicit real projection; bs assign one output label per coordinate.
 n=len(P); I=identity(n)
 assert matmul(P,P)==P and P==list(map(list,zip(*P)))
 return [scale(P,sq),scale(sub(I,P),sq)]+[scale([[F(i==k and bs[i]==j)for k in range(n)]for i in range(n)],sq)for j in range(3)]
def single(i,j,sq):
 return block(sq,[[F(i==0)]],[j])
def combine(blocks):
 out=blocks[0]
 for B in blocks[1:]:out=[direct(a,b)for a,b in zip(out,B)]
 return out
examples=[]
examples.append((3,(1,4,4,8,5,5),[block(3,outer([F(1,3),F(2,3),F(2,3)]),[0,1,2])]))
B=block(5,outer([F(3,5),F(4,5)]),[0,1])
S0=single(0,2,2);S1=single(1,2,3)
examples.append((4,(9,16,4,16,9,9),[B,S0,S1]))
examples.append((5,(10,16,4,16,9,9),[B,S0,S1,single(0,0,1)]))
for d,W,Bs in examples:
 f=combine(Bs);assert len(f[0])==d
 assert gram(f)==expected(W)
 assert all(not inside(W,L)for L in H[d-1])
 print('exact real rational CPSD factor dimension',d,'W',W)
W=(1,5,3,2,5,2)
assert all(not inside(W,L)for L in H[5])
print('dimension 6 exact as in main theorem; all possible dimensions 3,4,5,6 attained')
