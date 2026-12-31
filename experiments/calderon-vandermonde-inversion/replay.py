#!/usr/bin/env python3
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial,comb
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a,b=x;c,d=y;return a*c-b*d,a*d+b*c
def scale(x,k):return x[0]*k,x[1]*k
def prod(xs):
 p=(1,0)
 for x in xs:p=mul(p,x)
 return p
def sums(xs):
 p=(0,0)
 for x in xs:p=add(p,x)
 return p
def gc(z,n):return scale(prod((z[0]-j,z[1]) for j in range(n)),Q(1,factorial(n)))
@lru_cache(None)
def U(A,B,C,D):
 return scale(prod(product(range(A-C+1,A+1),range(B-D+1,B+1))),Q(1,factorial(C)**D*factorial(D)**C))
def row(A,B,C,D):return scale(prod(gc((A,y),C) for y in range(B-D+1,B+1)),Q(1,factorial(D)**C))
def col(A,B,C,D):
 return scale(mul(prod([(0,1)]*(C*D)),prod(gc((B,-x),D) for x in range(A-C+1,A+1))),Q(1,factorial(C)**D))
def mu(d,n):
 vals=[1]
 for m in range(1,n+1):vals.append(-sum(comb(m,r)**d*vals[r] for r in range(m)))
 return vals
rows=hyper=concat=ragged=ri=ci=0
column_ragged=fourblock=0
for A,B in product(range(6),repeat=2):
 for C,D in product(range(A+1),range(B+1)):
  v=U(A,B,C,D);assert v==row(A,B,C,D)==col(A,B,C,D);rows+=1
  # Direct hypergeometric rising factorial term, independently of falling-binomial form.
  h=prod((j-A,-y) for y in range(B-D+1,B+1) for j in range(C))
  h=scale(h,Q((-1)**(C*D),factorial(C)**D*factorial(D)**C))
  assert h==v;hyper+=1
  for c1 in range(C+1):
   c2=C-c1
   h=scale(mul(U(A-c2,B,c1,D),U(A,B,c2,D)),Q(1,comb(C,c1)**D))
   assert h==v;concat+=1
  for d1 in range(D+1):
   d2=D-d1
   h=scale(mul(U(A,B-d2,C,d1),U(A,B,C,d2)),Q(1,comb(D,d1)**C))
   assert h==v;concat+=1
# independent row cuts, with one ordinary width block and one complex Gaussian block
for A1,A2,D,C in product(range(1,4),range(1,4),range(1,4),range(4)):
 B=D;A=A1+A2
 if C>A:continue
 pred=sums(prod(mul(gc((A1,0),j),gc((A2,y),C-j)) for j,y in zip(js,range(1,D+1))) for js in product(range(C+1),repeat=D))
 assert U(A,B,C,D)==scale(pred,Q(1,factorial(D)**C));ragged+=1
# Symmetric column independent-cut test.
for B1,B2,C,D in product(range(1,4),range(1,4),range(1,4),range(4)):
 A=C;B=B1+B2
 if D>B:continue
 pred=sums(prod(mul(gc((B1,0),j),gc((B2,-x),D-j)) for j,x in zip(js,range(1,C+1))) for js in product(range(D+1),repeat=C))
 pred=scale(mul(prod([(0,1)]*(C*D)),pred),Q(1,factorial(C)**D))
 assert U(A,B,C,D)==pred;column_ragged+=1
# Combined geometric split into the exact four translated corners.
for A,B in product(range(5),repeat=2):
 for C,D in product(range(A+1),range(B+1)):
  for c1,d1 in product(range(C+1),range(D+1)):
   c2=C-c1;d2=D-d1
   q=prod([U(A-c2,B-d2,c1,d1),U(A-c2,B,c1,d2),U(A,B-d2,c2,d1),U(A,B,c2,d2)])
   assert U(A,B,C,D)==scale(q,Q(1,comb(C,c1)**D*comb(D,d1)**C));fourblock+=1
# Concrete actual Gaussian diagonal-only convolution failure.
left=prod(gc((2,y),1) for y in [1,2])
naive=sums(prod(mul(gc((1,0),j),gc((1,y),1-j)) for y in [1,2]) for j in [0,1])
assert sub(left,naive)==(2,3)
# Exact fixed-D row and fixed-C column inverses.
for B in range(5):
 for D in range(B+1):
  v=mu(D,8)
  for A in range(9):
   for k in range(A+1):
    lhs=sums(scale(mul(U(A,B,A-j,D),U(j,B,j-k,D)),v[j-k]) for j in range(k,A+1))
    rhs=sums(scale(mul(U(A,B,A-j,D),U(j,B,j-k,D)),v[A-j]) for j in range(k,A+1))
    assert lhs==rhs==((1,0) if A==k else (0,0));ri+=2
for A in range(5):
 for C in range(A+1):
  v=mu(C,8)
  for B in range(9):
   for k in range(B+1):
    lhs=sums(scale(mul(U(A,B,C,B-j),U(A,j,C,j-k)),v[j-k]) for j in range(k,B+1))
    rhs=sums(scale(mul(U(A,B,C,B-j),U(A,j,C,j-k)),v[B-j]) for j in range(k,B+1))
    assert lhs==rhs==((1,0) if B==k else (0,0));ci+=2
assert mu(1,8)==[(-1)**j for j in range(9)]
assert mu(0,8)==[1,-1]+[0]*7
# Formal reciprocal series coefficients: ordinary Cauchy product after factorial scaling.
series=0
for d in range(7):
 v=mu(d,10)
 for m in range(11):
  assert sum(Q(v[j],factorial(j)**d*factorial(m-j)**d) for j in range(m+1))==(1 if m==0 else 0);series+=1
# Full product-poset inversion using independent dense matrix operations.
P=list(product(range(5),repeat=2));n=len(P);Z0=(0,0);I1=(1,0)
def mm(A,B):return [[sums(mul(A[i][k],B[k][j]) for k in range(n) if A[i][k]!=Z0 and B[k][j]!=Z0) for j in range(n)] for i in range(n)]
def plus(A,B):return [[add(A[i][j],B[i][j]) for j in range(n)] for i in range(n)]
def minus(A):return [[neg(v) for v in row] for row in A]
I=[[I1 if i==j else Z0 for j in range(n)] for i in range(n)]
M=[];Z=[];Delta=[]
for A,B in P:
 mr=[];zr=[];dr=[]
 for X,Y in P:
  if X<=A and Y<=B:
   mr.append(U(A,B,A-X,B-Y));zr.append(I1)
   dr.append(((-1)**(A-X+B-Y),0) if A-X<=1 and B-Y<=1 else Z0)
  else:mr.append(Z0);zr.append(Z0);dr.append(Z0)
 M.append(mr);Z.append(zr);Delta.append(dr)
assert mm(Z,Delta)==mm(Delta,Z)==I
K=plus(mm(M,Delta),minus(I))
for i,(A,B) in enumerate(P):
 for j,(X,Y) in enumerate(P):
  C,D=A-X,B-Y
  pred=Z0
  if C>0 and D>0:
   pred=add(sub(sub(U(A,B,C,D),U(A,B,C-1,D)),U(A,B,C,D-1)),U(A,B,C-1,D-1))
  assert K[i][j]==pred
S=I;power=I
for r in range(1,6):
 power=mm(power,K)
 if r==5:assert all(v==Z0 for row0 in power for v in row0)
 S=plus(S,power if r%2==0 else minus(power))
Inv=mm(Delta,S)
assert mm(M,Inv)==mm(Inv,M)==I
print(dict(row_col=rows,hypergeom=hyper,geometric_concat=concat,ragged=ragged,column_ragged=column_ragged,fourblock=fourblock,naive_counterexample=(2,3),row_inverse=ri,col_inverse=ci,mu_series=series,full_bivariate_entries=2*n*n))
print("RESULT PASS")
