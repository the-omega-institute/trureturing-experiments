#!/usr/bin/env python3
"""Exact ternary tight-line moments and four-node positive quadrature algebra."""
from fractions import Fraction as F
from random import Random
rng=Random(291218)
def trim(p):
 p=list(p)
 while len(p)>1 and not p[-1]:p.pop()
 return p
def add(p,q):
 z=[F(0)]*max(len(p),len(q))
 for i,x in enumerate(p):z[i]+=x
 for i,x in enumerate(q):z[i]+=x
 return trim(z)
def scale(p,a):return trim([x*a for x in p])
def mul(p,q):
 z=[F(0)]*(len(p)+len(q)-1)
 for i,x in enumerate(p):
  for j,y in enumerate(q):z[i+j]+=x*y
 return trim(z)
def power(p,k):
 z=[F(1)]
 for _ in range(k):z=mul(z,p)
 return z
def prod(arr):
 z=[F(1)]
 for p in arr:z=mul(z,p)
 return z
def peval(p,x):
 z=F(0)
 for a in reversed(p):z=z*x+a
 return z
def divmodp(p,q):
 p=trim(p);Q=[F(0)]*max(1,len(p)-len(q)+1)
 while len(p)>=len(q) and p!=[0]:
  d=len(p)-len(q);a=p[-1]/q[-1];Q[d]+=a
  p=add(p,[F(0)]*d+scale(q,-a))
 return trim(Q),trim(p)
def solve(A,b):
 B=[list(map(F,row))+[F(y)] for row,y in zip(A,b)];n=len(B)
 for j in range(n):
  i=next(i for i in range(j,n) if B[i][j])
  B[i],B[j]=B[j],B[i];a=B[j][j];B[j]=[x/a for x in B[j]]
  for i in range(n):
   if i!=j:
    a=B[i][j];B[i]=[x-a*y for x,y in zip(B[i],B[j])]
 return [r[-1] for r in B]
controls=division=orthog=roots=0
for _ in range(120):
 h=[F(rng.randrange(1,10),rng.randrange(1,8)) for _ in range(3)]
 a=F(rng.randrange(1,9),10);v=[0,1,-1]
 M=[[h[j]/h[i]*(1+a*v[i]*v[j]) for j in range(3)] for i in range(3)]
 assert min(map(min,M))>0
 p=[[F(0),F(1)],[h[2]/(h[1]+h[2]),-h[2]/(h[1]+h[2])],[h[1]/(h[1]+h[2]),-h[1]/(h[1]+h[2])]]
 r=[add(add(scale(p[0],M[i][0]),scale(p[1],M[i][1])),scale(p[2],M[i][2])) for i in range(3)]
 D=[F(0)]
 for i in range(3):D=add(D,mul(p[i],prod([power(r[j],2) for j in range(3) if j!=i])))
 PN=[[mul(mul(p[i],p[j]),prod([power(r[k],2-2*(k==i)) for k in range(3)])) for j in range(3)] for i in range(3)]
 PL=[[mul(mul(p[i],p[j]),prod([power(r[k],2-(k==i)-(k==j)) for k in range(3)])) for j in range(3)] for i in range(3)]
 nodes=[F(i,12) for i in range(13)]
 lambdas=[F(rng.randrange(1,12)) for _ in nodes];norm=sum(lambdas);lambdas=[x/norm for x in lambdas]
 mass=[w/peval(D,s) for s,w in zip(nodes,lambdas)]
 assert all(w>0 for w in mass)
 moments=[sum(w*s**k for s,w in zip(nodes,mass)) for k in range(8)]
 coeff=solve([[moments[i+j] for j in range(4)] for i in range(4)],[-moments[i+4] for i in range(4)])
 Q=coeff+[F(1)]
 for j in range(4):
  assert sum(Q[k]*moments[k+j] for k in range(5))==0
  orthog+=1
 # Exact rational sign brackets; grid count uses sign changes and exact root hits.
 n=100;count=0
 while n<=10000:
  prev=None;count=0;zero=False
  for i in range(n+1):
   x=F(i,n);v0=peval(Q,x)
   if not v0:
    count+=1;prev=None;zero=True
   else:
    sign=v0>0
    if prev is not None and prev!=sign:count+=1
    prev=sign
  if count==4:break
  n*=2
 assert count==4
 roots+=count
 for s0,w in zip(nodes,lambdas):
  pp=[peval(q,s0) for q in p];rr=[peval(q,s0) for q in r]
  assert sum(pp)==1 and all(x>=0 for x in pp)
  assert all(x>0 for x in rr) and sum(x/y for x,y in zip(pp,rr))==1
  T=sum(x/y**2 for x,y in zip(pp,rr));qq=[x/y**2/T for x,y in zip(pp,rr)]
  assert sum(qq)==1 and peval(D,s0)==T*rr[0]**2*rr[1]**2*rr[2]**2
  for i in range(3):
   for j in range(3):
    assert peval(PN[i][j],s0)/peval(D,s0)==qq[i]*pp[j]
    assert peval(PL[i][j],s0)/peval(D,s0)==pp[i]*pp[j]/(rr[i]*rr[j]*T)
    controls+=2
 for P in [p for A in [PN,PL] for row in A for p in row]:
  assert len(P)<=7
  q,rem=divmodp(P,Q)
  assert len(q)<=3 and add(mul(q,Q),rem)==trim(P)
  integral=lambda p:sum(c*moments[i] for i,c in enumerate(p))
  assert integral(P)==integral(rem)
  division+=1
print('PASS',120,'actual gauge line profiles',controls,'full moment values',orthog,'orthogonality checks',roots,'exact root signs',division,'degree-six polynomial divisions')
