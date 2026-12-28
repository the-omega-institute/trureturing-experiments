#!/usr/bin/env python3
"""Exact arbitrary-N full-support clone lift of sharp ternary incidence optimum."""
from fractions import Fraction as F
from random import Random
rng=Random(291301)
def partition(total,size):
 cuts=sorted(rng.sample(range(1,total),size-1)) if size>1 else []
 return [b-a for a,b in zip([0]+cuts,cuts+[total])]
routes=caps=labels=groups=cases=0
for N in range(3,81):
 for mode in range(2):
  if mode==0:sizes=[N-2,1,1]
  else:sizes=partition(N,3)
  m=max(sizes);r=1-F(1,100*m);D=r*r-r+1;a=(1-r)**2/D;b=1/D;c=r*r/D;t=c*c/b;U=b*b/c
  s0=(6*r**6-3*r**4-3*r**3+2*r*r+r-1)/(3*r*(1-r)*(2*r**3-1)*(r*r+r+1))
  s1=(r+1)*(3*r*r-r-1)/(3*r*(1-r)*(r*r+r+1))
  s2=(3*r**5-2*r*r-r+1)/(3*r*(1-r)*(r*r+r+1))
  assert all(x>0 for x in [s0,s1,s2])
  assert r**3>F(2,3) and 0<t<1
  assert 2*r*r*(1+r*s0)==1+s0+s1
  assert F(3,2)*r*r*(1+r*s1)==1+s1+s2
  assert 3*r**4*(1+s2/r)==1+s1+s2
  assert F(9,2)*r**3*(r-1)*(2*r**3-1)*(r*r+r+1)<0
  L=[[1+s0+s2,1+s0,1+s2],[1+s0,1+s0+s1,1+s1],[1+s2,1+s1,1+s1+s2]]
  NN=[[L[0][0],r*r*(1+r*s0),r**4*(1+s2/r)],[(1+s0/r)/r**2,L[1][1],r*r*(1+r*s1)],[(1+r*s2)/r**4,(1+s1/r)/r**2,L[2][2]]]
  base=[1,2,3];pi=[L[i][i]/base[i] for i in range(3)]
  M=[[1+a if i==j else U if i<j else t for j in range(3)] for i in range(3)]
  gamma=[sum(base[i]*(M[i][j]-t) for i in range(3)) for j in range(3)]
  assert all(0<m*x<F(42,100) for x in gamma)
  assert max(M[i][j]-t for i in range(3) for j in range(3))<7*(1-r)
  n=[];g=[];w=[]
  for i,size in enumerate(sizes):
   part=partition(m*base[i],size);n+=part;g += [i]*size;w += [F(v,m*base[i]) for v in part]
  assert len(n)==N and all(x>0 for x in n)
  price=[w[j]*pi[g[j]]/m for j in range(N)]
  G=[m*gamma[g[j]] for j in range(N)]
  assert all(x>0 for x in price)
  totL=totN=F(0)
  for i in range(N):
   assert sum(n[j]*(M[g[j]][g[i]]-t) for j in range(N))==G[i]
   caps+=1
   for j in range(N):
    lp=w[i]*w[j]*L[g[i]][g[j]]
    np=w[i]*w[j]*NN[g[i]][g[j]]
    assert np<=price[j]*n[i]
    if M[g[i]][g[j]]>t:assert np==price[j]*n[i]
    else:assert np<price[j]*n[i]
    if g[i]==g[j]:
     assert np==lp and lp/(n[i]*n[j])==price[i]/n[i]==price[j]/n[j]
    totL+=lp;totN+=np;routes+=1
  assert totL==sum(map(sum,L)) and totN==sum(map(sum,NN))
  assert sum(x*y for x,y in zip(price,G))==sum(x*y for x,y in zip(pi,gamma))
  assert totL==t*totN+sum(x*y for x,y in zip(price,G))
  for i in range(3):
   assert sum(w[j] for j in range(N) if g[j]==i)==1
   groups+=1
  # exact lift of every grouped probability pair to proportional clone ratios.
  for pair in range(4):
   if pair==0:p=[1,1,1];q=[1,1,1]
   else:
    i,j=[(0,1),(1,2),(2,0)][pair-1];p=[0,0,0];q=[0,0,0];p[i]=q[i]=1;p[j]=r;q[j]=1/r
   h=[F(1),1/r**2,1/r**4];P=[F(p[i])/h[i] for i in range(3)];Q=[q[i]*h[i] for i in range(3)]
   pp=[w[j]*P[g[j]] for j in range(N)];qq=[w[j]*Q[g[j]] for j in range(N)]
   assert all(sum(pp[j] for j in range(N) if g[j]==i)==P[i] and sum(qq[j] for j in range(N) if g[j]==i)==Q[i] for i in range(3))
   if pair==0:assert all(x>0 and y>0 for x,y in zip(pp,qq))
   labels+=N
  cases+=1
print('PASS',cases,'arbitrary label partitions',routes,'exact route/Gram checks',caps,'caps',groups,'group masses',labels,'contact label lifts')
