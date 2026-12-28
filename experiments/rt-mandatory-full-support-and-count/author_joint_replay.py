#!/usr/bin/env python3
"""Exact joint full-support and quadratic-count optimum on same N physical sources."""
from fractions import Fraction as F
from random import Random
rng=Random(291401)
def part(n,k):
 cuts=sorted(rng.sample(range(1,n),k-1)) if k>1 else []
 return [b-a for a,b in zip([0]+cuts,cuts+[n])]
cases=routes=caps=boxes=0
for N in range(3,24):
 for mode in range(2):
  sizes=[N-2,1,1] if mode==0 else part(N,3);m=max(sizes);K=6000*m*N*N
  nh=[K**i for i in range(N)];eps=F(1,100*m*N*nh[-1]);r=1-eps;D=r*r-r+1
  a=eps*eps/D;t=r**4/D;U=1/(r*r*D);base=[1,2,3]
  s0=(6*r**6-3*r**4-3*r**3+2*r*r+r-1)/(3*r*(1-r)*(2*r**3-1)*(r*r+r+1))
  s1=(r+1)*(3*r*r-r-1)/(3*r*(1-r)*(r*r+r+1))
  s2=(3*r**5-2*r*r-r+1)/(3*r*(1-r)*(r*r+r+1))
  assert all(x>0 for x in [s0,s1,s2]) and F(1,2)<t<1
  L0=[[1+s0+s2,1+s0,1+s2],[1+s0,1+s0+s1,1+s1],[1+s2,1+s1,1+s1+s2]]
  N0=[[L0[0][0],r*r*(1+r*s0),r**4*(1+s2/r)],[(1+s0/r)/r**2,L0[1][1],r*r*(1+r*s1)],[(1+r*s2)/r**4,(1+s1/r)/r**2,L0[2][2]]]
  M0=[[1+a if i==j else U if i<j else t for j in range(3)] for i in range(3)]
  pi0=[L0[i][i]/base[i] for i in range(3)]
  assert all(F(1,20)<eps*x<1 for x in pi0)
  gamma0=[sum(base[i]*(M0[i][j]-t) for i in range(3)) for j in range(3)]
  nc=[];g=[];w=[]
  for i,sz in enumerate(sizes):
   nn=part(m*base[i],sz);nc+=nn;g += [i]*sz;w += [F(x,m*base[i]) for x in nn]
  pi=[w[i]*pi0[g[i]]/m for i in range(N)]
  assert all(F(1,60*m*m)<eps*x<F(1,m) for x in pi)
  W=[pi[i]/nh[i] for i in range(N)]
  assert all(W[i]/W[j]>100*N*N for i in range(N) for j in range(i+1,N))
  H=[[W[i] if i==j else W[max(i,j)]/t for j in range(N)] for i in range(N)]
  LH=[[nh[i]*nh[j]*H[i][j] for j in range(N)] for i in range(N)]
  NH=[[LH[i][j] if i==j else t*LH[i][j] if i<j else LH[i][j]/t for j in range(N)] for i in range(N)]
  MH=[[1 if i==j else 1/t if i<j else t for j in range(N)] for i in range(N)]
  GC=[m*gamma0[g[j]] for j in range(N)]
  GH=[sum(nh[i]*(MH[i][j]-t) for i in range(N)) for j in range(N)]
  G=[x+y for x,y in zip(GC,GH)]
  assert all(0<x<1 for x in G)
  for j in range(N):
   assert GC[j]<42*m*eps and GH[j]<10*eps*N*nh[-1]
   assert GC[j]==sum(nc[i]*(M0[g[i]][g[j]]-t) for i in range(N))
   caps+=1
  for i in range(N):
   for j in range(N):
    LC=w[i]*w[j]*L0[g[i]][g[j]];NC=w[i]*w[j]*N0[g[i]][g[j]]
    assert NC<=pi[j]*nc[i] and NH[i][j]<=pi[j]*nh[i]
    if M0[g[i]][g[j]]>t:assert NC==pi[j]*nc[i]
    if MH[i][j]>t:assert NH[i][j]==pi[j]*nh[i]
    routes+=2
  assert sum(map(sum,L0))+sum(map(sum,LH))==t*(sum(map(sum,N0))+sum(map(sum,NH)))+sum(x*y for x,y in zip(pi,G))
  # Exact Hamilton positive box certificate for one factor per high-row unordered pair.
  rho2=lambda i,j: W[max(i,j)]/(W[min(i,j)]*t*t)
  q=F(1,5*N);d=[F(1)]*N;cycle={tuple(sorted((i,(i+1)%N))) for i in range(N)}
  assert len(cycle)==N
  for i in range(N):
   for j in range(i+1,N):
    ss=rho2(i,j);assert 0<ss<q*q
    if (i,j) not in cycle:d[i]-=q;d[j]-=ss/q
  assert all(F(4,5)<x<=1 for x in d)
  for i in range(N):
   ss=rho2((i-1)%N,i);lo=d[(i-1)%N]/2;hi=d[(i-1)%N]
   assert d[i]/2<d[i]-ss/lo<=d[i]-ss/hi<d[i];boxes+=1
  cases+=1
print('PASS',cases,'joint network instances',routes,'exact price comparisons',caps,'combined cap bounds',boxes,'sharp high-row Hamilton invariant boxes')
