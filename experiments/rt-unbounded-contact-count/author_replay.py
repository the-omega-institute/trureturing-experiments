#!/usr/bin/env python3
"""Exact unbounded contact-count construction: arbitrary integer branching, rational caps."""
from fractions import Fraction as F
from random import Random
rng=Random(291220261)
cases=edges=routes=prop=gate=0
for N in range(3,41):
 R=100*N*N;t=1-F(1,100*N*R**(N-1))
 gamma=[F(0)]*N;totL=totMom=F(0)
 for reverse in (False,True):
  order=list(range(N))[::-1] if reverse else list(range(N))
  n=[R**i for i in range(N)];W=[F(1,x) for x in n]
  L=[[F(0)]*N for _ in range(N)];Mom=[[F(0)]*N for _ in range(N)]
  paid=[F(0)]*N
  for i in range(N):
   for j in range(i+1,N):
    v=W[i]/(4*N);w=(W[j]/t)**2/v
    assert 0<v<=W[i]/(4*N) and 0<w<W[j]/(4*N)
    paid[i]+=v;paid[j]+=w
    L[i][j]=L[j][i]=n[i]*n[j]*W[j]/t
    Mom[i][j]=t*L[i][j];Mom[j][i]=L[i][j]/t
    # For pair, use squared z and squared amplitudes, exact cross-moments.
    zi2=n[i]**2*v;zj2=n[j]**2*w
    assert L[i][j]**2==zi2*zj2
    assert Mom[i][j]*Mom[j][i]==L[i][j]**2
    assert (1/t)*Mom[i][j]+t*Mom[j][i]==2*L[i][j]
    edges+=1
  for i in range(N):
   assert paid[i]<W[i]/4 and W[i]-paid[i]>0
   L[i][i]=Mom[i][i]=n[i]
  for i in range(N):
   for j in range(N):
    M=F(1) if i==j else 1/t if i<j else t
    B=M-t
    assert B>=0 and B<3*(1-t)
    gamma[order[j]]+=n[i]*B
    assert Mom[i][j]<=n[i]
    if B>0:assert Mom[i][j]==n[i]
    if i>j:assert Mom[i][j]<n[i]
    totL+=L[i][j];totMom+=Mom[i][j];routes+=1
  # Exact residual test for rational amplitude vectors.
  for _ in range(10):
   x=[F(rng.randrange(7),5) for _ in range(N)]
   y=[F(rng.randrange(7),7) for _ in range(N)]
   z=sum(a*b for a,b in zip(x,y))
   lhs=sum((F(1) if i==j else 1/t if i<j else t)*y[i]**2*x[j]**2 for i in range(N) for j in range(N))-z*z
   rhs=sum((y[i]*x[j]-t*y[j]*x[i])**2/t for i in range(N) for j in range(i+1,N))
   assert lhs==rhs>=0
   gate+=1
 assert all(0<g<F(3,50) for g in gamma)
 assert totMom>0 and totL==t*totMom+sum(gamma)
 # Every nonempty source seed closes under both opposing active-route directions.
 for seed in range(N):
  active=set([seed])
  next1=active|{i for j in active for i in range(j)}
  next2=next1|{i for j in next1 for i in range(j+1,N)}
  assert next2==set(range(N))
  prop+=1
 assert t**2!=t # pair ratio-cycle forces no tight triples
 cases+=1
print('PASS',cases,'instances',edges,'exact pair factors',routes,'price/route checks',gate,'all-pairs residual controls',prop,'positive-price seed closures')
