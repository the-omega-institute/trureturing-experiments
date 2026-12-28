#!/usr/bin/env python3
"""Exact stationary-price iff controls beyond moderate price spread."""
from fractions import Fraction as F
from random import Random
rng=Random(291501)
def balance(A):
 return [sum(row)-sum(A[j][i] for j in range(len(A))) for i,row in enumerate(A)]
beyond=fail=cycle=terms=0
for den in range(40,180):
 r=1-F(1,den);h=[F(1),r,r*r];W=[x*x for x in h]
 beta=(1+r*r)/r;v=[F(1),-beta,F(1)];eta=(1-r)/(beta+r)
 assert sum(h[i]*v[i] for i in range(3))==0
 S=[[1+eta*v[i]*v[j] for j in range(3)] for i in range(3)]
 M=[[h[i]*S[i][j]/h[j] for j in range(3)] for i in range(3)]
 t=r*r*(1+eta);assert t==r*(1-eta*beta) and r*r<t<1
 assert min(map(min,M))==t and all(x>0 for row in M for x in row)
 assert max(W)/min(W)>1/t**2
 N=[[W[j] for j in range(3)] for i in range(3)]
 L=[[h[i]*h[j] for j in range(3)] for i in range(3)]
 G=[[M[i][j]*N[i][j] for j in range(3)] for i in range(3)]
 assert balance(G)==[0,0,0]
 assert sum(map(sum,G))==sum(map(sum,L))
 gamma=[sum(M[i][j]-t for i in range(3)) for j in range(3)]
 assert all(0<x<1 for x in gamma)
 assert sum(map(sum,L))==t*sum(map(sum,N))+sum(W[i]*gamma[i] for i in range(3))
 # Exact derivative necessary spread bound at positive rank-one contact.
 A=F(3);B=sum(h);C=sum(W)
 for i in range(3):
  assert sum(M[i][j]*W[j] for j in range(3))==B*h[i]
  assert sum(M[j][i] for j in range(3))==B/h[i]
  assert t*C/B<=h[i]<=B/(t*A)
 assert max(h)/min(h)<=B*B/(t*t*A*C)<=1/t**2
 beyond+=1
# Fixed-price outside-threshold two-contact matrix has unbalanced bar F.
for den in range(20,120):
 t=1-F(1,den);h=[1/t+F(1,den**2),F(1)];W=[x*x for x in h]
 M=[[F(1),1/t],[t,F(1)]]
 N=[[W[0],W[1]],[W[1]/t**2,W[1]]]
 L=[[W[0],W[1]/t],[W[1]/t,W[1]]]
 bar=[[W[j] for j in range(2)] for i in range(2)]
 Fb=[[M[i][j]*bar[i][j] for j in range(2)] for i in range(2)]
 Fm=[[M[i][j]*N[i][j] for j in range(2)] for i in range(2)]
 Dn=[[bar[i][j]-N[i][j] for j in range(2)] for i in range(2)]
 assert balance(Fm)==[0,0] and any(balance(Fb))
 assert balance(Fb)==[t*x for x in balance(Dn)]
 assert L[0][0]*L[1][1]>L[0][1]**2
 fail+=1
# Arbitrary balanced nonnegative directed flows from positive cycles. Exact
# rational weights avoid evaluating logarithms; balance and weighted AMGM
# compared directly. These are algebra controls, not sampled physical optima.
for _ in range(500):
 n=rng.randrange(2,12);h=[F(rng.randrange(1,20),rng.randrange(1,10)) for _ in range(n)]
 A=[[F(0)]*n for _ in range(n)]
 for k in range(rng.randrange(1,15)):
  S=rng.sample(range(n),rng.randrange(2,n+1));w=F(rng.randrange(1,9),rng.randrange(1,9))
  for i,j in zip(S,S[1:]+S[:1]):A[i][j]+=w;terms+=1
 assert balance(A)==[0]*n
 assert sum(h[i]/h[j]*A[i][j] for i in range(n) for j in range(n))>=sum(map(sum,A))
 cycle+=1
print('PASS',beyond,'actual stationary one-contact rows beyond price threshold',fail,'nonstationary fixed-price rank2 rows',cycle,'balanced arbitrary-flow algebra panels',terms,'cycle arcs')
