#!/usr/bin/env python3
"""Exact price-spread theorem examples and deficiency-budget identities."""
from fractions import Fraction as F
from random import Random
rng=Random(291401)
def check(M,t,n,k,rootW,L,N,expect_one=False):
 W=[x*x for x in rootW];pi=[W[i]*n[i] for i in range(len(n))]
 s=len(n);barN=[[k*n[i]*n[j]*W[j] for j in range(s)] for i in range(s)]
 barL=[[k*n[i]*n[j]*rootW[i]*rootW[j] for j in range(s)] for i in range(s)]
 d=[F(min(x,k),k) for x in n]
 gamma=[sum((n[i]*(min(n[i],k) if i==j else k))*(M[i][j]-t) for i in range(s)) for j in range(s)]
 assert all(0<g<1 for g in gamma)
 for i in range(s):
  assert N[i][i]==d[i]*barN[i][i]
  for j in range(s):
   assert 0<=N[i][j]<=barN[i][j] and 0<=L[i][j]<=barL[i][j]
   if M[i][j]>t and i!=j:assert N[i][j]==barN[i][j]
   assert L[i][j]**2<=N[i][j]*N[j][i]
   assert 2*(barL[i][j]-L[i][j])>=rootW[i]/rootW[j]*(barN[i][j]-N[i][j])+rootW[j]/rootW[i]*(barN[j][i]-N[j][i])
 assert sum(map(sum,L))==t*sum(map(sum,N))+sum(pi[i]*gamma[i] for i in range(s))
 bar_energy=sum(M[i][j]*barN[i][j]-barL[i][j] for i in range(s) for j in range(s))
 assert bar_energy>=0
 lhs=sum((rootW[i]/rootW[j]-t)*(barN[i][j]-N[i][j]) for i in range(s) for j in range(s) if i!=j)
 budget=sum((M[i][i]-1)*(1-d[i])*barN[i][i] for i in range(s))
 assert lhs<=budget
 if expect_one:
  assert max(rootW)/min(rootW)<=1/t and L==barL and N==barN and budget==0
 return lhs,budget,len(n)**2
moderate=threshold=outside=cyclic=checks=0
for _ in range(250):
 s=rng.randrange(2,8);t=F(99,100);h=[1+F(rng.randrange(1,10),10000) for i in range(s)]
 n=[1]*s;k=1;W=[x*x for x in h];M=[[h[i]/h[j] for j in range(s)] for i in range(s)]
 L=[[h[i]*h[j] for j in range(s)] for i in range(s)];N=[[W[j] for j in range(s)] for i in range(s)]
 assert min(map(min,M))>t and max(h)/min(h)<1/t
 _,_,z=check(M,t,n,k,h,L,N,True);checks+=z;moderate+=1
for den in range(20,120):
 t=1-F(1,den)
 for delta in [F(0),F(1,den*den)]:
  h=[1/t+delta,F(1)];W=[v*v for v in h]
  M=[[F(1),1/t],[t,F(1)]]
  L=[[W[0],W[1]/t],[W[1]/t,W[1]]]
  N=[[W[0],W[1]],[W[1]/(t*t),W[1]]]
  _,_,z=check(M,t,[1,1],1,h,L,N,delta==0);checks+=z
  if delta==0:threshold+=1
  else:
   assert L[0][0]*L[1][1]>L[0][1]**2
   outside+=1
for den in range(80,121):
 r=1-F(1,den);D=r*r-r+1;a=(1-r)**2/D;b=1/D;c=r*r/D;t=c
 M=[[1+a if i==j else b if (j-i)%3==1 else c for j in range(3)] for i in range(3)]
 assert all(sum(row)==3 for row in M)
 assert M[0][1]*M[1][2]*M[2][0]!=M[1][0]*M[2][1]*M[0][2]
 L=N=[[F(1)]*3 for _ in range(3)]
 _,_,z=check(M,t,[1]*3,1,[F(1)]*3,L,N,True);checks+=z;cyclic+=1
# Actual strict-cap unsaturated and rank-deficient mixed threshold comparison:
# n=(1,1), k=2; pair type scaled e=1, a_i=s_i².
def_cases=0
for num in range(480,500):
 sa=F(num,100000);sb=F(1,100);ai=sa*sa;aj=sb*sb;c=1-sa*sb
 t=c*2*sa/sb;U=c*c/t;M=[[1+ai,U],[t,1+aj]]
 h=[1/sa,1/sb]
 L=[[1/ai,1/(sa*sb)],[1/(sa*sb),1/aj]]
 N=[[1/ai,L[0][1]*t/c],[L[1][0]*c/t,1/aj]]
 lhs,D,z=check(M,t,[1,1],2,h,L,N);checks+=z
 assert D>0 and M[0][1]*M[1][0]==(1-sa*sb)**2
 def_cases+=1
print('PASS',moderate,'moderate actual optima',threshold,'inclusive threshold',outside,'fixed-price rank2 cases',cyclic,'actual nonsymmetric unsaturated rows',def_cases,'positive deficiency rows',checks,'exact moment checks')
