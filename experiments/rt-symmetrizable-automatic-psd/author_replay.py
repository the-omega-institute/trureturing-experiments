#!/usr/bin/env python3
"""Exact rational replay for arbitrary-tie symmetrizable incidence contact theorem."""
from fractions import Fraction as F
from random import Random
rng=Random(29122026)
def floor(h,g,t):return t*max(h/g,g/h)
def groupify(h,P,S,t):
 n=len(h);par=list(range(n))
 def root(i):
  while par[i]!=i:i=par[i]
  return i
 for i in range(n):
  for j in range(i+1,n):
   linked=(h[i]!=h[j] and P[i]==P[j]) or (h[i]==h[j] and S[i][j]>t)
   if linked:
    assert P[i]==P[j]
    par[root(i)]=root(j)
 groups={}
 for i in range(n):groups.setdefault(root(i),[]).append(i)
 return sorted(groups.values(),key=lambda G:(min(h[i] for i in G),max(h[i] for i in G),G))
def replay(h,branch,P,S,t):
 w=[F(n)/q for n,q in zip(branch,h)];G=groupify(h,P,S,t);m=len(G)
 a=[sum(w[i]/h[i] for i in A) for A in G]
 b=[sum(w[i] for i in A) for A in G]
 c=[sum(branch[i] for i in A) for A in G]
 assert all(max(h[i] for i in A)<=min(h[j] for j in B) for A,B in zip(G,G[1:]))
 SB=[[sum(w[i]*S[i][j]*w[j] for i in A for j in B) for B in G] for A in G]
 KB=[[SB[i][j]-b[i]*b[j] for j in range(m)] for i in range(m)]
 excess=[sum(w[i]*w[j]*(S[i][j]-floor(h[i],h[j],t)) for i in A for j in A) for A in G]
 assert all(x>0 for x in excess)
 for i in range(m):
  assert SB[i][i]>t*a[i]*c[i]
  for j in range(i+1,m):
   assert SB[i][j]==t*a[i]*c[j]
 def f(s,u):
  return sum(u[g]*w[i]*(floor(s,h[i],t)-1) for g,A in enumerate(G) for i in A)
 checks=[0,0,0]
 for _ in range(8):
  u=[F(rng.randrange(5),5) for _ in G]
  for i,A in enumerate(G):
   assert sum(KB[i][j]*u[j] for j in range(m))==sum(w[k]*f(h[k],u) for k in A)+excess[i]*u[i]
   checks[0]+=1
  lo,hi=sorted(rng.choices(h,k=2));q=F(rng.randrange(11),10)
  assert f(q*lo+(1-q)*hi,u)<=q*f(lo,u)+(1-q)*f(hi,u)
  checks[1]+=1
  for i in range(m):
   for j in range(i+2,m):
    left=[h[k] for k in G[i] if f(h[k],u)<0]
    right=[h[k] for k in G[j] if f(h[k],u)<0]
    if left and right:
     for A in G[i+1:j]:
      assert all(f(h[k],u)<0 for k in A)
      checks[2]+=len(A)
 return checks,m
C=[0,0,0];total_groups=tied=spanning=0
for trial in range(440):
 n=rng.randrange(2,14);h=sorted(F(rng.randrange(1,8),4) for _ in range(n))
 branch=[rng.randrange(1,20) for _ in h]
 P=sorted([rng.randrange(1,6) for _ in h],reverse=True)
 t=F(rng.randrange(1,15),20)
 S=[[floor(h[i],h[j],t) for j in range(n)] for i in range(n)]
 for i in range(n):
  S[i][i]=1+F(rng.randrange(5),8)
  for j in range(i+1,n):
   if P[i]==P[j] and rng.choice([True,False]):
    S[i][j]+=F(rng.randrange(1,8),20);S[j][i]=S[i][j]
 G=groupify(h,P,S,t)
 spanning+=sum(min(h[i] for i in A)<max(h[i] for i in A) for A in G)
 tied+=sum(h[i]==h[j] for i in range(n) for j in range(i))
 counts,m=replay(h,branch,P,S,t);C=[x+y for x,y in zip(C,counts)];total_groups+=m
# Exact physical constant gauge certificates for arbitrary heterogeneous branches.
# n_i arbitrary; z_i=n_i, contact moments CP rank1, all crosses zero. t near1 assures caps<1.
actual=0
for _ in range(300):
 n=[rng.randrange(1,10) for _ in range(rng.randrange(1,10))]
 k=rng.randrange(1,14);t=F(999999,1000000);N=sum(n);r=[min(x,k) for x in n]
 B=[(1-t)*F(N,x) for x in n];gam=[n[i]*r[i]*B[i] for i in range(len(n))]
 assert all(0<g<1 for g in gam)
 price=[F(n[i],r[i]) for i in range(len(n))]
 S=[[t+(B[i] if i==j else 0) for j in range(len(n))] for i in range(len(n))]
 K=[[S[i][j]-1 for j in range(len(n))] for i in range(len(n))]
 for i in range(len(n)):
  assert sum(K[i][j]*n[j] for j in range(len(n)))==0
  for j in range(len(n)):
   Cij=n[i]*(r[i] if i==j else k)
   assert n[i]*n[j]<=price[j]*Cij
   if i==j:assert n[i]*n[j]==price[j]*Cij
   actual+=1
 assert sum(n)**2==t*sum(n)**2+sum(price[i]*gam[i] for i in range(len(n)))
 # PSD by explicit weighted pair-square decomposition:
 for _ in range(4):
  v=[F(rng.randrange(-9,10),5) for _ in n]
  qf=sum(v[i]*K[i][j]*v[j] for i in range(len(n)) for j in range(len(n)))
  sos=(1-t)*sum(F(n[j],n[i])*v[i]**2+F(n[i],n[j])*v[j]**2-2*v[i]*v[j] for i in range(len(n)) for j in range(i+1,len(n)))
  assert qf==sos>=0
print('PASS grouped controls',C,'total groups',total_groups,'spanning groups',spanning,'gauge ties',tied,'exact constant-gauge certificates',actual)
