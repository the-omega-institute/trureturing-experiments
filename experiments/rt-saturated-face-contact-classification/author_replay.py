#!/usr/bin/env python3
"""Exact rational checks for saturated-diagonal contact classification."""
from fractions import Fraction as F
from random import Random
rng=Random(12029)
def psd(A):
 B=[list(map(F,row)) for row in A]
 for i in range(len(B)):
  p=B[i][i]
  if p<0:return False
  if not p:
   if any(B[i][j] for j in range(i+1,len(B))):return False
   continue
  for j in range(i+1,len(B)):
   for k in range(i+1,len(B)):
    B[j][k]-=B[j][i]*B[i][k]/p
 return True
def classify(h,d,t):
 n=len(h);W=[x*x for x in h]
 M=[[max(t,min(1/t,h[i]/h[j])) for j in range(n)] for i in range(n)]
 H=[[d[i] if i==j else M[i][j]*h[j]/h[i] if M[i][j]>t else M[j][i]*h[i]/h[j] for j in range(n)] for i in range(n)]
 for i in range(n):
  for j in range(n):
   assert M[i][j]*M[j][i]==1
   if i==j:continue
   assert H[i][j]==min(F(1),min(h[i],h[j])/(max(h[i],h[j])*t))
   assert H[i][j]==H[j][i]
 if not psd(H):return False,False,0
 # PSD equal-column classes.
 G=[]
 for i in range(n):
  q=next((g for g in G if H[i][g[0]]==1),None)
  if q is None:G.append([i])
  else:q.append(i)
 G.sort(key=lambda z:max(h[i] for i in z),reverse=True)
 for g in G:
  if len(g)>1:
   assert all(d[i]==1 and H[i]==H[g[0]] for i in g)
 if len(G)>1:
  assert all(all(h[i]==h[g[0]] for i in g) for g in G)
  for a,g in enumerate(G):
   for b,gg in enumerate(G):
    if a<b:
     assert h[g[0]]/h[gg[0]]>1/t
     assert all(M[i][j]==1/t and M[j][i]==t for i in g for j in gg)
 Hbar=[[H[g[0]][gg[0]] for gg in G] for g in G]
 K=[[Hbar[i][j]*(1 if i==j else -1) for j in range(len(G))] for i in range(len(G))]
 return True,psd(K),len(G)
N0=N1=N2=0;hist={}
for _ in range(4800):
 n=rng.randrange(1,9);h=[F(rng.randrange(1,40),rng.randrange(1,7)) for _ in range(n)]
 d=[F(1) if rng.randrange(2) else F(rng.randrange(1,8),8) for _ in h];t=F(rng.randrange(3,10),10)
 a,b,g=classify(h,d,t);N0+=1;N1+=a;N2+=b
 if a:hist[g]=hist.get(g,0)+1
# Actual arbitrary heterogeneous physical priced-face candidates with full-rank clusters and deficient singletons.
routes=caps=reward=boxes=0
for _ in range(400):
 g=rng.randrange(2,9);k=rng.randrange(2,12);R=50*g*k
 sizes=[rng.choice([1,1,2,3]) for _ in range(g)]
 groups=[a for a,s in enumerate(sizes) for _ in range(s)];n=[rng.randrange(1,2*k+1) if sizes[a]==1 else rng.randrange(k,2*k+1) for a in groups]
 d=[F(min(x,k),k) for x in n];h=[F(1,R**a) for a in groups];W=[x*x for x in h];pi=[a*b for a,b in zip(n,W)]
 N=len(n);t=1-F(1,100*N*k*max(n));M=[[max(t,min(1/t,h[i]/h[j])) for j in range(N)] for i in range(N)]
 a,b,gg=classify(h,d,t);assert a and b and gg==g
 dg=[d[groups.index(i)] for i in range(g)];cg=[[F(0) if i==j else F(1,R**abs(i-j))/t for j in range(g)] for i in range(g)]
 K=[[dg[i] if i==j else -cg[i][j] for j in range(g)] for i in range(g)]
 assert psd(K);assert all(sum(cg[i])<dg[i] for i in range(g))
 # Baseline w=1, exact Hamilton-box diagonal fill on arbitrary ranks.
 if g>=3:
  cycle={tuple(sorted((i,(i+1)%g))) for i in range(g)}
  D=[dg[i]-sum(cg[i][j] for j in range(g) if i!=j and tuple(sorted((i,j))) not in cycle) for i in range(g)]
  u=[cg[i][(i+1)%g] for i in range(g)]
  assert all(u[i]>0 and u[i]+cg[i][(i-1)%g]<=D[i] for i in range(g))
  for i in range(g):
   F_lo=D[i]-cg[i][(i-1)%g]**2/u[(i-1)%g]
   F_hi=D[i]-cg[i][(i-1)%g]**2/D[(i-1)%g]
   assert u[i]<=F_lo<=F_hi<D[i]
   boxes+=1
 L=[[pi[i]*n[i]*min(n[i],k) if i==j else k*n[i]*n[j]*h[i]*h[j]*min(F(1),min(h[i],h[j])/(max(h[i],h[j])*t)) for j in range(N)] for i in range(N)]
 Nm=[[L[i][j]/M[i][j] for j in range(N)] for i in range(N)]
 gamma=[sum(n[i]*(min(n[i],k) if i==j else k)*(M[i][j]-t) for i in range(N)) for j in range(N)]
 for i in range(N):
  assert 0<gamma[i]<1;caps+=1
  for j in range(N):
   c=n[i]*(min(n[i],k) if i==j else k)
   assert Nm[i][j]<=pi[j]*c
   if M[i][j]>t:assert Nm[i][j]==pi[j]*c
   routes+=1
 assert sum(map(sum,L))==t*sum(map(sum,Nm))+sum(pi[i]*gamma[i] for i in range(N));reward+=1
# Complete single cluster with varying W, full ranks, exact clipping ratio and rank-one.
for n in range(2,50):
 t=F(99,100);h=[1+F(i,1000*n) for i in range(n)];d=[F(1)]*n
 assert classify(h,d,t)==(True,True,1)
# Exact singular comparison-matrix boundary for arbitrary g.
sing=0
for g in range(2,15):
 R=40;t=F(3,4);h=[F(1,R**i) for i in range(g)]
 C=[[F(0) if i==j else F(1,R**abs(i-j))/t for j in range(g)] for i in range(g)]
 d=[sum(row) for row in C] # physical d via common-denominator k.
 assert all(0<x<1 for x in d)
 K=[[d[i] if i==j else -C[i][j] for j in range(g)] for i in range(g)]
 assert all(sum(row)==0 for row in K) and psd(K)
 assert classify(h,d,t)==(True,True,g)
 if g>=3:
  cycle={tuple(sorted((i,(i+1)%g))) for i in range(g)}
  D=[d[i]-sum(C[i][j] for j in range(g) if i!=j and tuple(sorted((i,j))) not in cycle) for i in range(g)]
  u=[C[i][(i+1)%g] for i in range(g)]
  assert all(u[i]==D[i]-C[i][(i-1)%g]**2/u[(i-1)%g] for i in range(g))
 sing+=1
print('PASS',N0,'random clipped profiles',N1,'PSD',N2,'comparison PSD',hist)
print('PASS',reward,'actual physical exact optima',routes,'route prices',caps,'caps',boxes,'Hamilton invariant boxes',48,'single clusters',sing,'singular comparison boundaries')
