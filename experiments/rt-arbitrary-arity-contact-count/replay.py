#!/usr/bin/env python3
"""Constructive rational arbitrary-N binomial-plus-linear contact lower."""
from fractions import Fraction as F
from math import factorial, lcm
from itertools import combinations

def coeff(r,i,j,T):
 if i not in T or j not in T:return F(0)
 if i==j:return F(1)
 if len(T)==2:return r**(3 if i<j else -3)
 return r**(2*(T.index(j)-T.index(i)))

def linear(A,b):
 x=[list(map(F,row))+[F(y)] for row,y in zip(A,b)];n=len(x)
 for j in range(n):
  i=next(i for i in range(j,n) if x[i][j]);x[i],x[j]=x[j],x[i]
  a=x[j][j];x[j]=[v/a for v in x[j]]
  for i in range(n):
   if i!=j:
    a=x[i][j];x[i]=[u-a*v for u,v in zip(x[i],x[j])]
 return [row[-1] for row in x]

def solve_basis(r,N,V):
 if N==4:
  C=[(i,i) for i in range(4)]+list(combinations(range(4),2))
  T=list(combinations(range(4),2))+list(combinations(range(4),3))
  w=linear([[coeff(r,i,j,t) for t in T] for i,j in C],[V[i,j] for i,j in C])
  return dict(zip(T,w))
 j=N-1
 # new pair columns plus triple (1,2,j); block solve
 u=(sum(V[i,j] for i in range(j))/r**3-V[j,j])/(r+1/r-1)
 T=(1,2,j);w={(i,j):(V[i,j]-coeff(r,i,j,T)*u)/r**3 for i in range(j)};w[T]=u
 V0={(i,l):V[i,l] for i in range(j) for l in range(i,j)}
 for i in range(j):V0[i,i]-=w[i,j]+(u if i in [1,2] else 0)
 V0[1,2]-=r**2*u
 return {**solve_basis(r,j,V0),**w}

def target(n,p):return {(i,j):n[i]*p[j] for i in range(len(n)) for j in range(i,len(n))}
def verify(r,n,p,w):
 N=len(n);V=target(n,p);Nmo=[[F(0)]*N for _ in range(N)];L=[[F(0)]*N for _ in range(N)]
 assert len(w)==N*(N+1)//2 and min(w.values())>0
 for T,a in w.items():
  for i in T:
   for j in T:Nmo[i][j]+=a*coeff(r,i,j,T);L[i][j]+=a
 for i in range(N):
  for j in range(N):
   assert Nmo[i][j]<=p[j]*n[i]
   if i<=j:assert Nmo[i][j]==V[i,j]
   else:assert Nmo[i][j]<p[j]*n[i]
 return Nmo,L

# Exact positive-basis induction at r=1.
n=[1,2,3,4];p=list(map(F,[40,30,20,10]));initial={}
for N in range(4,21):
 if N>4:
  n.append(sum(n)-1);pi=p[-1]/2
  while True:
   pp=p+[pi];w=solve_basis(F(1),N,target(n,pp))
   if min(w.values())>0:break
   pi/=2
  p=pp
 else:w=solve_basis(F(1),N,target(n,p))
 verify(F(1),n,p,w)
 initial[N]=(list(n),list(p))
 assert all(n[i]<n[i+1] and p[i]>p[i+1] for i in range(N-1))
 print('basis',N,'count',len(w),'PASS',flush=True)

# Uniform height-certified actual finite rational construction for N=4..7.
# Enormous rational denominators are intentional; no enumeration of subsets.
for N in range(4,8):
 n0,p0=initial[N];d=N*(N+1)//2;B=factorial(d)*2**(4*d)
 H=lcm(*(x.denominator for x in p0))
 vmax=H*H*(max(n0)+1)*(max(p0)+1)
 vmax=(vmax.numerator+vmax.denominator-1)//vmax.denominator
 s=F(1,2*d*B*vmax+2)
 exps=[(i+1)+(N+1)*(j+1) for i in range(N) for j in range(i,N)]
 assert len(set(exps))==d and not set(exps)&({i+1 for i in range(N)}|{(N+1)*(j+1) for j in range(N)})
 while True:
  n=[F(n0[i])+s**(i+1) for i in range(N)]
  p=[p0[j]+s**((N+1)*(j+1)) for j in range(N)]
  w=solve_basis(F(1),N,target(n,p))
  if min(w.values())>0 and all(p[i]/n[i]>p[i+1]/n[i+1] for i in range(N-1)):break
  s/=2
 assert s<F(1,2*d*B*vmax+1)
 qn=lcm(*(v.denominator for v in n));qp=lcm(*(v.denominator for v in p))
 n=[int(v*qn) for v in n];p=[int(v*qp) for v in p];V=target(n,p)
 cap_bound=7*sum(n)+4*sum(p[0]+p[j] for j in range(1,N))
 eps=F(1,max(101,2*d*B*max(V.values())+2,2*cap_bound+1))
 while True:
  r=1-eps;w=solve_basis(r,N,V)
  if min(w.values())>0:break
  eps/=2
 assert eps<F(1,2*d*B*max(V.values())+1) and eps<F(1,2*cap_bound)
 Nmo,L=verify(r,n,p,w)
 D0=r*r-r+1;a=(1-r)**2/D0;t=r**4/D0;U=1/(r*r*D0)
 M=[[1+a if i==j else U if i<j else t for j in range(N)] for i in range(N)]
 gamma=[sum(n[i]*(M[i][j]-t) for i in range(N)) for j in range(N)]
 # Anchor star rows, each one contact. Choose product amplitude squared P.
 for j in range(1,N):
  spend=(1-t)*(p[0]+p[j]);gamma[0]+=spend;gamma[j]+=spend
 assert all(0<g<1 for g in gamma)
 la=sum((p[0]+p[j])**2 for j in range(1,N))
 assert sum(map(sum,L))+la==t*(sum(map(sum,Nmo))+la)+sum(p[i]*gamma[i] for i in range(N))
 print('explicit rational height-certified instance',N,'target min',d,'total min',d+N-1,'PASS',flush=True)

# Full N-moment rank supplement, exact rational elimination independent of height search.
from itertools import combinations
for n in range(3,10):
 cols=[]
 r=F(99,100)
 for k in (2,3):
  for S in combinations(range(n),k):
   col=[F(0)]*(n*n)
   for i in S: col[i*n+i]=F(1)
   for i,j in combinations(S,2):
    e=3 if k==2 else (4 if (i,j)==(S[0],S[-1]) else 2)
    col[i*n+j]=r**e;col[j*n+i]=r**(-e)
   cols.append(col)
 pivots={}
 for c in cols:
  for j in range(len(c)):
   if not c[j]:continue
   if j not in pivots:
    z=c[j];pivots[j]=[v/z for v in c];break
   z=c[j];c=[v-z*w for v,w in zip(c,pivots[j])]
 assert len(pivots)==({3:4,4:10}[n] if n<5 else n*n-n)
 print('exact full moment rank',n,len(pivots),'PASS',flush=True)
