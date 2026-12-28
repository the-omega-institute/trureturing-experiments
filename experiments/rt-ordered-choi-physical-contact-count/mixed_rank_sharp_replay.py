"""Exact rational mixed-rank sharp ordered-Choi construction.
Basis solver adapted from the prior arbitrary-arity #1474 replay.
"""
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


def target(n,p,k):
 return {(i,j):n[i]*p[j]*(min(n[i],k) if i==j else k)
         for i in range(len(n)) for j in range(i,len(n))}

def verify(r,n,p,k,w,strict=True):
 N=len(n);V=target(n,p,k);Nm=[[F(0)]*N for _ in n];L=[[F(0)]*N for _ in n]
 assert len(w)==N*(N+1)//2 and min(w.values())>0
 for T,a in w.items():
  for i in T:
   for j in T:Nm[i][j]+=a*coeff(r,i,j,T);L[i][j]+=a
 for i in range(N):
  for j in range(N):
   cap=n[i]*p[j]*(min(n[i],k) if i==j else k)
   assert Nm[i][j]<=cap
   if i<=j:assert Nm[i][j]==V[i,j]
   elif strict:assert Nm[i][j]<cap
 return Nm,L

# Original positive-basis induction and first-deficiency continuity.
n=[F(1),F(2),F(3),F(4)];p=list(map(F,[40,30,20,10]));initial={}
for N in range(4,8):
 if N>4:
  n.append(sum(n)-1);pi=p[-1]/2
  while True:
   pp=p+[pi];w=solve_basis(F(1),N,target(n,pp,F(1)))
   if min(w.values())>0:break
   pi/=2
  p=pp
 delta=F(1,2)
 while True:
  k=1+delta;w=solve_basis(F(1),N,target(n,p,k))
  if min(w.values())>0:break
  delta/=2
 assert n[0]<k<n[1]
 verify(F(1),n,p,k,w)
 initial[N]=(list(n),list(p),k)
 print('mixed positive basis',N,'k0',k,'PASS',flush=True)

for N,(n0,p0,k0) in initial.items():
 d=N*(N+1)//2;B=factorial(d)*2**(4*d)
 H=lcm(*(x.denominator for x in n0+p0+[k0]))
 vmax=H**3*max(k0,max(n0)+1)*(max(n0)+1)*(max(p0)+1)
 vmax=(vmax.numerator+vmax.denominator-1)//vmax.denominator
 s=F(1,2*d*B*vmax+2)
 b1=N+1
 exps=[b1+2]+[(i+1)+(N+1)*(j+1) for j in range(1,N) for i in range(j+1)]
 assert len(set(exps))==d and all(e>b1+2 for e in exps[1:])
 assert not set(exps)&({i+1 for i in range(N)}|{(N+1)*(j+1) for j in range(N)})
 while True:
  n=[n0[i]+s**(i+1) for i in range(N)]
  p=[p0[j]+s**((N+1)*(j+1)) for j in range(N)]
  w=solve_basis(F(1),N,target(n,p,k0))
  if n[0]<k0<n[1] and min(w.values())>0 and all(p[i]/n[i]>p[i+1]/n[i+1] for i in range(N-1)):break
  s/=2
 assert s<F(1,2*d*B*vmax+1)
 qn=lcm(*(v.denominator for v in n+[k0]));qp=lcm(*(v.denominator for v in p))
 n=[int(v*qn) for v in n];p=[int(v*qp) for v in p];k=int(k0*qn)
 assert n[0]<k<n[1]
 V=target(n,p,k);A=k
 cap_bound=7*k*sum(n)+4*k*A*sum(p[0]+p[j] for j in range(1,N))
 eps=F(1,max(101,2*d*B*max(V.values())+2,2*cap_bound+1))
 while True:
  r=1-eps;w=solve_basis(r,N,V)
  if min(w.values())>0 and all(F(p[i],n[i])/F(p[i+1],n[i+1])>=r**-6 for i in range(N-1)):break
  eps/=2
 assert eps<F(1,2*d*B*max(V.values())+1) and eps<F(1,2*cap_bound)
 Nm,L=verify(r,n,p,k,w)
 D0=r*r-r+1;a=(1-r)**2/D0;t=r**4/D0;U=1/(r*r*D0)
 M=[[1+a if i==j else U if i<j else t for j in range(N)]for i in range(N)]
 gamma=[sum(n[i]*(min(n[i],k) if i==j else k)*(M[i][j]-t) for i in range(N))for j in range(N)]
 for j in range(1,N):
  spend=(1-t)*k*A*(p[0]+p[j]);gamma[0]+=spend;gamma[j]+=spend
 assert all(0<g<1 for g in gamma)
 la=k*A*sum((p[0]+p[j])**2 for j in range(1,N))
 assert sum(map(sum,L))+la==t*(sum(map(sum,Nm))+la)+sum(p[i]*gamma[i] for i in range(N))
 print('mixed height-certified actual instance',N,'deficient labels',sum(v<k for v in n),'target min',d,'total min',d+N-1,'PASS',flush=True)
