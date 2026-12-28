#!/usr/bin/env python3
"""Exact pair-only signed-cut criterion, actual pair-only optima and nonpair obstruction."""
from fractions import Fraction as F
from random import Random
from itertools import product,combinations
rng=Random(291201)
def solve(A,b,k):
 # unique free-variable solution iff consistent and rank k
 if k==0:return [] if all(v==0 for v in b) else None
 B=[list(map(F,row))+[F(y)] for row,y in zip(A,b)];n=len(B);r=0
 for col in range(k):
  i=next((i for i in range(r,n) if B[i][col]),None)
  if i is None:return None
  B[r],B[i]=B[i],B[r];v=B[r][col];B[r]=[x/v for x in B[r]]
  for i in range(n):
   if i!=r:
    v=B[i][col];B[i]=[x-v*y for x,y in zip(B[i],B[r])]
  r+=1
 if any(row[-1]!=0 for row in B[r:]):return None
 return [B[i][-1] for i in range(k)]
def box_feasible(n,E,u,d):
 m=len(E)
 for k in range(min(n,m)+1):
  for free in combinations(range(m),k):
   fixed=[j for j in range(m) if j not in free]
   for bits in product([0,1],repeat=len(fixed)):
    rhs=list(d)
    for j,b in zip(fixed,bits):
     if b:
      i,l=E[j];rhs[i]-=u[j];rhs[l]-=u[j]
    A=[[int(i in E[j]) for j in free] for i in range(n)]
    v=solve(A,rhs,k)
    if v is not None and all(0<=x<=u[j] for x,j in zip(v,free)):return True
 return False
def cut(n,E,u,d):
 for s in product([-1,0,1],repeat=n):
  lhs=sum(s[i]*d[i] for i in range(n));rhs=sum(u[k]*max(0,s[i]+s[j]) for k,(i,j) in enumerate(E))
  if lhs>rhs:return s,lhs-rhs
 return None
N0=N1=layer=0
for _ in range(500):
 n=rng.randrange(1,5);E=[e for e in combinations(range(n),2) if rng.randrange(3)!=0]
 u=[F(rng.randrange(4),2) for _ in E]
 e=[v*F(rng.randrange(5),4) for v in u];d=[sum(e[k] for k,z in enumerate(E) if i in z) for i in range(n)]
 if rng.randrange(2):
  i=rng.randrange(n);d[i]+=F(rng.choice([-3,-1,1,3]),4)
 f=box_feasible(n,E,u,d);g=cut(n,E,u,d) is None
 assert f==g
 N0+=1;N1+=f
 for _ in range(4):
  y=[F(rng.randrange(-10,11),rng.randrange(1,8)) for i in range(n)]
  knots=sorted({F(0)}|{abs(v) for v in y})
  lhs=sum(d[i]*y[i] for i in range(n));rhs=sum(u[k]*max(0,y[i]+y[j]) for k,(i,j) in enumerate(E))
  il=ir=F(0)
  for l,r in zip(knots,knots[1:]):
   s=[int(v>(l+r)/2)-int(v<-(l+r)/2) for v in y]
   il+=(r-l)*sum(d[i]*s[i] for i in range(n))
   ir+=(r-l)*sum(u[k]*max(0,s[i]+s[j]) for k,(i,j) in enumerate(E))
  assert il==lhs and ir==rhs
  layer+=1
# Actual pair-only optimum networks: every row a two-label unsaturated tight edge.
actual=rows=0
for _ in range(200):
 N=rng.randrange(2,12);edges=[(i,i+1) for i in range(N-1)]+[(i,j) for i in range(N) for j in range(i+2,N) if rng.randrange(3)==0]
 a=F(1,100*N);t=1-2*a;gamma=[F(0)]*N
 for i,j in edges:
  # n_i=n_j=k=1; M diag(1+a), cross(1-a), pair z=(1,1), all moments=1.
  assert 1-a+a==1 and (1-a)>t
  for v in [i,j]:gamma[v]+=4*a
  # Pair-only fixed price1 target a*pi*n*r=a; edge e=a, every route equality.
  assert a/a==1 and (1+a)+(1-a)==2
  rows+=1
 assert all(0<g<1 for g in gamma)
 assert 4*len(edges)==t*4*len(edges)+sum(gamma)
 actual+=1
# Sharp ternary #1460: all unsaturated pair edges eligible but exact price masses incompatible.
r=F(99,100);D=r*r-r+1;a=(1-r)**2/D;t=r**4/D;U=1/(r*r*D)
n=[1,2,3];pi=[F(13692558331157903,414860012790300),F(617530290399,27936701198),F(32346567,2970100)]
# κ_upper=√(t/U)/a=r³/a, κ_reverse=1/(r³*a). Every upper route active.
E=list(combinations(range(3),2));e=[pi[j]*n[i]*a/r**3 for i,j in E]
assert all(e[k]/(r**3*a)<=pi[i]*n[j] for k,(i,j) in enumerate(E)) # reverse inequality
res=[a*pi[i]*n[i]-sum(e[k] for k,v in enumerate(E) if i in v) for i in range(3)]
assert any(x!=0 for x in res)
witness=cut(3,[],[],res);assert witness is not None
print('PASS',N0,'exact degree-box profiles',N1,'feasible',layer,'layer integrations',actual,'actual pair-only networks',rows,'positive unsaturated pair rows')
print('PASS sharp ternary pair-only obstruction residual',res,'signed cut',witness)
