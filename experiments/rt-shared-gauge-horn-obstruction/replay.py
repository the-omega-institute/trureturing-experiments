"""Exact shared-gauge rank and scaled-Horn obstruction controls."""
from fractions import Fraction as F
from random import Random
from itertools import combinations,product
from math import prod
rng=Random(2915)

# Weighted lower-rank block argument identity: algebraic panels only,
# not sampled actual feasible/optimal M.
group_panels=0;lower_checks=0;minor_checks=0
for trial in range(600):
 g=rng.randrange(2,13);groups=[];m=0
 for a in range(g):
  z=rng.randrange(1,5);groups.append(list(range(m,m+z)));m+=z
 cls=[a for a,T in enumerate(groups)for _ in T]
 n=[rng.randrange(1,9)for i in range(m)]
 h=[F(rng.randrange(1,9),rng.randrange(1,9))for i in range(m)]
 t=F(rng.randrange(1,10),10)
 M=[[t if cls[i]>cls[j] else t+F(rng.randrange(0,10),10) for j in range(m)]for i in range(m)]
 for i in range(m):M[i][i]=1+F(rng.randrange(0,10),10)
 A=[[M[i][j]*h[i]/h[j]for j in range(m)]for i in range(m)]
 w=[F(n[i],h[i])for i in range(m)]
 abar=[[sum(w[i]*A[i][j]*w[j]for i in T for j in V)for V in groups]for T in groups]
 a=[sum(F(n[i],h[i]**2)for i in T)for T in groups]
 c=[sum(n[i]for i in T)for T in groups]
 b=[sum(w[i]for i in T)for T in groups]
 for i in range(g):
  assert abar[i][i]>t*c[i]*a[i]
  for j in range(i):assert abar[i][j]==t*c[i]*a[j];lower_checks+=1
 R=[abar[0]]+[[abar[i][j]-F(c[i],c[i-1])*abar[i-1][j]for j in range(g)]for i in range(1,g)]
 for i in range(1,g):
  assert all(R[i][j]==0 for j in range(i-1))
  assert R[i][i-1]==t*c[i]*a[i-1]-F(c[i],c[i-1])*abar[i-1][i-1]<0
  minor_checks+=1
 group_panels+=1

# Actual arbitrary-arity non-symmetrizable sharp rank2 family.
networks=0;route_checks=0;caps=0;kernel_checks=0;absent_checks=0
for q in range(1,31):
 m=3*q+1;eps=F(1,100*m);r=1-eps;D=r*r-r+1;t=r*r/D;b=1/D;a0=(1-r)**2/D
 M=[[F(1)if i==j==0 else 1/t if i==0 else t if j==0 else
     1+a0 if (i-1)//q==(j-1)//q else b if (((j-1)//q)-((i-1)//q))%3==1 else t
     for j in range(m)]for i in range(m)]
 p=[F(4)]+[F(1)]*(m-1)
 N=[[F(4)if i==j==0 else 1/t**2 if j==0 else F(1)for j in range(m)]for i in range(m)]
 L=[[F(4)if i==j==0 else 1/t if i==0 or j==0 else F(1)for j in range(m)]for i in range(m)]
 z=[1/t]+[F(1)]*(m-1);h=[F(1)]+[1/t]*(m-1)
 A=[[M[i][j]*h[i]/h[j]for j in range(m)]for i in range(m)]
 assert all(M[i][j]>=t and M[i][j]-t<=7*eps for i in range(m)for j in range(m))
 for i in range(m):
  assert sum(A[i][j]*z[j]for j in range(m))==sum(z)
  assert sum(A[j][i]*z[j]for j in range(m))==sum(z);kernel_checks+=2
  # Same-gauge saturated singleton z=e_s, absent-core condition.
  assert A[i][0]==A[0][i]==1;absent_checks+=int(i>0)
  for j in range(m):
   assert N[i][j]<=p[j]
   if M[i][j]>t:assert N[i][j]==p[j]
   assert N[i][j]==h[i]*L[i][j]/h[j]
   route_checks+=1
 assert N[0][0]-N[1][0]>0 and L[0][0]*L[1][1]-L[0][1]**2>0
 assert all(N[i]==N[1]for i in range(1,m))
 assert sum(M[i][j]*N[i][j]for i in range(m)for j in range(m))==sum(map(sum,L))
 gamma=[sum(M[i][j]-t for i in range(m))for j in range(m)]
 # Direct star anchors branch 4,1, masses25 each.
 for j in range(1,m):gamma[0]+=5*(1-t);gamma[j]+=5*(1-t)
 assert all(0<x<1 for x in gamma)
 anchor_mass=25*(m-1)
 assert sum(map(sum,L))+anchor_mass==t*(sum(map(sum,N))+anchor_mass)+sum(a*v for a,v in zip(p,gamma))
 caps+=m;networks+=1
 # Core alone nonsym constant shared h uniform rank1 true gate.
 for i in range(1,m):assert sum(M[i][j]for j in range(1,m))==m-1
 assert b/t>1 and (b/t)**3>1

# Self-contained Horn exact finite zero support controls.
zero_checks=0;horn_panels=0
for w in product(range(7),repeat=5):
 if not any(w): continue
 val=sum(w)**2-4*sum(w[i]*w[(i+1)%5]for i in range(5))
 assert val>=0;horn_panels+=1
 if val==0:
  S={i for i in range(5)if w[i]}
  assert any(S=={i,(i+1)%5}and w[i]==w[(i+1)%5]for i in range(5))or any(S=={i,(i+1)%5,(i+2)%5}and w[(i+1)%5]==w[i]+w[(i+2)%5]for i in range(5))
  zero_checks+=1
# Chord compulsory triples and positive-price support closure.
triples=[{i,(i+1)%5,(i+2)%5}for i in range(5)]
for i,j in combinations(range(5),2):
 assert any(i in T and j not in T for T in triples)
 assert any(j in T and i not in T for T in triples)
 if (j-i)%5 not in (1,4):assert sum({i,j}<=T for T in triples)==1
support_counts={}
for mask in range(1,32):
 S={i for i in range(5)if mask>>i&1}
 if len(S)==1:continue
 if all(not {i,(i+2)%5}<=S or (i+1)%5 in S for i in range(5)):
  support_counts[len(S)]=support_counts.get(len(S),0)+1
assert support_counts=={2:5,3:5,5:1}

# Exact gain orientation inequalities for arbitrary positive scaling.
gain_checks=0
for _ in range(2000):
 p=[F(rng.randrange(1,9),10)for i in range(5)]
 Cedge=[1-p[i]*p[(i+1)%5]for i in range(5)]
 Cchord=[1+p[i]*p[(i+2)%5]for i in range(5)]
 t=min(Cedge)*F(rng.randrange(1,11),10)
 A=[v/t for v in Cedge];B=[v/t for v in Cchord]
 for i in range(5):
  j=(i+1)%5
  assert B[i]>1/t>=max(A[i],A[j])
  assert 1/B[i]<A[i]/A[j]<B[i] and 1/B[i]<A[j]/A[i]<B[i]
  if A[i]==1 or A[j]==1:assert 1/B[i]<A[i]*A[j]<B[i]
  gain_checks+=1

# Actual compatible unscaled C,t and exact arbitrary positive Horn triple
# moments; also arbitrary p/A product inequality algebraic controls below.
cycle_checks=0;telescoping=0
for _ in range(500):
 p=F(rng.randrange(1,9),10);u=p*p;Ce=1-u;Cc=1+u;t=Ce*Ce/Cc;A=Ce/t
 assert Cc/t==A*A>1
 E=[F(0)]*5;C=[F(0)]*5
 for i in range(5):
  j=(i+1)%5;x=F(rng.randrange(1,20),7);y=F(rng.randrange(1,20),9)
  ed1=x*(x+y)/(p*p*A);ed2=y*(x+y)/(p*p*A);ch=x*y/(p*p*A*A)
  E[i]+=ed1;E[j]+=ed2;C[i]+=ch
 for i in range(5):assert E[i]>=A*(C[i]+C[(i-1)%5])
 assert prod(E)>=2**5*A**5*prod(C)>prod(C);cycle_checks+=1
for _ in range(1000):
 p=[F(rng.randrange(1,10),10)for _ in range(5)]
 A=[1+F(rng.randrange(1,10),10)for _ in range(5)]
 C=[F(rng.randrange(1,20),7)for _ in range(5)]
 alpha=[A[(i+1)%5]*p[(i+2)%5]/p[(i+1)%5]for i in range(5)]
 beta=[A[(i-1)%5]*p[(i-1)%5]/p[i]for i in range(5)]
 assert prod(alpha)==prod(beta)==prod(A)
 E=[alpha[i]*C[i]+beta[i]*C[(i-1)%5]for i in range(5)]
 assert prod(E)>=2**5*prod(A)*prod(C)>prod(C);telescoping+=1

# Actual partial-price Horn support3 example (zero outsiders).
p=F(1,10);t=F(49,50);n=[1,2,1,1,1];pi=[F(1),F(2),F(1),F(0),F(0)]
C=[[1+p*p if i==j or (j-i)%5 not in (1,4) else 1-p*p for j in range(5)]for i in range(5)]
M=[row[:]for row in C]
for i in range(3,5):
 for j in range(3):M[i][j]=t;M[j][i]=C[i][j]**2/t
z=[F(1),F(2),F(1),F(0),F(0)];N=[[a*b for b in z]for a in z]
for i in range(5):
 for j in range(5):
  assert M[i][j]>=t and M[i][j]*M[j][i]==C[i][j]**2
  assert N[i][j]<=n[i]*pi[j]
  if M[i][j]>t:assert N[i][j]==n[i]*pi[j]
gamma=[sum(n[i]*(M[i][j]-t)for i in range(5))for j in range(5)]
assert all(0<g<1 for g in gamma)
assert sum(M[i][j]*N[i][j]for i in range(5)for j in range(5))==sum(map(sum,N))
assert sum(map(sum,N))==t*sum(map(sum,N))+sum(x*y for x,y in zip(pi,gamma))
print('shared gauge groups',group_panels,'lower identities',lower_checks,'weighted minor entries',minor_checks)
print('actual non-gauge rank2 clones',networks,'routes',route_checks,'positive caps',caps,'kernel equations',kernel_checks,'absent equalities',absent_checks)
print('Horn grid panels',horn_panels,'zeros',zero_checks,'support closure',support_counts,'gain controls',gain_checks,'actual compatible cycle product panels',cycle_checks,'scaled telescope',telescoping)
print('actual partial-price Horn size3 max cap',max(gamma))
print('PASS')
