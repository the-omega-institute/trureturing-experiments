"""Exact mixed-diagonal saturated gain-clique and locked-block physical controls."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
rng=Random(2911)

def residual(M,x,y):
 return sum(M[i][j]*y[i]**2*x[j]**2 for i in range(len(x)) for j in range(len(x)))-sum(a*b for a,b in zip(x,y))**2

def subset(M,I):
 return [[M[i][j] for j in I]for i in I]

# Exact gain-clique criterion on arbitrary reciprocal satellite edges:
# pair core unsaturated and tight at x=y=(1,1), all satellites saturated.
clique_panels=0;subset_checks=0;factor_checks=0;tight_checks=0
for trial in range(200):
 s=rng.randrange(1,8);m=s+2;a=F(1,5)
 M=[[F(1)]*m for _ in range(m)]
 M[0][0]=M[1][1]=1+a;M[0][1]=M[1][0]=1-a
 roots=[F(1),F(1)]+[F(rng.randrange(1,6),rng.randrange(1,6)) for _ in range(s)]
 h=[u*u for u in roots];eligible=set()
 for i in range(2,m):
  M[i][0]=h[0]/h[i];M[0][i]=1/M[i][0]
  ok=rng.randrange(4)>0
  M[i][1]=h[1]/h[i]*(1 if ok else 2);M[1][i]=1/M[i][1]
  if ok:eligible.add(i)
 edges=set()
 for i,j in combinations(range(2,m),2):
  ok=rng.randrange(3)>0
  M[i][j]=h[j]/h[i]*(1 if ok else 2);M[j][i]=1/M[i][j]
  if ok:edges.add((i,j))
 for mask in range(1<<s):
  T=[i for i in range(2,m) if mask>>(i-2)&1]
  predicted=set(T)<=eligible and all(e in edges for e in combinations(T,2))
  x=[F(1),F(1)]+[F(0)]*s;y=x.copy()
  for i in T:
   zroot=F(rng.randrange(1,10),rng.randrange(1,10))
   x[i]=zroot/roots[i];y[i]=zroot*roots[i]
  q=residual(M,x,y);assert q>=0 and (q==0)==predicted
  subset_checks+=1;tight_checks+=int(predicted)
 # Gate decomposition for arbitrary positive rational amplitudes: sat cross
 # reciprocal terms have square-root gains, check Q difference directly.
 for _ in range(10):
  x=[F(rng.randrange(0,9),rng.randrange(1,7))for _ in range(m)]
  y=[F(rng.randrange(0,9),rng.randrange(1,7))for _ in range(m)]
  q=residual(M,x,y);q0=residual(subset(M,[0,1]),x[:2],y[:2])
  z=[x[i]*y[i]for i in range(m)]
  rhs=q0+sum(M[i][j]*y[i]**2*x[j]**2+M[j][i]*y[j]**2*x[i]**2-2*z[i]*z[j] for i,j in combinations(range(m),2) if j>=2)
  assert q==rhs>=0;factor_checks+=1
 clique_panels+=1

# Sharp clipped log cocycle: exact rational grid, independent of real log.
def clip(x):return max(F(-1),min(F(1),x))
cocycle_checks=0
for b0 in range(-10,11):
 for a0 in range(b0+5,16):
  a,b=F(a0,4),F(b0,4)
  for x0 in range(-20,25):
   x=F(x0,4)
   assert (clip(a-x)-clip(b-x)==1)==(x in (a,b))
   cocycle_checks+=1

# Actual full physical networks with mixed diagonal groups and either final
# deficient saturated singleton, or external unsaturated binary core.
actual=0;route_checks=0;cap_checks=0;gram_checks=0;hamilton_checks=0
mean_checks=0;lift_checks=0;split_checks=0
for g in range(3,13):
 for external in (False,True):
  k=A=2;groups=[[3*a+i for i in range(3)]for a in range(g-1)]
  m=3*(g-1)+(2 if external else 1);groups.append(list(range(3*(g-1),m)))
  cls=[a for a,T in enumerate(groups) for _ in T]
  n=[2]*m
  if not external:n[-1]=1
  rootW=[10**(g-1-a)for a in cls];W=[v*v for v in rootW]
  P=[n[i]*W[i]for i in range(m)]
  edges=[(0,j)for j in range(1,m)]
  budget=1+k*sum(n)+k*A*sum(P[i]+P[j]for i,j in edges)
  eps=F(1,100*budget);t=1-eps;delta=eps/2
  assert t>=F(99,100)
  M=[[F(1)]*m for _ in range(m)]
  for i,j in combinations(range(m),2):
   if cls[i]<cls[j]:M[i][j]=1/t;M[j][i]=t
  for T in groups[:-1]:
   i,j=T[1:]
   M[i][i]=M[j][j]=1+delta;M[i][j]=M[j][i]=1-delta
  if external:
   i,j=groups[-1];M[i][i]=M[j][j]=1+delta;M[i][j]=M[j][i]=1-delta
  d=[F(1)]*g
  if not external:d[-1]=F(1,2)
  G=[[d[i] if i==j else F(1,10**abs(i-j))/t for j in range(g)]for i in range(g)]
  for a in range(g):
   spare=d[a]-sum(G[a][b]for b in range(g) if b!=a)
   assert spare>0
   # exact baseline pair + singleton factor reconstruction
   assert spare+sum(G[a][b]for b in range(g) if b!=a)==d[a]
  L=[[k*n[i]*n[j]*rootW[i]*rootW[j]*G[cls[i]][cls[j]]for j in range(m)]for i in range(m)]
  Nm=[[L[i][j]*(1 if cls[i]==cls[j] else t if cls[i]<cls[j] else 1/t) for j in range(m)]for i in range(m)]
  gamma=[F(0)]*m
  for i in range(m):
   for j in range(m):
    cij=n[i]*(min(n[i],k) if i==j else k)
    assert M[i][j]>=t and Nm[i][j]<=P[j]*cij
    if M[i][j]>t:assert Nm[i][j]==P[j]*cij
    gamma[j]+=(M[i][j]-t)*cij;route_checks+=1
    if cls[i]==cls[j]:assert L[i][j]==k*n[i]*n[j]*rootW[i]*rootW[j]*d[cls[i]]
    elif cls[i]<cls[j]:assert M[j][i]==t and M[i][j]*Nm[i][j]==Nm[j][i]*t
    gram_checks+=1
  # Exact canonical block energies and cross identities.
  for T in groups:
   # In canonical h=1, z_i=b_i; common sqrt(k) cancels.
   assert sum((M[i][j]-1)*n[i]*rootW[i]*n[j]*rootW[j]for i in T for j in T)==0
  assert sum(M[i][j]*Nm[i][j] for i in range(m)for j in range(m))==sum(map(sum,L))
  # Exact canonical reduced row: mixed blocks collapse; external core
  # labels stay separate.  The lift is checked for arbitrary amplitudes.
  regular=groups[:-1]+([[i] for i in groups[-1]] if external else [groups[-1]])
  nr=[sum(n[i]for i in T)for T in regular]
  pr=[sum(P[i]for i in T)for T in regular]
  alpha={i:F(n[i],nr[a])for a,T in enumerate(regular)for i in T}
  qcls={i:a for a,T in enumerate(regular)for i in T}
  mm=len(regular)
  R=[[sum(alpha[i]*alpha[j]*M[i][j]for i in T for j in V)for V in regular]for T in regular]
  for a,T in enumerate(regular):
   if a<g-1 or not external:
    assert R[a][a]==1
    for i in T:
     assert sum(alpha[j]*M[i][j]for j in T)==1
     assert sum(alpha[j]*M[j][i]for j in T)==1
     mean_checks+=2
   for b,V in enumerate(regular):
    if a==b or (external and a>=g-1 and b>=g-1):continue
    expected=1/t if a<b else t
    assert R[a][b]==expected
    assert all(sum(alpha[j]*M[i][j]for j in V)==expected for i in T)
    assert all(sum(alpha[i]*M[i][j]for i in T)==expected for j in V)
    mean_checks+=len(T)+len(V)
  Nr=[[sum(Nm[i][j]for i in T for j in V)for V in regular]for T in regular]
  for a,T in enumerate(regular):
   for b,V in enumerate(regular):
    cap=nr[a]*(min(nr[a],k)if a==b else k)*pr[b]
    assert Nr[a][b]<=cap
    if R[a][b]>t:assert Nr[a][b]==cap
    for i in T:
     for j in V:
      assert Nm[i][j]==alpha[i]*alpha[j]*Nr[a][b]
      split_checks+=1
  for _ in range(20):
   x=[F(rng.randrange(0,9),rng.randrange(1,6))for a in regular]
   y=[F(rng.randrange(0,9),rng.randrange(1,6))for a in regular]
   X=[alpha[i]*x[qcls[i]]**2 for i in range(m)]
   Y=[alpha[i]*y[qcls[i]]**2 for i in range(m)]
   Z=[alpha[i]*x[qcls[i]]*y[qcls[i]] for i in range(m)]
   assert sum(M[i][j]*Y[i]*X[j]for i in range(m)for j in range(m))-sum(Z)**2==residual(R,x,y)
   lift_checks+=1
  # Hamilton box from exact feasible baseline.
  cyc=[(a,(a+1)%g)for a in range(g)];C={tuple(sorted(e))for e in cyc}
  D=[d[a]-sum(G[a][b]for b in range(g) if a!=b and tuple(sorted((a,b))) not in C)for a in range(g)]
  u=[G[a][(a+1)%g]for a in range(g)]
  for a in range(g):
   b=(a-1)%g
   assert u[a]+G[b][a]**2/u[b]<=D[a]
   assert u[a]<=D[a]-G[b][a]**2/u[b]<=D[a]-G[b][a]**2/D[b]<=D[a]
   hamilton_checks+=1
  for i,j in edges:
   spend=eps*k*A*(P[i]+P[j]);gamma[i]+=spend;gamma[j]+=spend
  assert all(0<x<1 for x in gamma);cap_checks+=m
  la=k*A*sum((P[i]+P[j])**2 for i,j in edges)
  assert sum(map(sum,L))+la==t*(sum(map(sum,Nm))+la)+sum(P[i]*gamma[i]for i in range(m))
  actual+=1
print('gain clique panels',clique_panels,'subsets',subset_checks,'true attachments',tight_checks,'gate decompositions',factor_checks)
print('exact clipped cocycle controls',cocycle_checks)
print('actual mixed networks',actual,'route checks',route_checks,'gram',gram_checks,'positive caps',cap_checks,'Hamilton boxes',hamilton_checks)
# Exact attachment eligibility on external core h levels and price positions.
interval_checks=0
t=F(9,10)
for trial in range(4000):
 p=[rng.randrange(-8,9)for _ in range(rng.randrange(1,8))]
 h=[t**rng.randrange(-2,3)for _ in p]
 for a in range(-10,11):
  if any(abs(a-v)<=1 for v in p):continue
  direct=len({v/(t if w>a else 1/t)for v,w in zip(h,p)})==1
  levels=sorted(set(h))
  if len(levels)==1:criterion=a<min(p) or a>max(p)
  elif len(levels)==2:
   criterion=levels[1]/levels[0]==1/t**2 and all((v==levels[0])==(w>a)for v,w in zip(h,p))
  else:criterion=False
  assert direct==criterion;interval_checks+=1
print('pointwise means',mean_checks,'arbitrary exact lift identities',lift_checks,'moment splits',split_checks,'attachment intervals',interval_checks)
print('PASS')
