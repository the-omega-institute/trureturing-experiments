"""Exact general mixed-rank one-contact and single-lock examples."""
from fractions import Fraction as F
from math import isqrt
from random import Random
from itertools import combinations
rng=Random(2905)

def sq(x):
 x=F(x);a=isqrt(x.numerator);b=isqrt(x.denominator)
 assert a*a==x.numerator and b*b==x.denominator,(x,a,b)
 return F(a,b)

def rank1(z,h):
 return [[z[i]*z[j]*h[i]/h[j]for j in range(len(z))]for i in range(len(z))],[[z[i]*z[j]for j in range(len(z))]for i in range(len(z))]

def criterion(M,n,k,p,t):
 m=len(n);d=[F(min(v,k),k)for v in n];W=[p[i]/n[i]for i in range(m)]
 arcs={(i,j)for i in range(m)for j in range(m)if i!=j and M[i][j]>t}
 out=[any(a==i for a,b in arcs)for i in range(m)]
 inc=[any(b==i for a,b in arcs)for i in range(m)]
 if any(d[i]<1 and out[i] and inc[i]for i in range(m)):return 'orientation',None
 T=[i for i in range(m)if d[i]<1 and not out[i] and not inc[i]]
 fixed=[i for i in range(m)if i not in T]
 A=sum(n[i]*(d[i]if d[i]<1 and inc[i] else 1)for i in fixed)
 D=sum(p[i]*(d[i]if d[i]<1 and out[i] else 1)for i in fixed)
 if fixed:R=F(A,D)
 else:
  lo=max(d[i]/W[i]for i in T);hi=min(1/(d[i]*W[i])for i in T)
  if lo>hi:return 'interval',None
  R=lo
 if any(not d[i]<=W[i]*R<=1/d[i]for i in T):return 'interval',None
 z=[sq(n[i]*min(n[i],k)*p[i])for i in range(m)]
 E=sum((M[i][j]-t)*n[i]*(min(n[i],k)if i==j else k)*p[j]for i in range(m)for j in range(m))
 total=k*A*D if not T else (sq(k*A*D)+sum(z[i]for i in T))**2
 energy=t*total+E-sum(z)**2
 assert energy>=0
 # h^2 ratios, exact squared bound/equality checks; no logs.
 H=[R if i in T else F(1,W[i])*(1/d[i]if d[i]<1 and out[i] else d[i]if d[i]<1 and inc[i]else 1)for i in range(m)]
 for i in range(m):
  for j in range(m):
   if i==j:continue
   ratio=d[i]*d[j]*H[i]*W[i]/(H[j]*W[j])
   assert ratio<=1
   if (i,j)in arcs:assert ratio==1
 if energy==0:
  for i in range(m):
   if d[i]<1 and out[i]:assert W[i]*R>1/d[i]
   elif d[i]<1 and inc[i]:assert W[i]*R<d[i]
   elif d[i]<1:assert d[i]<=W[i]*R<=1/d[i]
  for i,j in arcs:
   if d[i]<1 and d[j]<1:assert W[i]/W[j]>1/(d[i]*d[j])
 return ('tight' if energy==0 else 'scalar'),energy

# Independent exact ratio constraints versus orientation criterion, using
# multiplicative Bellman-Ford with positive rational bounds G_i<=c G_j.
graph_checks=0;infeasible=0;feasible=0;scalar_controls=0
for trial in range(3000):
 m=rng.randrange(1,9);d=[rng.choice([F(1),F(1,2),F(1,3),F(2,3),F(3,4)])for _ in range(m)]
 arcs={(i,j)for i in range(m)for j in range(m)if i!=j and rng.randrange(4)==0}
 bad=any(d[i]<1 and any(a==i for a,b in arcs)and any(b==i for a,b in arcs)for i in range(m))
 edges=[(j,i,1/(d[i]*d[j]))for i in range(m)for j in range(m)if i!=j]
 edges += [(i,j,d[i]*d[j])for i,j in arcs]
 G=[F(1)]*m
 for step in range(m):
  changed=False
  for u,v,c in edges:
   if G[v]>G[u]*c:G[v]=G[u]*c;changed=True
  if not changed:break
 assert changed==bad
 graph_checks+=1;infeasible+=int(bad);feasible+=int(not bad)
 if not bad:
  x=[F(1)if d[i]==1 else 1/d[i]if any(a==i for a,b in arcs)else d[i]if any(b==i for a,b in arcs)else F(1)for i in range(m)]
  for i in range(m):
   for j in range(m):
    if i!=j:
     assert d[i]*d[j]*x[i]/x[j]<=1
     if (i,j)in arcs:assert d[i]*d[j]*x[i]/x[j]==1
     scalar_controls+=1

# Exact physical anchor paths with small integer branch factors.
def factors(x):
 out=[];x=int(x);p=2
 while p*p<=x:
  while x%p==0:out.append(p);x//=p
  p+=1
 if x>1:out.append(x)
 return out

def anchor_paths(p,k,t,gamma):
 prices=list(p);caps=list(gamma);mass=F(0);edges=0;maxedge=F(0)
 for target in range(1,len(p)):
  ratio=p[target]/p[0]
  steps=[(a,1)for a in factors(ratio.numerator)]+[(1,a)for a in factors(ratio.denominator)]
  if not steps:steps=[(1,1)]
  prev=0
  for j,(a,b)in enumerate(steps):
   pp=prices[prev]*F(a,b)
   if j==len(steps)-1:
    nxt=target;assert pp==p[target]
   else:
    nxt=len(prices);prices.append(pp);caps.append(F(0))
   nu,nv=k*b,k*a
   assert prices[prev]/nu==prices[nxt]/nv
   spend=(1-t)*k*(nu+nv)
   caps[prev]+=spend;caps[nxt]+=spend
   mass+=k*(nu+nv)*(prices[prev]+prices[nxt])
   maxedge=max(maxedge,spend);edges+=1;prev=nxt
 assert all(0<c<1 for c in caps)
 return prices,caps,mass,edges,maxedge

def check_network(name,M,n,k,p,t,N,L,expected):
 m=len(n);gamma=[F(0)]*m
 for i in range(m):
  for j in range(m):
   C=n[i]*(min(n[i],k)if i==j else k)
   assert M[i][j]>=t and N[i][j]<=C*p[j]
   if M[i][j]>t:assert N[i][j]==C*p[j]
   gamma[j]+=(M[i][j]-t)*C
   if i==j:assert N[i][i]==L[i][i]
 assert sum(M[i][j]*N[i][j]for i in range(m)for j in range(m))==sum(map(sum,L))
 if name=='coupled single lock':assert max(gamma)<F(1,50)
 pp,cc,mass,edges,me=anchor_paths(p,k,t,gamma)
 assert sum(map(sum,L))+mass==t*(sum(map(sum,N))+mass)+sum(a*b for a,b in zip(pp,cc))
 status,res=criterion(M,n,k,p,t)
 assert status==expected,(name,status,res)
 print(name,'one-contact',status,'anchor edges',edges,'max cap',max(cc),'PASS',flush=True)
 return edges,len(cc)

t=F(999,1000);examples=0;anchor_edges=0;physical_caps=0
# Coupled one-lock ternary. Scale prices by2 so z rational; ratios unchanged.
s=F(1000,1001);k=2;n=[2,2,1];p=[F(4),4*s*s,t*t]
z=[F(4),4*s,t];h=[F(1),1/s,1/t]
ai=(1-s)*z[2]/z[1];aj=(1-s)*z[1]/z[2]
M=[[F(1),1/s,1/t],[s,1+ai,s*s/t],[t,t,1+aj]]
assert M[0][1]*M[1][0]==M[0][2]*M[2][0]==1
assert ai*aj==(1-s)**2 and ai*z[1]**2==aj*z[2]**2>0
N,L=rank1(z,h)
assert L[0][1]**2==L[0][0]*L[1][1] and L[0][2]**2==L[0][0]*L[2][2]
# H_sj=sqrt(dj) because external diag deficient, not duplicate H column.
u,v=check_network('coupled single lock',M,n,k,p,t,N,L,'tight');examples+=1;anchor_edges+=u;physical_caps+=v

# A: zero saturated, both deficient pure opposite roles.
q=F(1001,1000);k=2;n=[1,1];p=[F(1),1/(4*q*q)];z=[F(1),1/(2*q)];h=[F(1),q];c=t*q
a=(1-c)*z[1]/z[0];b=(1-c)*z[0]/z[1]
M=[[1+a,t*q*q],[t,1+b]]
assert a>0 and b>0 and a*b==(1-c)**2
N,L=rank1(z,h);u,v=check_network('zero sat pure roles',M,n,k,p,t,N,L,'tight');examples+=1;anchor_edges+=u;physical_caps+=v

# B and C: zero saturated symmetric weighted Laplacian kernels.
for name,k,n,p,off in [('all deficient isolated',4,[1,1,1],list(map(F,[1,4,9])),t),('fixed and isolated',2,[2,2,1],list(map(F,[16,16,9])),(1+t)/2)]:
 z=[sq(n[i]*min(n[i],k)*p[i])for i in range(3)]
 M=[[F(1)if i==j else off if {i,j}=={0,1} else t for j in range(3)]for i in range(3)]
 for i in range(3):
  a=sum((1-M[i][j])*z[j]for j in range(3)if i!=j)/z[i]
  assert a>0;M[i][i]=1+a
  assert sum((M[i][j]-1)*z[j]for j in range(3))==0
 N,L=rank1(z,[F(1)]*3)
 u,v=check_network(name,M,n,k,p,t,N,L,'tight');examples+=1;anchor_edges+=u;physical_caps+=v

# D/E: actual saturated comparison cone, one-contact obstructions distinct.
for name,W,expected in [('orientation fails',[10000,100,1],'orientation'),('scalar fails',[100,1],'scalar')]:
 m=len(W);k=2;n=[1]*m;p=list(map(F,W));root=list(map(lambda x:sq(F(x)),W))
 M=[[F(1)if i==j else 1/t if i<j else t for j in range(m)]for i in range(m)]
 G=[[F(1,2)if i==j else min(root[i],root[j])/max(root[i],root[j])/t for j in range(m)]for i in range(m)]
 for i in range(m):assert G[i][i]>sum(G[i][j]for j in range(m)if j!=i)
 L=[[k*root[i]*root[j]*G[i][j]for j in range(m)]for i in range(m)]
 N=[[L[i][j]/M[i][j]for j in range(m)]for i in range(m)]
 u,v=check_network(name,M,n,k,p,t,N,L,expected);examples+=1;anchor_edges+=u;physical_caps+=v
print('orientation graphs',graph_checks,'infeasible',infeasible,'feasible',feasible,'exact endpoint controls',scalar_controls)
print('actual physical examples',examples,'factorized anchors',anchor_edges,'positive caps',physical_caps)
print('PASS')
