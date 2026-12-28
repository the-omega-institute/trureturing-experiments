#!/usr/bin/env python3
"""Exact controls for the arbitrary-sequence mixed vertex-gauge theorem."""
from fractions import Fraction as F
from itertools import permutations, combinations
from collections import Counter, defaultdict, deque
from random import Random
RNG=Random(291935)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
PERMS={n:[(p,(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))) for p in permutations(range(n))] for n in [2,3,4]}
def det(M):
 n=len(M);s=0
 for p,sgn in PERMS[n]:
  v=sgn
  for i in range(n):v*=M[i][p[i]]
  s+=v
 return s
def cof(M,i,j):
 return (-1)**(i+j)*det([[M[a][b] for b in range(4) if b!=j] for a in range(4) if a!=i])
def inv(M):
 D=det(M);assert D
 return [[F(cof(M,j,i),D) for j in range(4)] for i in range(4)]
def angular_gram(cs):
 H=[[1 if i==j else 0 for j in range(4)] for i in range(4)]
 for (i,j),c in zip(E,cs):
  k,l=tuple(v for v in range(4) if v not in (i,j))
  H[k][l]=H[l][k]=-c
 return H
def D3(a,b,c):return -1+a*a+b*b+c*c+2*a*b*c
def N(a,b,c,d,e,f):return f*(1-a*a)+b*d+c*e+a*(b*e+c*d)
def coefficients(cs,i,j):
 Dic={tuple(sorted(e)):x for e,x in zip(E,cs)}
 k,l=tuple(v for v in range(4) if v not in (i,j))
 ff=lambda u,v:Dic[tuple(sorted((u,v)))]
 return (ff(i,j),ff(i,k),ff(i,l),ff(j,k),ff(j,l),ff(k,l))
def c_mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def c_prod(xs):
 v=(F(1),F(0))
 for z in xs:v=c_mul(v,z)
 return v
def c_conj(z):return (z[0],-z[1])
def half_angle(t):return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def double_cos(z):return c_mul(z,z)[0]
cofactor_checks=0;jacobi_checks=0
for _ in range(3000):
 cs=tuple(F(RNG.randrange(-99,100),100) for _ in E);H=angular_gram(cs);dh=det(H)
 for i in range(4):
  vals=[cs[k] for k,e in enumerate(E) if i in e]
  assert cof(H,i,i)==-D3(*vals);cofactor_checks+=1
 for i,j in E:
  a,b,c,d,e,f=coefficients(cs,i,j)
  nij=N(a,b,c,d,e,f)
  assert cof(H,i,j)==nij
  assert nij==(b+a*c)*(d+a*e)+(1-a*a)*(c*e+f)
  assert cof(H,i,i)*cof(H,j,j)-nij*nij==dh*(1-a*a)
  cofactor_checks+=2;jacobi_checks+=1
# Exact trigonometric product factor and positivity panels using rational half-angle circle points.
# For full positive angles with each vertex sum <= pi, half-angle sum is in [0,pi/2].
trig_checks=0;positive_panels=0;ideal_panels=0
def verify_angles(zs,ideal=False):
 global trig_checks,positive_panels,ideal_panels
 cs=tuple(double_cos(z) for z in zs)
 for i in range(4):
  h=[zs[k] for k,e in enumerate(E) if i in e]
  S=c_prod(h)
  if S[0]<0 or S[1]<0:return False
  # cos(h-a), cos(h-b), cos(h-c) from replacing half-angle with its conjugate.
  fac=[c_prod([c_conj(h[j]) if k==j else h[k] for k in range(3)])[0] for j in range(3)]
  assert all(x>0 for x in fac)
  assert D3(*[double_cos(z) for z in h])==4*S[0]*fac[0]*fac[1]*fac[2]
  assert (D3(*[double_cos(z) for z in h])==0)==(S[0]==0)
  trig_checks+=2
 for i,j in E:
  a,b,c,d,e,f=coefficients(cs,i,j)
  assert N(a,b,c,d,e,f)>0
  trig_checks+=1
 positive_panels+=1
 if ideal:ideal_panels+=1
 return True
for _ in range(5000):
 zs=[half_angle(F(RNG.randrange(1,21),50)) for _ in E]
 verify_angles(zs)
for _ in range(1000):
 a,b=half_angle(F(RNG.randrange(1,20),100)),half_angle(F(RNG.randrange(1,20),100))
 v=c_mul(a,b);assert v[0]>0 and v[1]>0
 c=(v[1],v[0])
 assert c_prod([a,b,c])[0]==0
 assert verify_angles([a,b,c,a,b,c],True)
# Exact mixed Gram signs and normalized inverse minors for all type patterns.
def mixed(ds,cs):
 M=[[ds[i] if i==j else 0 for j in range(4)] for i in range(4)]
 for (i,j),c in zip(E,cs):M[i][j]=M[j][i]=-c
 return M
mixed_counts=Counter();minor_checks=0
for _ in range(4000):
 ds=[RNG.randrange(2) for i in range(4)]
 cs=[F(RNG.randrange(11,51),10) if ds[i]*ds[j] else F(RNG.randrange(1,51),10) for i,j in E]
 M=mixed(ds,cs);dm=det(M)
 if dm>=0:continue
 mixed_counts[ds.count(0)]+=1
 Q=inv(M)
 for i in range(4):
  assert cof(M,i,i)<0 and Q[i][i]>0
  minor_checks+=2
 for i,j in E:
  k,l=tuple(v for v in range(4) if v not in (i,j))
  dm2=M[k][k]*M[l][l]-M[k][l]**2
  assert dm2<0 and Q[i][i]*Q[j][j]-Q[i][j]**2==F(dm2,dm)>0
  minor_checks+=2
# Exact multiplicative face synchronization: recover local factor up to positive square root.
face_gauge_checks=0
for _ in range(3000):
 s=[F(RNG.randrange(1,99),RNG.randrange(1,20)) for _ in range(3)]
 products=[s[0]*s[1],s[0]*s[2],s[1]*s[2]]
 assert products[0]*products[1]/products[2]==s[0]**2
 assert products[0]*products[2]/products[1]==s[1]**2
 assert products[1]*products[2]/products[0]==s[2]**2
 face_gauge_checks+=3
# Exact signed decoration normalization via rational e^distance.
def lor(a,b):return -a[0]*b[0]+a[1]*b[1]
dec_checks=0
for _ in range(1000):
 c,y=F(RNG.randrange(1,50),RNG.randrange(1,20)),F(RNG.randrange(1,50),RNG.randrange(1,20))
 x=((y+1/y)/2,-(y-1/y)/2);vi=(c,-c);vj=(F(0),F(1))
 assert lor(x,x)==-1 and lor(vi,vi)==0 and lor(vj,vj)==1
 assert lor(vi,vj)==-c and lor(x,vi)==-c/y
 q=F(RNG.randrange(1,50),RNG.randrange(1,20))
 u,v=(q,q),(q,-q);C=2*q*q
 assert lor(u,v)==-C
 x=lambda y:((y*u[0]+v[0]/y)/(2*q),(y*u[1]+v[1]/y)/(2*q))
 assert lor(x(q),u)==-1 and lor(x(1/q),v)==-1 and q/(1/q)==C/2
 dec_checks+=9
# Literal 18-cell actual face owners and vertex corner components.
n=9
p=[list(range(n)),[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
ab=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),
    (1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[[a,3,4,b,8,9] for a,b in ab]
assert Counter(sum(rows,[]))==dict(enumerate([6,6,6,18,18,6,6,6,18,18]))
adj=defaultdict(set);edge_end={};facechecks=0
for i in range(n):
 for f in range(4):
  j=n+p[f][i]
  for v in range(4):
   if v!=f:adj[(i,v)].add((j,v));adj[(j,v)].add((i,v))
  for k,(u,v) in enumerate(E):
   if f in (u,v):continue
   assert rows[i][k]==rows[j][k];facechecks+=1
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  assert e not in edge_end or edge_end[e]==E[k]
  edge_end[e]=E[k]
components=[]
for v in range(4):
 seen={(0,v)};Q=deque(seen)
 while Q:
  w=Q.popleft()
  for u in adj[w]:
   if u not in seen:seen.add(u);Q.append(u)
 assert len(seen)==18 and all(j==v for i,j in seen)
 components.append(len(seen))
# Link deficit linear identity by exact arbitrary local angles in units of a common scalar.
deficit_checks=0
for _ in range(1000):
 alpha=[[F(RNG.randrange(1,20),100) for k in range(6)] for i in rows]
 kt=[0]*10
 for row,angles in zip(rows,alpha):
  for e,a in zip(row,angles):kt[e]+=a
 for v in range(4):
  local=sum(1-sum(a for k,a in enumerate(angles) if v in E[k]) for angles in alpha)
  globalv=18-sum(kt[e]*int(v in edge_end[e]) for e in range(10))
  assert local==globalv;deficit_checks+=1
# Exact literal mixed two-rate and normalized limit.
M=mixed([0,0,1,1],[2]*6)
assert det(M)==-84
Q=inv(M)
assert Q==[[F(2,7),-F(3,14),-F(1,7),-F(1,7)],[-F(3,14),F(2,7),-F(1,7),-F(1,7)],[-F(1,7),-F(1,7),F(5,21),-F(2,21)],[-F(1,7),-F(1,7),-F(2,21),F(5,21)]]
expected=[F(4,25),F(3,10),F(3,10),F(9,16),F(3,10),F(3,10)]
for (i,j),h in zip(E,expected):
 k,l=tuple(v for v in range(4) if v not in (i,j))
 assert Q[k][l]<0 and Q[k][l]**2/(Q[k][k]*Q[l][l])==h
ray_checks=0
for t in range(1,101):
 q=F(1,t*t);M0=mixed([q*q,q,1,1],[2]*6)
 assert det(M0)==-3*(q**3+8*q*q+8*q+28)
 s=[t*t,t,1,1];G=mixed([1]*4,[2*s[i]*s[j] for i,j in E])
 assert det(G)==t**6*det(M0)<0
 ray_checks+=1
print('PASS',cofactor_checks,'cofactor/factor checks;',jacobi_checks,'Jacobi checks;',trig_checks,'trig identities/positive checks;',positive_panels,'positive-angle panels incl',ideal_panels,'ideal panels;',minor_checks,'mixed inverse minor checks',dict(sorted(mixed_counts.items())),';',face_gauge_checks,'face gauge checks;',dec_checks,'decoration checks;',facechecks,'actual face owners;',components,'vertex corners;',deficit_checks,'target deficit identities;',ray_checks,'exact mixed ray controls')
