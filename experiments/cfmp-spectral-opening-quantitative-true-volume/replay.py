from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict
from random import Random
from math import isqrt
from pathlib import Path
import sympy as S

rng=Random(20270103)
ed=list(combinations(range(4),2)); ei={e:i for i,e in enumerate(ed)}
class D:
 def __init__(self,n):self.p=list(range(n))
 def f(self,x):
  while self.p[x]!=x:self.p[x]=self.p[self.p[x]];x=self.p[x]
  return x
 def u(self,x,y):
  x,y=self.f(x),self.f(y)
  if x!=y:self.p[y]=x
def solve(A,b):
 a=[list(map(Q,r))+[Q(v)] for r,v in zip(A,b)];n=len(a)
 for j in range(n):
  k=next(k for k in range(j,n) if a[k][j])
  a[j],a[k]=a[k],a[j];v=a[j][j];a[j]=[x/v for x in a[j]]
  for k in range(n):
   if k!=j:
    v=a[k][j];a[k]=[x-v*y for x,y in zip(a[k],a[j])]
 return [r[-1] for r in a]
def proj(w):
 u=[(sum(w[j] for j,e in enumerate(ed) if i in e)-sum(w)/3)/2 for i in range(4)]
 return [w[j]-u[a]-u[b] for j,(a,b) in enumerate(ed)]
def panel(N,P):
 O=D(12*N); E=D(6*N); V=D(4*N); T=D(N);link_edges=[]
 for t,f,u,g,p in P:
  assert p[f]==g; T.u(t,u)
  for i in range(4):
   if i!=f:
    V.u(4*t+i,4*u+p[i]);link_edges.append((4*t+i,4*u+p[i]))
  for j,(a,b) in enumerate(ed):
   if f in (a,b):continue
   aa,bb=p[a],p[b];k=ei[tuple(sorted((aa,bb)))]
   E.u(6*t+j,6*u+k)
   for h in [0,1]:O.u(12*t+2*j+h,12*u+2*k+(h^(aa>bb)))
 if len({T.f(t) for t in range(N)})!=1:return False
 if any(O.f(2*j)==O.f(2*j+1) for j in range(6*N)):return False
 # Generate compatible m directly from literal ideal local tangent.
 m=defaultdict(Q);degrees=defaultdict(int);z0=[]
 for t in range(N):
  a,b=Q(rng.randint(-7,7),rng.randint(1,4)),Q(rng.randint(-7,7),rng.randint(1,4))
  z0 += [a,b,-a-b,-a-b,b,a]
 for j,z in enumerate(z0): m[E.f(j)]+=z;degrees[E.f(j)]+=1
 b=[m[E.f(j)]/degrees[E.f(j)] for j in range(6*N)]
 r=[sum(b[6*t+j] for j,e in enumerate(ed) if i in e) for t in range(N) for i in range(4)]
 groups=defaultdict(list)
 for i in range(4*N):groups[V.f(i)].append(i)
 phi=[Q(0)]*(4*N)
 for key,vs in groups.items():
  assert sum(r[i] for i in vs)==0
  if len(vs)==1:continue
  idx={v:i for i,v in enumerate(vs)};n=len(vs)
  L=[[0]*n for _ in vs]
  for i,j in link_edges:
   if i not in idx:continue
   a,c=idx[i],idx[j]
   if a!=c:L[a][a]+=1;L[c][c]+=1;L[a][c]-=1;L[c][a]-=1
  sol=solve([row[:-1] for row in L[:-1]],[r[i] for i in vs[:-1]])+[Q(0)]
  for i,v in enumerate(vs):phi[v]=sol[i]
  assert all(sum(a*b for a,b in zip(row,sol))==r[v] for v,row in zip(vs,L))
 energy=sum((phi[i]-phi[j])**2 for i,j in link_edges)
 assert energy==sum(x*y for x,y in zip(phi,r))
 d=[Q(0)]*(6*N);face_norm=Q(0)
 for t,f,u,g,p in P:
  ii=[j for j in range(4) if j!=f]
  eta={i:phi[4*t+i]-phi[4*u+p[i]] for i in ii}
  norm=Q(0)
  for i,j in combinations(ii,2):
   k=next(k for k in ii if k not in (i,j));x=(eta[i]+eta[j]-eta[k])/2
   d[6*t+ei[tuple(sorted((i,j)))]]+=x
   d[6*u+ei[tuple(sorted((p[i],p[j])))]]-=x
   norm+=x*x
  assert sum(x*x for x in eta.values())==norm+(sum(eta.values())/2)**2
  face_norm+=2*norm
 assert face_norm<=2*energy
 assert sum(x*x for x in d)<=2*face_norm<=4*energy
 div=defaultdict(Q);Az=defaultdict(Q);z=[x-y for x,y in zip(b,d)]
 for j,x in enumerate(d):div[E.f(j)]+=x
 for j,x in enumerate(z):Az[E.f(j)]+=x
 assert all(x==0 for x in div.values()) and Az==m
 assert all(sum(z[6*t+j] for j,e in enumerate(ed) if i in e)==0 for t in range(N) for i in range(4))
 q=[v for t in range(N) for v in proj(b[6*t:6*(t+1)])]
 Q2=sum(x*x for x in q);Z2=sum(x*x for x in z)
 # Verify square-root bound exactly via squaring only positive residual.
 assert max(Q(0), Z2-Q2-4*energy)**2 <=16*Q2*energy
 return True
count=0
for n in range(1,7):
 for _ in range(15):
  P=[]
  for f in range(4):
   perm=list(range(n));rng.shuffle(perm)
   for t,u in enumerate(perm):P.append((t,f,n+u,f,tuple(range(4))))
  count+=panel(2*n,P)
for n in range(2,8):
 for _ in range(50):
  faces=[(t,f) for t in range(n) for f in range(4)];rng.shuffle(faces);P=[]
  for j in range(0,len(faces),2):
   t,f=faces[j];u,g=faces[j+1];a=[i for i in range(4) if i!=f];b=[i for i in range(4) if i!=g];rng.shuffle(b)
   p=[None]*4;p[f]=g
   for i,k in zip(a,b):p[i]=k
   P.append((t,f,u,g,tuple(p)))
  count+=panel(n,P)
assert count>30
# Exact cofactor/Gram constants.
assert Q(3,100)+Q(1,1000) < Q(1,32)
assert Q(6,7)-Q(1,32)>Q(4,5)
assert Q(16,21)-Q(35,768)>Q(7,10)
assert Q(7,9)+Q(35,768)<Q(5,6)
assert Q(85,32)*Q(29,32)**3<2
assert 1/(2*Q(5,6)**3)==Q(108,125) and Q(54,125)>Q(2,5)
assert Q(2)*Q(25,16)/Q(7,10)==Q(125,28)<5
assert Q(151,200)**2<Q(3,4)
assert Q(25,32)/(1-Q(25,32)*Q(1,1000)**2)<1
assert Q(1,10)-10*Q(1,1000)**2>0
# Trig cofactor algebra: directly expand pair-product identity with sines squared.
A,B,C=S.symbols('A B C')
assert S.expand((A*B+C)**2-(1-A*A)*(1-B*B)-(A*A+B*B+C*C+2*A*B*C-1))==0
v,z=S.symbols('v z', positive=True)
g=(v+2*S.log(1+v)+4*v/(1+v))/16
H=(v*v/2+2*v+2*(v-1)*S.log(1+v))/16
assert S.simplify(S.diff(H,v)-g)==0
ave=(5+z+4*S.log(1+z))/32
assert S.simplify((H.subs(v,1)-H.subs(v,z))-(1-z)*ave)==0
gain=4*S.pi*(1-z)/z*(ave-S.Rational(5,32))
assert S.simplify(gain-(S.pi/8)*(1-z)*(1+4*S.log(1+z)/z))==0
print('PASS',count,'exact actual connected inversion-free incidence panels, link Poisson and constructive flux transfer, norm, scalar cofactor/Schlafli and Basmajian primitive/orientation')
