from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,lcm
import random
import sympy as S
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,lcm
import random
import sympy as S
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det2(a,b):return a[0]*b[1]-a[1]*b[0]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def hull(P):
 P=sorted(set(P))
 if len(P)<3:return P
 def part(P):
  H=[]
  for p in P:
   while len(H)>=2 and det2(sub(H[-1],H[-2]),sub(p,H[-1]))<=0:H.pop()
   H.append(p)
  return H
 return part(P)[:-1]+part(P[::-1])[:-1]
def clip(P,g,b,sgn):
 Q=[]
 for a,c in zip(P,P[1:]+P[:1]):
  x=sgn*(dot(g,a)-b);y=sgn*(dot(g,c)-b)
  if x<=0:Q.append(a)
  if x*y<0:
   t=x/(x-y);Q.append(tuple(u+t*(v-u) for u,v in zip(a,c)))
 return hull(Q)
def levels(G):
 ps=[[(F(0),F(0)),(F(1),F(0)),(F(1),F(1)),(F(0),F(1))]]
 for g in G:
  if not any(g):continue
  lo=sum(min(0,x) for x in g);hi=sum(max(0,x) for x in g)
  for b in range(lo+1,hi):
   ps=[Q for P in ps for z in [-1,1] if len(Q:=clip(P,g,b,z))>=3]
 return {tuple(fl(dot(g,[sum(v[j] for v in P)/len(P) for j in range(2)])) for g in G) for P in ps}

def intv(v):return tuple(int(x) for x in v)
def fv(v):return tuple(F(x) for x in v)
def mat(rows):return S.Matrix(rows)
def verts_general(G,L):
 k=len(G[0]);out=set()
 for J in combinations(range(len(G)),k):
  B=mat([G[i] for i in J]);d=B.det()
  if d==0:continue
  I=B.inv()
  for bits in product([0,1],repeat=k):
   v=fv(I*S.Matrix([L[i]+b for i,b in zip(J,bits)]))
   if all(l<=dot(g,v)<=l+1 for g,l in zip(G,L)):out.add(v)
 return out
def primitive_rays(A,k):
 out=set()
 for J in combinations(range(len(A)),k-1):
  P=mat([A[i] for i in J]) if J else S.zeros(0,k)
  r=tuple((-1)**i*int(P[:,[j for j in range(k) if j!=i]].det()) for i in range(k))
  if not any(r):continue
  assert gcd(*r)==1
  for s in [1,-1]:
   q=tuple(s*x for x in r)
   if all(dot(a,q)>=0 for a in A):out.add(q)
 return out
def integral(v):return all(x.denominator==1 for x in v)
def ray_candidates(A,k):
 R={}
 for J in combinations(range(len(A)),k-1):
  P=mat([A[i] for i in J]) if J else S.zeros(0,k)
  r=tuple((-1)**i*int(P[:,[j for j in range(k) if j!=i]].det()) for i in range(k))
  if not any(r):continue
  d0=gcd(*r)
  for s in [1,-1]:
   q=tuple(s*x for x in r)
   if all(dot(a,q)>=0 for a in A):
    p=tuple(x//d0 for x in q)
    if p not in R or gcd(*R[p])<d0:R[p]=q
 return R
def cls(I,u):return tuple(x-fl(x) for x in fv(I*S.Matrix(u)))
def addcls(a,b):return tuple(x+y-fl(x+y) for x,y in zip(a,b))
def inverseclass(c):return tuple(-x-fl(-x) for x in c)
def words(I,H):
 zero=(F(0),)*I.rows;W={zero:()};Q=[zero]
 for c in Q:
  for h in H:
   e=addcls(c,cls(I,h))
   if e not in W:W[e]=W[c]+(h,);Q.append(e)
 return W
rng=random.Random(20270101)
matrices=chambers=vertices=nonint=raychecks=halfchecks=neededhalf=cyclic4=klein4=diamtests=corrections=tolerance=0
cases=[([(2,0),(0,1),(-2,2),(1,0)],None), ([(2,0),(0,2),(1,0),(0,1)],None), ([(4,0),(0,1),(1,0)],None), ([(5,0),(0,1),(1,0)],None), ([(3,0),(4,0),(1,0),(0,1)],None)]
for k in range(1,5):
 for trial in range(16):
  G0=[tuple(int(i==j) for j in range(k)) for i in range(k)]
  if trial==0:G0 += [(4,)+(0,)*(k-1)]
  elif trial==1:G0 += [(5,)+(0,)*(k-1)]
  else:G0 += [tuple(rng.randint(-3,3) for _ in range(k)) for _ in range(1+trial%2)]
  maxdet=max(abs(int(mat([G0[i] for i in J]).det())) for J in combinations(range(len(G0)),k))
  if maxdet not in [4,5]:continue
  U=S.eye(k)
  for _ in range(3):
   if k>1:
    i,j=rng.sample(range(k),2);U[i,:]=U[i,:]+rng.choice([-2,-1,1,2])*U[j,:]
  G=[intv(row) for row in (mat(G0)*U).tolist()]
  cases.append((G,U))
for G,U in cases:
 k=len(G[0]);maxdet=max(abs(int(mat([G[i] for i in J]).det())) for J in combinations(range(len(G)),k))
 assert gcd(*[int(mat([G[i] for i in J]).det()) for J in combinations(range(len(G)),k)])==1
 C=(maxdet-1)*(maxdet-2)
 if k==1:Ls={tuple(fl(g[0]*F(t,37)) for g in G) for t in range(1,37) if all(not any(g) or (g[0]*t)%37 for g in G)}
 elif k==2:Ls=levels(G)
 else:
  Ls=set()
  for _ in range(5):
   q=fv(U.inv()*S.Matrix([F(rng.randrange(1,37),37) for _ in range(k)]))
   if any(any(g) and dot(g,q).denominator==1 for g in G):continue
   Ls.add(tuple(fl(dot(g,q)) for g in G))
 for L in Ls:
  P=verts_general(G,L);assert len(P)>=k+1;chambers+=1
  for v in P:
   vertices+=1
   if integral(v):continue
   active=[(i,1 if dot(g,v)==l else -1) for i,(g,l) in enumerate(zip(G,L)) if any(g) and dot(g,v) in [l,l+1]]
   AJ=[i for i,s in active]
   dd=gcd(*[int(mat([G[i] for i in J]).det()) for J in combinations(AJ,k)])
   assert 2<=dd<=maxdet
   J=next(J for J in combinations(AJ,k) if abs(mat([G[i] for i in J]).det())==dd)
   B=mat([G[i] for i in J]);I=B.inv();H=[fv(S.Matrix(1,k,g)*I) for g in G]
   A=[tuple(int(s*x) for x in H[i]) for i,s in active]
   assert all(integral(H[i]) for i,s in active)
   deltaA=max(abs(int(mat(rows).det())) for rows in combinations(A,k));assert deltaA in [1,2]
   R=ray_candidates(A,k);cand=list(R)
   for r,q in R.items():
    assert all(abs(dot(h,q))<=F(maxdet,dd) for h in H);raychecks+=1
   if deltaA==2:
    for a,b in combinations(R.values(),2):
     q=tuple(F(x+y,2) for x,y in zip(a,b))
     if integral(q):
      cand.append(intv(q));halfchecks+=1
   cand=list(dict.fromkeys(cand));W=words(I,cand);Wr=words(I,list(R))
   assert len(W)==dd and max(map(len,W.values()))<=dd-1
   neededhalf+=int(len(Wr)<dd)
   if dd==4:
    cyc=any(addcls(c,c)!=tuple(F(0) for _ in c) for c in W)
    cyclic4+=int(cyc);klein4+=int(not cyc)
   b=intv(B*S.Matrix(v));base=cls(I,b);nonint+=1
   nonzero={cls(I,q) for q in cand}-{(F(0),)*k}
   if dd==maxdet and len(nonzero)>=2:
    assert max(map(len,W.values()))<=dd-2;diamtests+=1
   for m in range(C,C+2*maxdet+1):
    target=inverseclass(cls(I,[m*x for x in b]))
    seq=W[target];u=[sum(r[i] for r in seq) for i in range(k)]
    for h in H:assert abs(dot(h,u))<=len(seq)*F(maxdet,dd)
    T=tuple(m*x+F(y) for x,y in zip(v,I*S.Matrix(u)))
    assert integral(T)
    for g,l,h in zip(G,L,H):
     assert m*l<=dot(g,T)<=m*(l+1)
     if l<dot(g,v)<l+1 and abs(dot(h,u))>min(m*(dot(g,v)-l),m*(l+1-dot(g,v))):tolerance+=1
    corrections+=1
  # nonintegral vertices all tested
 matrices+=1
assert neededhalf and cyclic4 and klein4
print('PASS',matrices,'primitive embeddings,',chambers,'chambers,',vertices,'vertices,',nonint,'fractional vertices,',raychecks,'normalized rays,',halfchecks,'integer half-sums,',neededhalf,'vertices requiring half-sum coset generation,',cyclic4,'cyclic4,',klein4,'Klein4,',diamtests,'diameter checks,',corrections,'scale corrections,',tolerance,'integer-tolerance uses')
def detmax(D):
 return max(abs(int(D[:,list(I)].det())) for I in combinations(range(D.cols),D.rows))
lower=0
for Delta in [4,5]:
 a,b=Delta-1,Delta;C=(a-1)*(b-1)
 for k in range(1,5):
  D=S.Matrix([[a]*k+[b]]);x=[F(1,k*a+b)]*(k+1);z=[-1]+[0]*(k-1)+[1]
  for r in range(1,5):
   assert D.shape==(r,r+k) and detmax(D)==Delta
   assert D*S.Matrix(x)==D*S.Matrix(z)==S.ones(r,1) and all(0<t<1 for t in x)
   for m in range(1,C+2):
    V={a*i+b*j for i in range(k*m+1) for j in range(m+1)}
    H=any(m-a*i>=0 and (m-a*i)%b==0 for i in range(m//a+1))
    assert all(m*t in V for t in range(1,k*a+b))==H
    if m==C-1:assert not H
   # Literal balanced cycle matching counts, and fixed default bridges
   rec=[];off=0
   for i in range(D.cols):
    w=[int(t) for t in D[:,i]];w=[-sum(w)]+w
    pos=[j for j,t in enumerate(w) for _ in range(max(t,0))];neg=[j for j,t in enumerate(w) for _ in range(max(-t,0))]
    l=max(2,len(pos)+1);pos +=[0]*(l-len(pos));neg +=[0]*(l-len(neg))
    for j in range(l):rec += [(off+j,off+j,pos[j],x[i],z[i]),(off+j,off+(j+1)%l,neg[j],1-x[i],1-z[i])]
    if i:rec.append((off-1,off,0,F(1),1))
    off+=l
   for p in range(3):
    for j in set(e[p] for e in rec):assert sum(e[3] for e in rec if e[p]==j)==sum(e[4] for e in rec if e[p]==j)>0
   n=D.cols;i=(r-1)%n;D=D.row_join(S.zeros(r,1)).col_join(S.Matrix([[int(j in (i,n)) for j in range(n+1)]]));x=x+[1-x[i]];z=z+[1-z[i]]
   lower+=1
print('PASS',lower,'literal connected sharp rank/nullity carriers')
