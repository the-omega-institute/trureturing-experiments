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
rng=random.Random(20261231)
matrices=chambers=vertices=nonint=raychecks=decomp=steps=corrections=smallmoves=0
for k in range(1,5):
 for trial in range(12):
  # Primitive embedding: identity plus extra rows, then conceal by unimodular parameter change.
  G0=[tuple(int(i==j) for j in range(k)) for i in range(k)]
  if trial==0:G0 += [(3,)+(0,)*(k-1)]
  elif trial==1:G0 += [(2,)+(0,)*(k-1),(3,)+(0,)*(k-1)]
  else:G0 += [tuple(rng.randint(-2,2) for _ in range(k)) for _ in range(1+trial%2)]
  maxdet=max(abs(int(mat([G0[i] for i in J]).det())) for J in combinations(range(len(G0)),k))
  if maxdet not in [2,3]:continue
  U=S.eye(k)
  for _ in range(3):
   if k>1:
    i,j=rng.sample(range(k),2);U[i,:]=U[i,:]+rng.choice([-2,-1,1,2])*U[j,:]
  G=[intv(row) for row in (mat(G0)*U).tolist()]
  assert abs(U.det())==1
  if k==1:
   Ls={(tuple(fl(g[0]*F(t,37)) for g in G)) for t in range(1,37) if all(not any(g) or (g[0]*t)%37 for g in G)}
  elif k==2:Ls=levels(G)
  else:
   Ls=set()
   for _ in range(5):
    q=fv(U.inv()*S.Matrix([F(rng.randrange(1,37),37) for _ in range(k)]))
    if any(any(g) and dot(g,q).denominator==1 for g in G):continue
    Ls.add(tuple(fl(dot(g,q)) for g in G))
  for L in Ls:
   P=verts_general(G,L)
   assert len(P)>=k+1
   center=tuple(sum(p[j] for p in P)/len(P) for j in range(k))
   assert all(not any(g) or l<dot(g,center)<l+1 for g,l in zip(G,L))
   chambers+=1
   for v in P:
    vertices+=1
    if integral(v):continue
    active=[(i,1 if dot(g,v)==l else -1) for i,(g,l) in enumerate(zip(G,L)) if any(g) and dot(g,v) in [l,l+1]]
    AJ=[i for i,s in active]
    dd=gcd(*[int(mat([G[i] for i in J]).det()) for J in combinations(AJ,k)])
    assert dd in [2,3]
    J=next(J for J in combinations(AJ,k) if abs(mat([G[i] for i in J]).det())==dd)
    B=mat([G[i] for i in J]);I=B.inv(); H=[fv(S.Matrix(1,k,g)*I) for g in G]
    A=[tuple(int(s*x) for x in H[i]) for i,s in active]
    assert all(integral(H[i]) for i,s in active)
    rays0=primitive_rays(A,k)
    def cos(r):return not integral(fv(I*S.Matrix(r)))
    assert rays0 and any(cos(r) for r in rays0)
    for r in rays0:
     assert all(abs(dot(h,r))<=F(maxdet,dd) for h in H)
     assert all(dot(a,r) in [0,1] for a in A)
     raychecks+=1
    # Explicit odd/nonzero coset integer interior vector and primitive ray subtraction.
    q=fv(B*S.Matrix(sub(center,v)));den=lcm(*(x.denominator for x in q));q=intv([den*x for x in q])
    e=next(tuple(int(i==j) for i in range(k)) for j in range(k) if cos(tuple(int(i==j) for i in range(k))))
    V=tuple(dd*x+y for x,y in zip(q,e))
    while not all(dot(a,V)>=0 for a in A):V=tuple(x+dd*y for x,y in zip(V,q))
    assert cos(V)
    acc=[]
    while any(V):
     R=next(r for r in rays0 if all(dot(a,r)==0 or dot(a,V)>0 for a in A))
     VV=sub(V,R);assert all(dot(a,VV)>=0 for a in A) and sum(dot(a,VV) for a in A)<sum(dot(a,V) for a in A)
     acc.append(R);V=VV;steps+=1
    assert any(cos(r) for r in acc);decomp+=1
    r=next(r for r in acc if cos(r));move=fv(I*S.Matrix(r))
    for m in range(1 if maxdet==2 else 2,14):
     if integral(tuple(m*x for x in v)):continue
     j=next(j for j in range(1,dd) if integral(tuple(m*x+j*y for x,y in zip(v,move))))
     T=tuple(m*x+j*y for x,y in zip(v,move))
     assert all(m*l<=dot(g,T)<=m*(l+1) for g,l in zip(G,L))
     corrections+=1;smallmoves+=int(dd==3 and m==2 and j==2)
    nonint+=1
  matrices+=1
print('PASS',matrices,'primitive matrices,',chambers,'chambers,',vertices,'vertices,',nonint,'nonintegral,',raychecks,'cofactor rays,',decomp,'nonzero-coset decompositions,',steps,'primitive subtractions,',corrections,'explicit scale corrections,',smallmoves,'hard m2 two-ray-multiple cases')
