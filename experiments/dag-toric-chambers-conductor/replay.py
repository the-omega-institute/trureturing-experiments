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
def poly(G,L):
 Q=[]
 for i,j in combinations(range(len(G)),2):
  a,b=G[i],G[j];d=det2(a,b)
  if not d:continue
  for c,e in product([L[i],L[i]+1],[L[j],L[j]+1]):
   v=(F(c*b[1]-a[1]*e,d),F(a[0]*e-c*b[0],d))
   if all(l<=dot(g,v)<=l+1 for g,l in zip(G,L)):Q.append(v)
 return hull(Q)
def detmax(D):
 return max(abs(int(D[:,list(I)].det())) for I in combinations(range(D.cols),D.rows))
def denom(v):return lcm(*(x.denominator for x in v))
def rays(V):return [tuple(int(d*x) for x in v)+(d,) for v in V for d in [denom(v)]]
def inv_rows(R):return [[F(x) for x in row] for row in S.Matrix(R).T.inv().tolist()]
def coefficients(Inv,p):return [dot(row,p) for row in Inv]
def residue(R):
 ds=[v[-1] for v in R];h=gcd(*ds);Iv=inv_rows(R);ps=[]
 for r in range(h):
  q=[0]*(len(R)-1)+[r];a=coefficients(Iv,q)
  p=tuple(q[j]-sum(fl(t)*v[j] for t,v in zip(a,R)) for j in range(len(R)))
  assert all(0<=t<1 for t in coefficients(Iv,p))
  assert 0<=p[-1]<sum(ds) and p[-1]%h==r
  ps.append(p)
 return ps
def semig(ds,M):
 T=[False]*(M+1);T[0]=True
 for i in range(1,M+1):T[i]=any(i>=d and T[i-d] for d in ds)
 return T
def pp(R):
 I=inv_rows(R)
 lo=[sum(min(0,v[j]) for v in R) for j in range(len(R))]
 hi=[sum(max(0,v[j]) for v in R) for j in range(len(R))]
 pts=[]
 for p in product(*[range(a,b+1) for a,b in zip(lo,hi)]):
  if all(0<=t<1 for t in coefficients(I,p)):pts.append(p)
 assert len(pts)==abs(int(S.Matrix(R).det()))
 return pts
def actual(G,L,P,m):
 x0=[ce(m*min(v[j] for v in P)) for j in range(2)]
 x1=[fl(m*max(v[j] for v in P)) for j in range(2)]
 return any(all(m*l<=dot(g,q)<=m*(l+1) for g,l in zip(G,L)) for q in product(*[range(a,b+1) for a,b in zip(x0,x1)]))
rng=random.Random(20261231)
mat=chamb=verts=simp=ppnum=resnum=gridpanels=exactpanels=0
for case in range(24):
 r=1+case%3;n=r+2
 B=S.eye(n)
 for j in range(3):
  i,k=rng.sample(range(n),2);B[i,:]=B[i,:]+rng.choice([-2,-1,1,2])*B[k,:]
 G=[tuple(map(int,row)) for row in B[:,r:].tolist()];D=B.inv()[:r,:]
 Delta=detmax(D)
 assert D*B[:,r:]==S.zeros(r,2)
 assert Delta==max(abs(det2(a,b)) for a,b in combinations(G,2))
 # All fundamental cells by exact polygon splitting; add a conservative small horizon.
 C=max(1,(Delta-1)*(Delta-2));M=min(30,max(7,C+2))
 for L in levels(G):
  P=poly(G,L);assert len(P)>=3 and all(denom(v)<=Delta for v in P)
  # Realizable actual positive strip fibre U=1, zero rows fixed U=2.
  t=tuple(sum(p[j] for p in P)/len(P) for j in range(2))
  z=[-l if any(g) else 1 for g,l in zip(G,L)];U=[1 if any(g) else 2 for g in G]
  assert all(0<v+dot(g,t)<u for v,g,u in zip(z,G,U))
  H=[False]*(M+1);H[0]=True
  for i in range(1,len(P)-1):
   R=rays([P[0],P[i],P[i+1]])
   ds=[v[-1] for v in R];h=gcd(*ds);W=max(ds)//h
   ps=residue(R);resnum+=len(ps)
   bound=max(1,(W-1)*(W-2)) if h==1 else max(1,sum(ds)+h*((W-1)*(W-2)-1))
   if Delta>=5:assert bound<=C
   pts=pp(R);ppnum+=len(pts);T=semig(ds,M)
   for m in range(M+1):
    ok=any(m>=p[-1] and T[m-p[-1]] for p in pts)
    assert m<bound or ok
    H[m]|=ok
   simp+=1
  for m in range(1,M+1):
   ok=actual(G,L,P,m);assert H[m]==ok
   if Delta>=5 and m>=C:assert ok
   exactpanels+=1
  chamb+=1;verts+=len(P)
 mat+=1
# Independent arbitrary-dimensional simplex residue test, geometric actual simplex vertices.
simp_high=highres=highpanels=0
for k in range(2,6):
 for _ in range(50):
  ds=[rng.randint(1,12) for _ in range(k+1)]
  V=[[F(rng.randint(-4,4),d) for j in range(k)] for d in ds]
  R=rays(V)
  if not S.Matrix(R).det():continue
  ds=[q[-1] for q in R];h=gcd(*ds);W=max(ds)//h
  ps=residue(R);highres+=len(ps)
  bound=max(1,(W-1)*(W-2)) if h==1 else max(1,sum(ds)+h*((W-1)*(W-2)-1))
  if max(ds)>=2*k+2:assert bound<=max(1,(max(ds)-1)*(max(ds)-2))
  T=semig(ds,bound+15)
  for m in range(bound,bound+15):
   assert h==1 and T[m] or any(m>=p[-1] and T[m-p[-1]] for p in ps)
   highpanels+=1
  simp_high+=1
# Exact connected lower for ranks and nullities using series extensions.
low=0
for k in range(2,6):
 for Delta in range(5,10):
  a,b=Delta-1,Delta
  D=S.Matrix([[a]*k+[b]]);z=[-1]+[0]*(k-1)+[1];x=[F(1,k*a+b)]*(k+1)
  for r in range(1,5):
   assert D.shape==(r,r+k) and detmax(D)==Delta
   assert D*S.Matrix(z)==D*S.Matrix(x)==S.ones(r,1) and all(0<t<1 for t in x)
   # Check exact base semigroup: a,b universal from bounded equations,
   # and necessity at target1; additive closure and Frobenius witness.
   for m in range(1,(a-1)*(b-1)+2):
    H={a*i+b*j for i in range(k*m+1) for j in range(m+1)}
    ok=any(m-a*i>=0 and (m-a*i)%b==0 for i in range(m//a+1))
    assert all(m*c in H for c in range(1,k*a+b))==ok
   # Literal balanced categorical cycle realization, connected by tree bridges.
   rec=[];off=0
   for i in range(D.cols):
    w=[int(v) for v in D[:,i]];w=[-sum(w)]+w
    pos=[j for j,t in enumerate(w) for _ in range(max(t,0))];neg=[j for j,t in enumerate(w) for _ in range(max(-t,0))]
    l=max(2,len(pos)+1);pos += [0]*(l-len(pos));neg += [0]*(l-len(neg))
    for j in range(l):rec += [(off+j,off+j,pos[j],x[i],z[i]),(off+j,off+(j+1)%l,neg[j],1-x[i],1-z[i])]
    if i:rec.append((off-1,off,0,F(1),1))
    off+=l
   for p in range(3):
    for j in set(e[p] for e in rec):assert sum(e[3] for e in rec if e[p]==j)==sum(e[4] for e in rec if e[p]==j)>0
   low+=1
   i=(r-1)%D.cols;n=D.cols;D=D.row_join(S.zeros(r,1)).col_join(S.Matrix([[int(j in (i,n)) for j in range(n+1)]]));x=x+[1-x[i]];z=z+[1-z[i]]
print('PASS',mat,'saturated matrices,',chamb,'all toric cells,',verts,'vertices,',simp,'triangles,',ppnum,'parallelepiped points,',resnum,'residue representatives,',exactpanels,'exact chamber semigroup comparisons,',simp_high,'higher simplices,',highres,'higher residues,',highpanels,'height tests,',low,'actual connected sharp examples')
