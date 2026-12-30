from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,lcm
import random
import sympy as S
rng=random.Random(20261231)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def floor(x):return x.numerator//x.denominator
def rank(rows):return S.Matrix(rows).rank() if rows else 0
def affdim(V):return rank([tuple(x-y for x,y in zip(v,V[0])) for v in V[1:]]) if V else -1
def inv(A):return [[F(x) for x in row] for row in S.Matrix(A).inv().tolist()]
def rowmul(g,T):return tuple(sum(g[i]*T[i][j] for i in range(len(g))) for j in range(len(g)))
def max_gcd(G,k):
 if k==0:return 1,1
 ds=[abs(int(S.Matrix(A).det())) for A in combinations(G,k)]
 return max(ds),gcd(*ds)
def all_vertices(G,L,k):
 if k==0:return [()]
 V=set()
 for I in combinations(range(len(G)),k):
  A=[G[i] for i in I]
  if not S.Matrix(A).det():continue
  J=inv(A)
  for bits in product([0,1],repeat=k):
   b=[L[i]+e for i,e in zip(I,bits)]
   v=tuple(dot(row,b) for row in J)
   if all(l<=dot(g,v)<=l+1 for g,l in zip(G,L)):V.add(v)
 return sorted(V)
def primitive_chart(g):
 k=len(g);T=S.eye(k);q=S.Matrix([g])
 for j in range(1,k):
  a,b=int(q[0,0]),int(q[0,j])
  if b==0:continue
  u,v,d=map(int,S.gcdex(a,b));assert d>0
  R=S.eye(k);R[0,0]=u;R[j,0]=v;R[0,j]=-b//d;R[j,j]=a//d
  T=T*R;q=q*R
 if q[0,0]==-1:T[:,0]=-T[:,0];q[0,0]=1
 assert list(q)==[1]+[0]*(k-1) and abs(T.det())==1
 return tuple(tuple(map(int,r)) for r in T.tolist())
def lower_scale(V,Delta):
 k=len(V[0]);C=max(1,(Delta-1)*(Delta-2))
 if k==0:return {m:() for m in range(C,C+7)}
 # Exact simplex pick, then integral residue lift + coin recurrence.
 vs=[V[0]]
 for v in V[1:]:
  if affdim(vs+[v])>len(vs)-1:vs.append(v)
  if len(vs)==k+1:break
 assert len(vs)==k+1
 ds=[lcm(*(x.denominator for x in v)) for v in vs];h=gcd(*ds);W=max(ds)//h
 R=[tuple(int(d*x) for x in v)+(d,) for v,d in zip(vs,ds)]
 RI=inv(list(zip(*R)));P=[]
 for r in range(h):
  w=(0,)*k+(r,);a=[dot(row,w) for row in RI]
  p=tuple(w[j]-sum(floor(t)*v[j] for t,v in zip(a,R)) for j in range(k+1))
  assert all(0<=dot(row,p)<1 for row in RI)and 0<=p[-1]<sum(ds)and p[-1]%h==r
  P.append(p)
 tab=[None]*(C+7);tab[0]=(0,)*(k+1)
 for m in range(1,len(tab)):
  for d,v in zip(ds,R):
   if m>=d and tab[m-d] is not None:
    tab[m]=tuple(x+y for x,y in zip(tab[m-d],v));break
 out={}
 for m in range(C,C+7):
  p=P[m%h]
  if m>=p[-1] and tab[m-p[-1]] is not None:
   out[m]=tuple(x+y for x,y in zip(p,tab[m-p[-1]]))[:-1]
  elif Delta<=3 and k==1:
   a,b=V[0][0],V[-1][0];q=-floor(-m*a);assert q<=m*b
   out[m]=(q,)
  else:raise AssertionError((Delta,k,ds,m,P))
 return out
counts={'panels':0,'vertices':0,'restrictions':0,'excluded_constant':0,'scales':0,'half_integral':0,'zero_terminal':0}
terminal=set()
def descend(G,L,k,D):
 d,z=max_gcd(G,k);assert d<=D and z==1
 V=all_vertices(G,L,k);assert affdim(V)==k
 counts['vertices']+=len(V)
 if k==0:
  counts['zero_terminal']+=1;terminal.add((D,k));return lower_scale(V,D)
 facets=[]
 for g,l in zip(G,L):
  for b in [l,l+1]:
   X=[v for v in V if dot(g,v)==b]
   if affdim(X)==k-1:facets.append((g,b,X))
 assert rank([g for g,b,X in facets])==k
 for g,b,X in facets:
  if gcd(*g)!=1:continue
  T=primitive_chart(g);G2=[];L2=[]
  for a,l in zip(G,L):
   c=rowmul(a,T);n=l-b*c[0]
   if any(c[1:]): G2.append(c[1:]);L2.append(n)
   else:
    assert n<=0<=n+1;counts['excluded_constant']+=1
  # Independently enumerate the transformed facet; verify exact equality of vertex lists.
  V2=all_vertices(G2,L2,k-1)
  xx={tuple(sum(T[i][j]*((b,)+v)[j] for j in range(k)) for i in range(k)) for v in V2}
  assert xx==set(X)
  counts['restrictions']+=1
  R=descend(G2,L2,k-1,D);out={}
  for m,v in R.items():
   w=(m*b,)+v;out[m]=tuple(dot(row,w) for row in T)
   assert all(m*l<=dot(a,out[m])<=m*(l+1) for a,l in zip(G,L))
  return out
 assert 2**k<=d<=D
 if D<=5 and k==2:
  for g,b,X in facets: assert gcd(*g)==2
  assert all(all((2*x).denominator==1 for x in v) for v in V);counts['half_integral']+=1
 if D>=6:assert D>=2*max(k,2)+2
 terminal.add((D,k))
 return lower_scale(V,D)
def run(G,v):
 k=len(v);L=[floor(dot(g,v)) for g in G]
 assert all(l<dot(g,v)<l+1 for g,l in zip(G,L))
 D,g=max_gcd(G,k);assert g==1
 for m,q in descend(G,L,k,D).items():
  assert all(isinstance(x,int) for x in q)
  assert all(m*l<=dot(a,q)<=m*(l+1) for a,l in zip(G,L));counts['scales']+=1
 counts['panels']+=1
# Unimodularly mixed product of one-dimensional primitive/nonprimitive stripes.
# Their full row lattice remains saturated and determinant product exact.
for ds in [(1,),(2,),(3,),(4,),(5,),(6,),(7,),(2,2),(2,3),(2,2,2),(2,2,3),(2,2,2,2),(3,2,1),(2,2,1,1),(4,1,1,1),(2,3,1),(1,1,1,1)]:
 k=len(ds);G=[]
 for i,d in enumerate(ds):
  G.append(tuple(int(j==i)*d for j in range(k)))
  if d!=1:G.append(tuple(int(j==i) for j in range(k)))
 T=S.eye(k)
 for _ in range(k+1):
  if k==1:break
  i,j=rng.sample(range(k),2);T[:,i]=T[:,i]+rng.choice([-1,1])*T[:,j]
 T=tuple(tuple(map(int,row))for row in T.tolist());Ti=inv(T)
 for q in range(2):
  v=tuple(F(rng.randint(1,28),29) for _ in range(k))
  run([rowmul(g,T) for g in G],tuple(dot(row,v)for row in Ti))
# General graph-of-lattice mixed rows including redundant/nonfacet primitive constraints.
for k in range(2,5):
 for n in range(4):
  G=[tuple(int(i==j) for j in range(k)) for i in range(k)]
  while len(G)<k+2:
   g=tuple(rng.randint(-2,2) for _ in range(k))
   if any(g) and g not in G:G.append(g)
  while True:
   v=tuple(F(rng.randint(1,30),31)for i in range(k))
   if all(dot(g,v).denominator!=1 for g in G):break
  run(G,v)
# Nontrivial terminal triangles/tetrahedra with primitive rows redundant at vertices only.
for k in [2,3,4]:
 G=[tuple(2*int(i==j)for j in range(k))for i in range(k)]+[(2,)*k]
 G += [(1,)*k]+[tuple(1+int(i==j) for j in range(k))for i in range(1,k)]
 v=(F(1,4*k),)*k
 D,z=max_gcd(G,k);assert z==1 and D==2**k
 run(G,v)
for G,v in [([(2,),(3,)],(F(2,5),)), ([(3,),(4,)],(F(3,10),)), ([(3,),(5,)],(F(37,100),))]:
 run(G,v)
print('PASS',counts,'terminal determinant/dimension pairs',sorted(terminal))
