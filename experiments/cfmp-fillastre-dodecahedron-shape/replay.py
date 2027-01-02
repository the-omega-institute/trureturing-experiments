#!/usr/bin/env python3
"""Exact dodecahedron shape-cone geometry (Fillastre–Izmestiev Problem 3.9).
No floating-point arithmetic, hull finder, LP oracle, or precomputed external file.
Only the 8 candidate polar-facet orbits are literal data; all are independently
certified complete by exact support/ridge tests and the icosahedral group."""
import sympy as s,itertools as I,collections as C
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
phi=(1+s.sqrt(5))/2;rt=s.sqrt(5);K=s.QQ.algebraic_field(rt)
def ca(x):return s.expand(s.radsimp(x))
def cm(M):return M.applyfunc(ca)
def inv(M):return DomainMatrix.from_Matrix(M).convert_to(K).inv().to_Matrix()
def pair(x):
 x=s.expand(x);b=x.coeff(rt);a=x-b*rt
 # conversion from a+b*sqrt5 to a-b+2b*phi
 v=(a-b,2*b);assert all(t.is_Integer for t in v),v
 return tuple(map(int,v))
def sg(u):
 a,b=u;x=2*a+b;y=b
 if x==0:return (y>0)-(y<0)
 if y==0:return (x>0)-(x<0)
 if x*y>0:return (x>0)-(x<0)
 return ((x>0)-(x<0))*(((x*x-5*y*y)>0)-((x*x-5*y*y)<0))
def sign(x):
 x=ca(x);m=s.ilcm(*(t.q for t in [x.coeff(rt),x-x.coeff(rt)*rt]))
 return sg(pair(m*x))
N=[s.Matrix(v)for a,b in I.product([-1,1],repeat=2)for v in[(0,a,b*phi),(b*phi,0,a),(a,b*phi,0)]]
E=[(i,j)for i,j in I.combinations(range(12),2)if ca(N[i].dot(N[j]))==phi.expand()]
F=[c for c in I.combinations(range(12),3)if all(e in E for e in I.combinations(c,2))]
assert len(E)==30 and len(F)==20
H=s.symbols('h:12');gauge=(0,1,2);rem=list(range(3,12));one=dict(zip(H,[1]*12))
V={}
for c in F:
 M=s.Matrix.vstack(*(N[i].T for i in c))
 V[c]=inv(M)*s.Matrix([H[i]for i in c])
 pp=V[c].subs(one)
 assert all(sign(1-N[i].dot(pp))==(0 if i in c else 1)for i in range(12))
# Check every base rank-three intersection; no spurious vertex or wrong fan.
for c in I.combinations(range(12),3):
 M=s.Matrix.vstack(*(N[i].T for i in c))
 if ca(M.det())==0:continue
 pp=inv(M)*s.ones(3,1)
 assert all(sign(1-N[i].dot(pp))>=0 for i in range(12))==(c in F)
A=s.zeros(12)
for i in range(12):
 vs=[c for c in F if i in c];assert len(vs)==5
 order=[vs.pop()]
 while vs:
  k=next(k for k,c in enumerate(vs)if len(set(c)&set(order[-1]))==2)
  order.append(vs.pop(k))
 assert len(set(order[-1])&set(order[0]))==2
 cr=sum((V[x].cross(V[y])for x,y in zip(order,order[1:]+order[:1])),s.zeros(3,1))
 val=s.expand(cr.dot(N[i])/2);sig=sign(val.subs(one));assert sig
 # This equals actual surface area times the common positive normal norm.
 A+=sig*s.hessian(val,H)/2
A=cm(A)
J=s.zeros(12)
for i,j in E:J[i,j]=J[j,i]=1
assert A==cm((s.Rational(5,2)-rt)*(J-rt*s.eye(12)))
Nmat=s.Matrix.vstack(*(n.T for n in N));assert cm(A*Nmat)==s.zeros(12,3)
B=A.extract(rem,rem);Cinv=inv(B);assert cm(B*Cinv)==s.eye(9)
rows=[]
for e in E:
 f=[c for c in F if set(e)<=set(c)];assert len(f)==2
 L=s.expand((V[f[0]]-V[f[1]]).dot(N[e[0]].cross(N[e[1]])))
 fact=ca(L.subs(one));assert sign(fact)
 v=s.Matrix([ca(L.coeff(H[i])/fact)for i in rem])
 rows.append(v)
R=s.Matrix.hstack(*rows).T
x=inv(Nmat.extract(gauge,range(3)))*s.ones(3,1)
hh=cm(s.ones(12,1)-Nmat*x).extract(rem,[0]);assert cm(R*hh)==s.ones(30,1)
DM=DomainMatrix.from_Matrix(R).convert_to(K);DC=DomainMatrix.from_Matrix(Cinv).convert_to(K)
G=(DM*DC*DM.transpose()).to_Matrix()
D=G[0,0];assert D==-(91+41*rt)/40 and all(G[i,i]==D for i in range(30))
# Exact complete group by extending each triangular-face bijection.
# The 120 resulting permutations preserve the entire 3D Gram, hence are
# actual orthogonal symmetries and preserve the shape form and edge labels.
aut=[]
for t in F:
 for p in I.permutations(t):
  g=dict(zip(F[0],p))
  while len(g)<12:
   old=len(g)
   for c in F:
    if sum(i in g for i in c)==2:
     a,b=[i for i in c if i in g];i=next(i for i in c if i not in g)
     j=next(j for d in F if g[a] in d and g[b] in d for j in d if j not in g.values());g[i]=j
   assert len(g)>old
  aut.append(tuple(g[i]for i in range(12)))
assert len(set(aut))==120
GG=cm(Nmat*Nmat.T)
assert all(GG[i,j]==GG[g[i],g[j]]for g in aut for i in range(12)for j in range(12))
edgeidx={e:i for i,e in enumerate(E)}
act=[tuple(edgeidx[tuple(sorted((g[i],g[j])))]for i,j in E)for g in aut]
assert all(G[i,j]==G[a[i],a[j]]for a in act for i in range(30)for j in range(30))
def orbit(f):return {tuple(sorted(g[i]for i in f))for g in act}
reps=[(0,1,2,3,4,6,9,12,13,14,15,20,21,22,23),
 (0,1,2,3,4,6,9,14,19,23,24,28,29),(0,1,2,3,4,6,9,14,22,24,25,26,27,28),
 (0,1,2,3,4,6,9,15,23,29),(0,1,2,3,4,6,9,24,26,29),
 (0,1,2,3,4,6,10,19,20,21,22,23),(0,1,2,3,4,12,15,21,23,29),
 (0,2,6,10,11,19,23,25,26,27)]
assert [len(orbit(f))for f in reps]==[20,60,30,60,60,30,12,6]
allf=set().union(*(orbit(f)for f in reps));assert len(allf)==278
# Z[phi] exact Bareiss arithmetic, phi^2=phi+1.
def add(u,v):return u[0]+v[0],u[1]+v[1]
def neg(u):return -u[0],-u[1]
def sub(u,v):return u[0]-v[0],u[1]-v[1]
def mul(u,v):
 a,b=u;c,d=v;bd=b*d
 return a*c+bd,a*d+b*c+bd
def div(u,v):
 a,b=v;n=a*a+a*b-b*b;c,d=mul(u,(a+b,-b))
 assert c%n==d%n==0
 return c//n,d//n
def det(A):
 A=[list(r)for r in A];n=len(A);p=(1,0);sig=1
 for k in range(n-1):
  if A[k][k]==(0,0):
   t=next((i for i in range(k+1,n)if A[i][k]!=(0,0)),None)
   if t is None:return (0,0)
   A[k],A[t]=A[t],A[k];sig=-sig
  piv=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    A[i][j]=div(sub(mul(piv,A[i][j]),mul(A[i][k],A[k][j])),p)
  p=piv
  for i in range(k+1,n):A[i][k]=(0,0)
 return A[-1][-1] if sig==1 else neg(A[-1][-1])
# 2R entries integral; exact 9D rank by the first nonzero 9-row determinant.
M=[[pair(2*x)for x in R.row(i)]for i in range(30)]
assert set(t for row in M for t in row)=={(0,0),(0,-1),(1,1)}
# Explicit full-dimensional rank witness (greedy exact rank via field).
Drows=DM.to_list();assert DM.rank()==9
def independent8(f):
 for ids in I.combinations(f,8):
  for col in range(9):
   cols=[j for j in range(9)if j!=col]
   if det([[M[i][j]for j in cols]for i in ids])!=(0,0):return ids,cols
 raise AssertionError
qs=[(105-45*rt)/4,(65-25*rt)/4,10-3*rt,(215-93*rt)/4,(95-37*rt)/4,
 (35-11*rt)/2,30-25*rt/2,15+5*rt]
nchecks=0;ridgecounts=[]
for f,expected in zip(reps,qs):
 ids,cols=independent8(f)
 # cofactor null ray is genuine vertex of primal and supporting plane of polar.
 null=tuple(det([[M[i][j]for j in range(9)if j!=k]for i in ids])if k%2==0 else neg(det([[M[i][j]for j in range(9)if j!=k]for i in ids]))for k in range(9))
 signs=[]
 for row in M:
  v=(0,0)
  for a,b in zip(row,null):v=add(v,mul(a,b))
  signs.append(sg(v))
 assert tuple(i for i,x in enumerate(signs)if x==0)==f and len(set(signs)-{0})==1
 if -1 in signs:null=tuple(neg(x)for x in null)
 # Normalize first free support to 1, verify positive area: compact hyperbolic vertex.
 h=s.Matrix([a+b*phi for a,b in null]);assert sign(h[0])==1
 h=h.applyfunc(lambda t:ca(t/h[0]));area=ca((h.T*B*h)[0])
 assert ca(area-expected)==0 and sign(area)==1
 # Each rank-7 supporting ridge in this facet is identified via signs of
 # 8-row minors, all exact. Certification of both incident facets, followed
 # by connectedness of the full convex hull facet-adjacency graph, certifies
 # global exhaustion, not just a lower bound from some supporting planes.
 Dets={}
 for comb in I.combinations(f,8):
  Dets[comb]=sg(det([[M[i][j]for j in cols]for i in comb]));nchecks+=1
 ridges=set()
 for comb in I.combinations(f,7):
  signs={i:Dets[tuple(sorted(comb+(i,)))]*(-1)**sum(j>i for j in comb)for i in f if i not in comb}
  if len(set(signs.values())-{0})==1:
   ridges.add(tuple(sorted(comb+tuple(i for i,v in signs.items()if v==0))))
 for r in ridges:assert len([g for g in allf if set(r)<=set(g)])==2
 ridgecounts.append(len(ridges))
 print("PASS polar facet size",len(f),"orbit",len(orbit(f)),"ridges",len(ridges),"area",area,flush=True)
assert nchecks==11400 and ridgecounts==[30,22,31,10,10,12,10,25]
# All faces of a convex hull are intersections of its containing facets.
fs=[sum(1<<i for i in f)for f in allf];full=(1<<30)-1;faces={full}
for f in fs:faces|={m&f for m in faces}
@lru_cache(None)
def dim(m):
 if m==0:return -1
 return 1+max(dim(m&f)for f in fs if m&f!=m)
counts=C.Counter(map(dim,faces))
assert len(faces)==26750 and [counts[i]for i in range(9)]==[30,375,2192,6105,8812,6616,2340,278,1]
assert all(1<<i in faces for i in range(30))
# Pair angles. For positive gradient inward walls the hyperbolic interior
# cosine is -Gij/Gii, not +Gij/Gii. Only dual polar edges give ridges.
pairs=[(0,1),(0,2),(0,9),(0,10),(0,12),(0,14),(0,18),(0,27)]
cs=[(-19+29*rt)/124, -(39+9*rt)/124,(13+3*rt)/62,(8+9*rt)/62,
 -(7+4*rt)/62,(1+5*rt)/124,(11-7*rt)/124,(rt-6)/31]
pool=set(I.combinations(range(30),2))
for i,(p,c) in enumerate(zip(pairs,cs)):
 o=orbit(p);assert o<=pool;pool-=o
 assert ca(-G[p[0],p[1]]/G[p[0],p[0]]-c)==0
 actual=all(sum(1<<j for j in q)in faces for q in o)
 assert actual==(i!=0)
 assert len(o)==(15 if i==7 else 60)
 if actual:
  assert sign(1+c)==1 and sign(1-c)==1
  print("PASS angle orbit",p,len(o),"cos",c,flush=True)
assert not pool
print("PASS exact 278 polar facets, 11400 determinants, 26750 faces, primal f-vector", [counts[7-i]for i in range(8)])
