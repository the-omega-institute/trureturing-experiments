#!/usr/bin/env python3
"""Exact octahedron H^4 and regular-bipyramid projection checks."""
import sympy as S,itertools as I,collections as C
from functools import cmp_to_key,lru_cache
Q=S.Rational
V=list(I.product([-1,1],repeat=3));N=[S.Matrix(v)for v in V]
# Complete minimal circuits, sign partition and emptiness for cube rays.
cs=[];flips=[]
for k in range(2,5):
 for inds in I.combinations(range(8),k):
  W=S.Matrix.hstack(*(N[i]for i in inds))
  if W.rank()!=k-1:continue
  r=W.nullspace()[0]
  if 0 in r:continue
  if max(r)<0:r=-r
  if min(r)>0:kind='P'
  elif len([z for z in r if z>0])==1:r=-r;kind='H'
  elif len([z for z in r if z<0])==1:kind='H'
  else:
   assert sum(r)==0
   assert not any(min(S.Matrix.hstack(*(N[i]for i in tri)).inv()*N[j])>=0 for j in range(8)if j not in inds for tri in I.combinations(inds,3))
   flips.append(inds);continue
  x=S.zeros(1,8)
  for i,z in zip(inds,r):x[i]=z
  cs.append((kind,inds,x))
assert C.Counter(t for t,_,_ in cs)=={'P':6,'H':8} and len(flips)==6
# Actual area on one simple fan from genuine polygon area; all six flips
# balanced ensure global area by the original local flip law.
h=S.symbols('h:8');H=[1+Q(2**i,10000)for i in range(8)];P={}
for ids in I.combinations(range(8),3):
 M=S.Matrix.vstack(*(N[i].T for i in ids))
 if M.det()==0:continue
 p=M.inv()*S.Matrix([H[i]for i in ids])
 if all(N[i].dot(p)<=H[i]for i in range(8)):
  assert tuple(i for i in range(8)if N[i].dot(p)==H[i])==ids
  P[ids]=M.inv()*S.Matrix([h[i]for i in ids])
A=S.zeros(8)
for i in range(8):
 seq=[c for c in P if i in c];assert len(seq)>=3
 order=[seq.pop()]
 while seq:
  j=next(j for j,c in enumerate(seq)if len(set(c)&set(order[-1]))==2)
  order.append(seq.pop(j))
 ar=sum((P[p].cross(P[q])for p,q in zip(order,order[1:]+order[:1])),S.zeros(3,1)).dot(N[i])/2
 sg=S.sign(ar.subs(dict(zip(h,H))));assert sg in [-1,1];A+=sg*S.hessian(ar,h)/2
adj=S.Matrix(8,8,lambda i,j:int(sum(a!=b for a,b in zip(V[i],V[j]))==1))
assert A==Q(3,4)*(adj-S.eye(8))
# Walsh shape coordinates h=a+b1*s1*s2+b2*s1*s3+b3*s2*s3+c*s1*s2*s3.
W=S.Matrix([[1,x*y,x*z,y*z,x*y*z]for x,y,z in V])
assert W.T*A*W==S.diag(12,-12,-12,-12,-24)
# Original positive/hyperbolic circuits in these coordinates:
# 4 opposite pairs a+p_i, 8 h-neighbor inequalities a-p_i±2c,
# 2 positive tetra sums constant multiple of a.
d=sorted({(x*y,x*z,y*z)for x,y,z in V})
expectedP={tuple([1,*v,0])for v in d};expectedH={tuple([1,*(-x for x in v),eps])for v in d for eps in(-2,2)}
seenP=set();seenH=set();redundant=0
for kind,ids,R in cs:
 x=R*W;z=x[0];assert z>0;t=tuple(x/z)
 if kind=='P':
  if t in [(1,0,0,0,-1),(1,0,0,0,1)]:redundant+=1
  else:seenP.add(t)
 else:seenH.add(t)
assert seenP==expectedP and seenH==expectedH and redundant==2
# Klein section a=1 in rational parameter u=2c; metric a²-|b|²-u²/2.
# Coordinates are (a,b1,b2,b3,u) with 12 literal facets.
M=S.Matrix([list(t[:4])+[Q(t[4],2)]for t in sorted(expectedP|expectedH)])
B=S.diag(1,-1,-1,-1,-Q(1,2));G=M*B.inv()*M.T
rays={}
for ids in I.combinations(range(12),4):
 R=M.extract(ids,range(5))
 if R.rank()!=4:continue
 x=R.nullspace()[0]
 if x[0]==0:continue
 x=x/x[0];sl=M*x
 if min(sl)<0:continue
 f=tuple(i for i in range(12)if sl[i]==0)
 rays[f]=x
assert len(rays)==16
qq=C.Counter();types=C.Counter()
for f,x in rays.items():
 p=tuple(sum(d_i[j]*x[j+1]for j in range(3))for d_i in d)
 q=(x.T*B*x)[0]
 qq[q]+=1;types[(tuple(sorted(p)),abs(x[4]))]+=1
assert qq=={0:6,Q(4,9):8,Q(1,2):2}
assert types=={((-1,-1,1,1),0):6,((-1,Q(1,3),Q(1,3),Q(1,3)),Q(2,3)):8,((0,0,0,0),1):2}
# Full polar face lattice by intersections of ray-active facets.
fs=[sum(1<<i for i in f)for f in rays];faces={(1<<12)-1}
for f in fs:faces|={m&f for m in faces}
@lru_cache(None)
def dim(m):
 if m==0:return -1
 return 1+max(dim(m&f)for f in fs if m&f!=m)
counts=C.Counter(map(dim,faces))
assert [counts[i]for i in range(4)]==[12,40,44,16]
assert all(1<<i in faces for i in range(12))
pairs=[(i,j)for i,j in I.combinations(range(12),2)if (1<<i)+(1<<j)in faces]
assert len(pairs)==40 and all(G[i,j]==0 for i,j in pairs)
print("PASS octa: 6 balanced flips, circuit domain, 12 facets, 16 vertices (6 ideal), 44 edges, 40 right-angle ridges",flush=True)
# Uniform n>=5 circuit algebra (c=cos(2pi/n)>0, c<1, s>0,b>0).
c,s,b=S.symbols('c s b',positive=True)
U=S.Matrix([[1,c,c,1],[0,s,-s,0],[b,b,-b,-b]])
assert U*S.Matrix([-c,1,1,-c])==S.zeros(3,1)
assert all(S.factor(U[:,list(inds)].det())!=0 for inds in I.combinations(range(4),3))
assert S.expand(sum([-c,1,1,-c])-2*(1-c))==0
# Exact actual surface-area/projection comparison for n=3,4,6,8.
# Work in a quadratic real field (no float); s=1 in roofs => area*sqrt2 =4 area(D).
for n,rr in [(3,3),(4,1),(6,3),(8,2)]:
 rt=S.sqrt(rr)
 def ca(x):return S.expand(S.radsimp(x))
 def sg(x):
  x=ca(x)
  if rr==1:return int(S.sign(x))
  bb=x.coeff(rt);aa=x-bb*rt
  if aa==0:return int(S.sign(bb))
  if bb==0:return int(S.sign(aa))
  if S.sign(aa)==S.sign(bb):return int(S.sign(aa))
  return int(S.sign(aa)*S.sign(aa*aa-rr*bb*bb))
 def cm(M):return M.applyfunc(ca)
 U=[S.Matrix([S.cos(2*S.pi*i/n),S.sin(2*S.pi*i/n)])for i in range(n)]
 NN=[S.Matrix([*u,eps])for eps in[1,-1]for u in U]
 HH=[1+Q(2**i,10**(n+4))for i in range(2*n)]
 verts={}
 for ids in I.combinations(range(2*n),3):
  A=S.Matrix.vstack(*(NN[i].T for i in ids));z=ca(A.det())
  if z==0:continue
  pt=cm(A.inv()*S.Matrix([HH[i]for i in ids]))
  sl=[sg(HH[i]-NN[i].dot(pt))for i in range(2*n)]
  if min(sl)>=0:
   assert tuple(i for i,x in enumerate(sl)if x==0)==ids
   verts[ids]=pt
 area=0
 for i in range(2*n):
  seq=[c for c in verts if i in c];assert len(seq)>=3
  # Genuine facet interior projects to strict roof test witness.
  center=sum((verts[c]for c in seq),S.zeros(3,1))/len(seq)
  assert all(sg(HH[j]-NN[j].dot(center))==(0 if j==i else 1)for j in range(2*n))
  order=[seq.pop()]
  while seq:
   j=next(j for j,c in enumerate(seq)if len(set(c)&set(order[-1]))==2)
   order.append(seq.pop(j))
  a=ca(sum((verts[p].cross(verts[q])for p,q in zip(order,order[1:]+order[:1])),S.zeros(3,1)).dot(NN[i])/2)
  area+=sg(a)*a
 area=ca(area)
 # All horizontal pair constraints: exact 2D vertices, deduplicated.
 rows=[];labels=[]
 for i,j in I.product(range(n),repeat=2):
  u=cm(U[i]+U[j]);h=HH[i]+HH[n+j]
  if u==S.zeros(2,1):assert h>0
  else:rows.append((u,h));labels.append((i,j))
 vv=set()
 for i,j in I.combinations(range(len(rows)),2):
  A=S.Matrix.vstack(rows[i][0].T,rows[j][0].T)
  if ca(A.det())==0:continue
  v=cm(A.inv()*S.Matrix([rows[i][1],rows[j][1]]))
  if all(sg(h-u.dot(v))>=0 for u,h in rows):vv.add(tuple(v))
 vv=[S.Matrix(v)for v in vv];assert len(vv)>=3
 cen=sum(vv,S.zeros(2,1))/len(vv)
 def half(v):
  y=sg(v[1]-cen[1]);x=sg(v[0]-cen[0])
  return 0 if y>0 or(y==0 and x>=0)else 1
 def comp(v,w):
  p,q=half(v),half(w)
  if p!=q:return p-q
  a,b=cm(v-cen);c,d=cm(w-cen)
  return -sg(a*d-b*c)
 order=sorted(vv,key=cmp_to_key(comp))
 planar=ca(sum(p[0]*q[1]-p[1]*q[0]for p,q in zip(order,order[1:]+order[:1]))/2)
 assert sg(planar)==1 and ca(area-4*planar)==0
 # Verify area from actual side support and edge length/normal-length ratios.
 check=0;word=[];Pmat=[];offsets=[]
 for p,q in zip(order,order[1:]+order[:1]):
  active=[k for k,(u,h)in enumerate(rows)if sg(h-u.dot(p))==sg(h-u.dot(q))==0]
  assert len(active)==1; k=active[0];u,h=rows[k];i,j=labels[k];word.append((i,j));Pmat.append([int(a==i or a==n+j)for a in range(2*n)]);offsets.append(h)
  dx,dy=cm(q-p);det=ca(u[0]*dy-u[1]*dx)
  check+=h*sg(det)*det/(2*u.dot(u))
 assert ca(check-planar)==0
 assert len(word)==2*n and len(set(word))==2*n
 assert all((a==c)^(b==d)for (a,b),(c,d)in zip(word,word[1:]+word[:1]))
 assert len(set(i for i,j in word))==len(set(j for i,j in word))==n
 # Connected bipartite incidence, rank 2n-1; single even-cycle relation
 # annihilates actual edge offsets and the two horizontal translations.
 Pmat=S.Matrix(Pmat);assert Pmat.rank()==2*n-1
 assert Pmat*S.Matrix([1]*n+[-1]*n)==S.zeros(2*n,1)
 cycle=Pmat.T.nullspace();assert len(cycle)==1
 assert (cycle[0].T*S.Matrix(offsets))[0]==0
 # Top and bottom cyclic transitions each increment by +1 in CCW order.
 assert all(a==c or (c-a)%n==1 for (a,b),(c,d)in zip(word,word[1:]+word[:1]))
 assert all(b==d or (d-b)%n==1 for (a,b),(c,d)in zip(word,word[1:]+word[:1]))
 print("PASS n",n,"genuine 3D vertices",len(verts),"projected sides",len(vv),"surface/projection exact formula",flush=True)
