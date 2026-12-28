from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,permutations
from math import prod,isqrt
from random import Random
R=Random(291624)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)];TR=((0,1,5),(0,2,4),(1,2,3),(3,4,5))
pairs=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),(1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[(a,3,4,b,8,9) for a,b in pairs];mult=Counter(rows)
p0=list(range(9));p1=[1,2,0,4,5,3,7,8,6];p2=[3,4,7,6,2,0,8,5,1];p3=[4,5,6,0,8,7,1,3,2]
parent=list(range(108));ep=list(range(216));face={}
def find(P,x):
 while P[x]!=x:
  P[x]=P[P[x]];x=P[x]
 return x
def union(P,x,y):P[find(P,x)]=find(P,y)
for f,p in enumerate((p0,p1,p2,p3)):
 assert sorted(p)==list(range(9))
 for i,j in enumerate(p):
  j+=9;face[i,f]=j;face[j,f]=i
  for k,(a,b) in enumerate(E):
   if f not in (a,b):
    assert rows[i][k]==rows[j][k]
    union(parent,6*i+k,6*j+k)
    for u in (0,1):union(ep,12*i+2*k+u,12*j+2*k+u)
roots={}
for i,row in enumerate(rows):
 for k,e in enumerate(row):
  assert roots.setdefault(find(parent,6*i+k),e)==e
  assert find(ep,12*i+2*k)!=find(ep,12*i+2*k+1)
assert len(roots)==10 and len(set(roots.values()))==10
for v in range(4):
 seen={0};todo=[0]
 for i in todo:
  for f in range(4):
   if v!=f:
    j=face[i,f]
    if j not in seen:seen.add(j);todo.append(j)
 assert len(seen)==18
I=[{e for row in rows for k,e in enumerate(row) if v in E[k]} for v in range(4)]
assert I==[{0,1,2,3,4},{0,1,2,8,9},{3,5,6,7,9},{4,5,6,7,8}]
assert Counter(sum((list(r) for r in rows),[]))=={0:6,1:6,2:6,3:18,4:18,5:6,6:6,7:6,8:18,9:18}
mark=[row for row in rows if row[0]==0];other=[row for row in rows if row[0]!=0]
assert len(mark)==6 and len(other)==12
counts=Counter(row[3] for row in mark);assert counts=={5:2,6:3,7:1}
assert set(sum((list(r) for r in other),[]))==set(range(1,10))
print('actual topology, marked count and unmarked owner coverage',dict(counts))

# Local fractional matching vertices doubled, all actual row embeddings.
V=[(0,)*6]+[tuple(2 if i==j else 0 for i in range(6)) for j in range(6)]+[tuple(2 if i in (j,j+3) else 0 for i in range(6)) for j in range(3)]+[tuple(1 if i in tr else 0 for i in range(6)) for tr in TR]
def embed(row,v):
 out=[0]*10
 for j,e in enumerate(row):out[e]+=v[j]
 return tuple(out)
A=[(row,mult[row],[embed(row,v) for v in V]) for row in sorted(mult)]
P=1000003
assert all(P%i for i in range(2,isqrt(P)+1)) and P>4**9
def rank_mod(vectors):
 B={}
 for v in vectors:
  r=list(v)
  for i,b in sorted(B.items()):
   c=r[i]%P
   if c:r=[(x-c*y)%P for x,y in zip(r,b)]
  j=next((j for j,x in enumerate(r) if x%P),None)
  if j is not None:
   u=pow(r[j]%P,-1,P);B[j]=[(x*u)%P for x in r]
  if len(B)==9:return 9
 return len(B)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def face_data(w,certify=False):
 diffs=[];cover=set();witness=[F(0)]*10;support2=0
 for row,n,verts in A:
  scores=[dot(w,v) for v in verts];m=max(scores);vs=[v for v,s in zip(verts,scores) if s==m]
  support2+=n*m
  for v in vs:cover.update(i for i,x in enumerate(v) if x)
  if certify:
   for i in range(10):witness[i]+=F(n*sum(v[i] for v in vs),2*len(vs))
  for v in vs[1:]:
   diff=tuple(x-y for x,y in zip(v,vs[0]))
   assert sum(x*x for x in diff)<=16 and dot(w,diff)==0
   diffs.append(diff)
 return cover,diffs,F(support2,2),witness
def dual_formula(w):
 a,b,c,d=[w[e] for e in (3,4,8,9)]
 return sum(n*max(w[row[0]]+w[row[3]],a+c,b+d,(w[row[0]]+a+d)/F(2),(w[row[0]]+b+c)/F(2),(w[row[3]]+a+b)/F(2),(w[row[3]]+c+d)/F(2)) for row,n in mult.items())
for _ in range(5000):
 w=[F(R.randrange(11),R.randrange(1,11)) for i in range(10)]
 _,_,s,_=face_data(w)
 assert s==dual_formula(w)
print('actual support formula',5000)
# Exhaust exactly primitive coefficient<=2: no all-even duplicates. 9-minor nonzero iff mod prime nonzero.
facetcounts={1:Counter(),2:Counter()};facets=set()
for cap in (1,2):
 for w in product(range(cap+1),repeat=10):
  if max(w)!=cap or (cap==2 and 1 not in w):continue
  cover,diffs,s,_=face_data(w)
  if len(cover)!=10 or len(diffs)<9:continue
  if rank_mod(diffs)!=9:continue
  _,_,ss,k=face_data(w,True)
  assert ss==s==dual_formula(w)==dot(w,k) and all(x>0 for x in k)
  assert w not in facets
  facets.add(w);facetcounts[cap][sum(x>0 for x in w)]+=1
assert facetcounts[1]=={1:6,3:36,4:72,5:40}
assert facetcounts[2]=={3:12,4:48,5:72,6:45,7:18,8:9}
assert len(facets)==358
assert all(tuple(int(e in link) for e in range(10)) in facets for link in I)
w=(2,0,0,0,1,0,0,0,1,0)
co,dif,s,k=face_data(w,True);assert w in facets and rank_mod(dif)==9 and s==24
assert k==[F(5),F(3,5),F(3,5),F(12,5),F(7),F(2,3),F(1),F(1,3),F(7),F(12,5)]
assert [sum(k[e] for e in link) for link in I]==[F(78,5),F(78,5),F(34,5),F(16)]
print('exact primitive facets cap1/cap2',dict(facetcounts[1]),dict(facetcounts[2]),'total',len(facets))
# Coordinate facet actual Minkowski decomposition.
wc=(1,0,0,0,0,0,0,0,0,0)
cover,diff,s,k=face_data(wc,True);assert len(cover)==10 and rank_mod(diff)==9 and s==6
for row in mark:
 vs=[v for v in V if v[0]==2]
 assert set(v[3] for v in vs)=={0,2} and all(v[j]==0 for v in vs for j in (1,2,4,5))
print('coordinate facet rank9 support6 and marked segment counts',dict(counts))
# Actual determinant and raw cosine checks.
def det(A):
 n=len(A)
 return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def gram(x):
 return [[F(1) if i==j else -x[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)]
def roles(k):
 u,v=E[k];a,b=[j for j in range(4) if j not in (u,v)];p=[u,v,a,b]
 return [E.index(tuple(sorted((p[i],p[j])))) for i,j in E]
def raw(x,k):
 r,a,b,o,c,d=[x[j] for j in roles(k)]
 return a*b+c*d+r*(a*c+b*d)-(r*r-1)*o,r*r+a*a+d*d+2*r*a*d-1,r*r+b*b+c*c+2*r*b*c-1
def sqsign(N,D1,D2):
 return (1 if N>=0 else -1)*min(F(1),N*N/(D1*D2))
for _ in range(1000):
 Rr=F(R.randrange(2,201),1);kap=F(R.randrange(1,160),10)
 assert 0<kap<16
 for xr in (Rr,F(2)):
  o=1+kap/Rr;x=[xr,F(2),F(2),o,F(2),F(2)]
  Dd=det(gram(x))
  assert Dd==(1+xr)*(1+o)*((xr-1)*(o-1)-16)<0
  for k in range(6):
   N,A1,A2=raw(x,k);r=x[roles(k)[0]]
   assert A1*A2-N*N==-(r*r-1)*Dd>0
print('actual simultaneous diverging/shrinking rational Gram panels',2000)
# Exact Laurent limits R->infinity, compare coefficients and exponents.
def polyadd(*terms):
 out=defaultdict(F)
 for c,p in terms:
  for e,v in p.items():out[e]+=c*v
 return {e:v for e,v in out.items() if v}
def pmul(*ps):
 p={0:F(1)}
 for a in ps:
  new=defaultdict(F)
  for i,x in p.items():
   for j,y in a.items():new[i+j]+=x*y
  p={e:v for e,v in new.items() if v}
 return p
one={0:F(1)};two={0:F(2)};Rpoly={1:F(1)}
def rawpoly(x,k):
 r,a,b,o,c,d=[x[j] for j in roles(k)]
 N=polyadd((1,pmul(a,b)),(1,pmul(c,d)),(1,pmul(r,a,c)),(1,pmul(r,b,d)),(-1,pmul(r,r,o)),(1,o))
 A1=polyadd((1,pmul(r,r)),(1,pmul(a,a)),(1,pmul(d,d)),(2,pmul(r,a,d)),(-1,one))
 A2=polyadd((1,pmul(r,r)),(1,pmul(b,b)),(1,pmul(c,c)),(2,pmul(r,b,c)),(-1,one))
 return N,A1,A2
def limit(N,A,B):
 if not N:return F(0)
 n,a,b=max(N),max(A),max(B)
 if 2*n<a+b:return F(0)
 if 2*n>a+b:return F(1 if N[n]>0 else -1)
 return sqsign(N[n],A[a],B[b])
for i in range(1,161):
 kap=F(i,11);o={0:F(1),-1:kap};beta=1-kap/8
 x=[Rpoly,two,two,o,two,two]
 assert [limit(*rawpoly(x,k)) for k in range(6)]==[-1,1,1,(1 if beta>=0 else -1)*beta*beta,1,1]
 x=[two,two,two,o,two,two]
 assert [limit(*rawpoly(x,k)) for k in range(6)]==[F(49,81),F(1,3),F(1,3),1,F(1,3),F(1,3)]
print('exact angle limit panels',320)
for rr in [F(16),F(169,10),F(17),F(171,10),F(18),F(50)]:
 x=[rr,F(2),F(2),F(2),F(2),F(2)];d=det(gram(x))
 assert d==(1+rr)*3*(rr-17)
 if rr>=17:
  assert [sqsign(*raw(x,k)) for k in range(6)]==[-1,1,1,-1,1,1]
 else:
  assert d<0
print('bounded flat boundary and same-target generalized ray panels',6)
