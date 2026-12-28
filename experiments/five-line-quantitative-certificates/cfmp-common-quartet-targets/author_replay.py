from fractions import Fraction as F
from itertools import permutations,product
from collections import Counter,defaultdict
from random import Random
from math import prod
R=Random(291788)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
P=[list(range(8)),[1,2,0,4,5,6,7,3],[7,0,3,5,2,1,4,6],[6,4,1,7,0,2,3,5]]
n=8;N=16
parent=list(range(N*6));ends=list(range(N*12));corners=list(range(N*4));face={}
def find(P,x):
 while x!=P[x]:
  P[x]=P[P[x]];x=P[x]
 return x
def union(P,x,y):P[find(P,x)]=find(P,y)
for f,p in enumerate(P):
 assert sorted(p)==list(range(n))
 for i,j in enumerate(p):
  j+=n;face[i,f]=j;face[j,f]=i
  for k,(u,v) in enumerate(E):
   if f not in (u,v):
    union(parent,6*i+k,6*j+k)
    for z in (0,1):union(ends,12*i+2*k+z,12*j+2*k+z)
  for v in range(4):
   if v!=f:union(corners,4*i+v,4*j+v)
assert all(i!=j and face[j,f]==i and (i<n)!=(j<n) for (i,f),j in face.items())
assert len(face)==4*N
roots={};rows=[]
for i in range(N):
 row=[]
 for k in range(6):
  row.append(roots.setdefault(find(parent,6*i+k),len(roots)))
  assert find(ends,12*i+2*k)!=find(ends,12*i+2*k+1)
 rows.append(row)
assert rows==[[0,1,2,3,4,5],[6,1,2,3,4,5],[6,1,2,3,4,5],[0,1,2,7,4,5],[6,1,2,7,4,5],[6,1,2,7,4,5],[6,1,2,7,4,5],[0,1,2,7,4,5],[6,1,2,3,4,5],[6,1,2,3,4,5],[6,1,2,3,4,5],[6,1,2,7,4,5],[6,1,2,7,4,5],[0,1,2,7,4,5],[0,1,2,7,4,5],[0,1,2,7,4,5]]
D=Counter(sum(rows,[]));assert D=={0:6,3:6,6:10,7:10,1:16,2:16,4:16,5:16}
assert Counter((r[0],r[3]) for r in rows)=={(0,3):1,(0,7):5,(6,3):5,(6,7):5}
assert all([row[1],row[2],row[4],row[5]]==[1,2,4,5] for row in rows)
seen={0};todo=[0]
for i in todo:
 for f in range(4):
  j=face[i,f]
  if j not in seen:seen.add(j);todo.append(j)
assert len(seen)==N
assert len({find(corners,i) for i in range(N*4)})==4
for v in range(4):
 assert len({find(corners,4*i+v) for i in range(N)})==1
 # actual link vertices counted by oriented edge endpoints at this label
 vs={find(ends,12*i+2*k+E[k].index(v)) for i in range(N) for k in range(6) if v in E[k]}
 assert len(vs)==4 and len(vs)-3*N//2+N==-4
print('actual 16-cell face pairing, 8 owners, 4 genus3 links; singleton multiplicity',dict(Counter((r[0],r[3]) for r in rows)))

def det(A):
 return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*prod(A[i][p[i]] for i in range(4)) for p in permutations(range(4)))
def gram(x):
 return [[F(1) if i==j else -x[E.index(tuple(sorted((i,j))))] for j in range(4)] for i in range(4)]
def roles(k):
 u,v=E[k];a,b=[z for z in range(4) if z not in (u,v)];p=[u,v,a,b]
 return [E.index(tuple(sorted((p[i],p[j])))) for i,j in E]
def raw(x,k):
 r,a,b,o,c,d=[x[i] for i in roles(k)]
 return a*b+c*d+r*(a*c+b*d)-(r*r-1)*o,r*r+a*a+d*d+2*r*a*d-1,r*r+b*b+c*c+2*r*b*c-1
def sqsign(N,D1,D2):return (1 if N>=0 else -1)*min(F(1),N*N/(D1*D2))
panel=Counter();anglechecks=0
for _ in range(10000):
 u=F(R.randrange(1,501),R.randrange(1,40));v=F(R.randrange(1,501),R.randrange(1,40));y=1+F(R.randrange(1,201),R.randrange(1,40))
 r,o=1+u,1+v;x=[r,y,y,o,y,y]
 DD=det(gram(x));assert DD==(u+2)*(v+2)*(u*v-4*y*y)
 panel[(DD>0)-(DD<0)]+=1
 qa=1-u*(v+2)/(u+2*y*y);qb=1-v*(u+2)/(v+2*y*y)
 qg2=y*y*(u+2)*(v+2)/((u+2*y*y)*(v+2*y*y))
 for k,cos in [(0,qa),(3,qb)]:
  num,d1,d2=raw(x,k);assert d1==d2>0 and num/d1==cos
 for k in (1,2,4,5):
  num,d1,d2=raw(x,k);assert num>0 and num*num==qg2*d1*d2
 if DD>=0:
  assert qa<=-1 and qb<=-1
 else:
  assert -1<qa<1 and -1<qb<1 and 0<qg2<1
  if u>2:
   assert qg2<1-qa
   if qa>=0:assert qg2<1-qa*qa
   anglechecks+=1
  if v>2:
   assert qg2<1-qb
   if qb>=0:assert qg2<1-qb*qb
   anglechecks+=1
  assert qg2>=1/(y*y)
 if u>=2*y*y:assert qa<0
 if v>=2*y*y:assert qb<0
print('exact actual block/low/cross formulas',10000,dict(panel),'star leakage algebra',anglechecks)
# Four local vertex role permutation symmetries fix low physical slots and act transitively on high slots.
orbits=set()
for p in ([0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]):
 slot=[E.index(tuple(sorted((p[a],p[b])))) for a,b in E]
 assert slot[0]==0 and slot[3]==3 and set(slot[k] for k in (1,2,4,5))=={1,2,4,5}
 orbits.add(slot[1])
assert orbits=={1,2,4,5}
# Actual target box normalized in pi units.
low={0,3,6,7};high={1,2,4,5}
for _ in range(5000):
 tau={e:F(R.randrange(1,201),100) for e in low};eta=F(R.randrange(1,301),100)
 for row in rows:
  b=[tau[e]/D[e] if e in low else eta/D[e] for e in row]
  assert all(sum(b[k] for k in range(6) if v in E[k])<1 for v in range(4))
  a,bb=row[0],row[3]
  if tau[a]>1 and tau[bb]>1:
   assert eta<=F(D[a]+D[bb]+2,2)-tau[a]-tau[bb]
print('actual individualized target box exact shares and leakage threshold',5000)
# Larger novel target beyond previous cap, low21/20 or independently unequal values.
eta=F(49,10)
for tau in ({e:F(21,20) for e in low},{0:F(51,50),3:F(27,25),6:F(3,2),7:F(7,4)}):
 for row in rows:
  a,bb=row[0],row[3]
  assert 0<tau[a]<=2 and 0<tau[bb]<=2
  assert eta<=F(D[a]+D[bb]+2,2)-tau[a]-tau[bb]
  assert max(tau[a]/D[a],tau[bb]/D[bb])+2*eta/16<1
x=F(7693,8000);p=1-x*x/2+x**4/24
assert F(11,19)-p==F(10607144070737981,1867776000000000000)>0
assert F(31,19)<F(19,11)
print('novel eta=49/10 target exact cos/sec cap comparison')
# Actual strictly feasible but nonordinary target, exact marked singleton.
y=F(20);X={0:F(42),3:F(42),6:F(11,10),7:F(11,10),1:y,2:y,4:y,5:y}
Fset=[];ordinary=set();flat_count=Counter()
for i,row in enumerate(rows):
 x=[X[e] for e in row];dd=det(gram(x))
 if dd>=0:
  assert dd>0 and row[0]==0 and row[3]==3
  assert [sqsign(*raw(x,k)) for k in range(6)]==[-1,1,1,-1,1,1]
  Fset.append(i);flat_count.update((0,3))
 else:
  ordinary.update(row)
  for k in (0,3):
   N,D1,D2=raw(x,k);assert D1==D2 and N/D1>F(7,8)
  N,D1,D2=raw(x,1);assert 0<N and N*N<F(1,16)*D1*D2
assert Fset==[0] and ordinary==set(range(8)) and flat_count=={0:1,3:1}
assert F(7549,8410)>F(7,8) and F(7958,8001)>F(7,8)
print('actual exact strict-flat non-fullturn target, all other15 cells ordinary and all8 owners covered')
