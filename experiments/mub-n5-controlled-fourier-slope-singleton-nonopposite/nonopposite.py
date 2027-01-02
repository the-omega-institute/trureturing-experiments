"""Exact nonopposite-two slope-class obstruction, using the SLOPE5 donor.
All linear algebra over QQ; no numerical optimization.
"""
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
from itertools import product,permutations,combinations
from functools import lru_cache
from math import comb
from collections import Counter

profiles=[(0,)+p for p in permutations(range(1,5))]
fi={f:i for i,f in enumerate(profiles)}
def transport(f,g):
    inv={v:i for i,v in enumerate(f)}
    return {(a,b):(inv[(f[a]+g[a]-g[b])%5],a)
            for a,b in product(range(5),repeat=2)if a!=b}
def cycles(T):
    assert set(T)==set(T.values())
    left=set(T);cs=[]
    while left:
        x=min(left);c=[];y=x
        while y in left:c.append(y);left.remove(y);y=T[y]
        assert y==x;cs.append(c)
    return cs
def transpose(V):
    return [tuple(v[b*5+a]for a,b in product(range(5),repeat=2))for v in V]
W0={}
for i,j in product(range(24),repeat=2):
    if i==j:
        W0[i,j]=[tuple(QQ(int(a==b))for a,b in product(range(5),repeat=2))]
        continue
    W=[]
    for c in cycles(transport(profiles[i],profiles[j])):
        if len(c)%2:continue
        A=[QQ(0)]*25
        for k,(a,b) in enumerate(c):A[a*5+b]=QQ((-1)**k)
        W.append(tuple(A))
    W0[i,j]=W
def dm(rows,n):
    return DomainMatrix({i:{j:QQ(v)for j,v in enumerate(row)if v}
                         for i,row in enumerate(rows)if any(row)},(len(rows),n),QQ)
def ds(rows,n):
    return DomainMatrix(dict(enumerate(rows)),(len(rows),n),QQ)
def checked_null(A):
    R,p=A.rref();free=[j for j in range(A.shape[1])if j not in p]
    rd=R.to_dok()
    rows=[]
    for j in free:
        row={j:QQ(1)}
        for i,k in enumerate(p):
            v=rd.get((i,j),QQ(0))
            if v:row[k]=-v
        rows.append(row)
    N=ds(rows,A.shape[1])
    assert A.matmul(N.transpose()).is_zero_matrix
    assert N.shape[0]==A.shape[1]-len(p)
    assert N.extract(list(range(len(free))),free)==DomainMatrix.eye((len(free),len(free)),QQ)
    return N
def rbasis(A):
    R,p=A.rref()
    return [tuple(v)for v in R.to_list()[:len(p)]]

# Verify directly that reversal of profile pair acts by transpose over QQ.
for i,j in product(range(24),repeat=2):
    A=W0[i,j];B=transpose(W0[j,i])
    assert len(A)==len(B)==dm(A+B,25).rank()

@lru_cache(maxsize=50000)
def stacked(x,y):
    # Exact vector of x D_b y for all b, in b,a,c order. Unique term
    # per coordinate, so sparse product requires no accumulation.
    row={}
    for k,u in enumerate(x):
        if not u:continue
        a,b=divmod(k,5)
        for c in range(5):
            v=y[b*5+c]
            if v:row[b*25+a*5+c]=u*v
    return row

def prod_rows(A,B):
    return [s for x in A for y in B if (s:=stacked(x,y))]

def intersect(V,T):
    if not V:return []
    N=checked_null(ds(T,125))
    if not N.shape[0]:return V
    WW=dm([v*5 for v in V],125)
    K=checked_null(WW.matmul(N.transpose()).transpose())
    return rbasis(K.matmul(dm(V,25)))

@lru_cache(maxsize=100000)
def panel(j,x,y):
 row=dict(stacked(x,y));f=profiles[j]
 # k in 1..4 Fourier contrast panels, each a 5x5 product.
 for s,u in enumerate(x):
  if not u:continue
  a,t=divmod(s,5)
  for q,v in enumerate(y):
   if not v:continue
   z,c=divmod(q,5);k=(f[t]-f[z])%5
   if not k:continue
   p=125+(k-1)*25+a*5+c
   row[p]=row.get(p,QQ(0))+u*v
   # Center a0=t and a0=z each give the same ordered selector slot in B_{j,a0,k}.
   for a0 in (t,z):
    p=225+(a0*4+k-1)*25+a*5+c
    row[p]=row.get(p,QQ(0))+u*v
 return {k:v for k,v in row.items()if v}
def intersect2(V,T):
 if not V:return []
 N=checked_null(ds(T,725))
 if not N.shape[0]:return V
 WW=dm([v*5+(QQ(0),)*600 for v in V],725)
 K=checked_null(WW.matmul(N.transpose()).transpose())
 return rbasis(K.matmul(dm(V,25)))
# signed cycle basis; reduce variable symmetry by anchor stabilizer and reversing pair.

missing=(0,10);J=tuple(i for i in range(24)if i not in missing);G=[]
for p in permutations(range(5)):
 for alpha in range(1,5):
  m=tuple(fi[tuple(alpha*(f[p[a]]-f[p[0]])%5 for a in range(5))]for f in profiles)
  if {m[j]for j in J}==set(J):G.append((p,m))
assert len(G)==20
classes=[];left=set(range(24))
while left:
 i=min(left);g={fi[tuple(a*x%5 for x in profiles[i])]for a in range(1,5)};classes.append(g);left-=g
allowed=set()
for g in classes:
 for i,j in combinations(g,2):
  if tuple(-x%5 for x in profiles[i])!=profiles[j]:
   allowed.add(tuple(sorted(set(range(24))-(g-{i,j}))))
images=set()
for p in permutations(range(5)):
 for alpha in range(1,5):
  m=tuple(fi[tuple(alpha*(f[p[a]]-f[p[0]])%5 for a in range(5))]for f in profiles)
  images.add(tuple(sorted(m[i]for i in J)))
assert len(allowed)==24 and images==allowed
print('PASS all 24 nonopposite-two-class allowed supports one orbit',flush=True)
# rank orbits
orbs=[];todo=set(J)
while todo:
 i=min(todo);O={m[i]for p,m in G};orbs.append(tuple(sorted(O)));todo-=O
ri={i:k for k,O in enumerate(orbs)for i in O};assert tuple(map(len,orbs))==(10,10,1,1) and orbs[2:]==[(13,),(23,)]
def transform(v,p):return tuple(v[p[a]*5+p[t]]for a,t in product(range(5),repeat=2))
def signs_map(A,B):
 out=[]
 for v in A:
  if v in B:out.append((B.index(v),1))
  else:
   w=tuple(-x for x in v);assert w in B;out.append((B.index(w),-1))
 return out
V={(i,j):[tuple(map(int,v))for v in W0[i,j]]for i,j in combinations(J,2)}
keys=[(i,j,c,d)for i,j in V for c in range(len(V[i,j]))for d in range(c,len(V[i,j]))]
idx={k:i for i,k in enumerate(keys)};parent=list(range(len(keys)));sg=[1]*len(keys);dead=set()
def find(i):
 if parent[i]==i:return i,1
 p,s=find(parent[i]);sg[i]*=s;parent[i]=p;return p,sg[i]
def union(i,j,s):
 a,x=find(i);b,y=find(j)
 if a==b:
  if x!=s*y:dead.add(a)
  return
 parent[a]=b;sg[a]=x*s*y
 if a in dead:dead.add(b)
for i,j in V:
 for p,m in G:
  a,b=m[i],m[j]
  A=[transform(v,p)for v in V[i,j]]
  if a>b:
   a,b=b,a;A=transpose(A)
  mp=signs_map(A,V[a,b])
  for c in range(len(A)):
   for d in range(c,len(A)):
    e,s=mp[c];f,t=mp[d];union(idx[i,j,c,d],idx[a,b,min(e,f),max(e,f)],s*t)
roots=sorted({find(i)[0]for i in range(len(keys))}-dead);columns={r:i for i,r in enumerate(roots)}
def col(i,j,c,d):
 assert i<j
 a,s=find(idx[i,j,min(c,d),max(c,d)]);return(columns[a],s)if a in columns else(None,0)
assert len(keys)==2665 and len(roots)==146 and len(orbs)==4
n=len(roots)+len(orbs)
# One diagonal anchor per actual symmetry orbit; all others covariant.
A=[];rhs=[]
I=tuple(int(a==t)for a,t in product(range(5),repeat=2))
for O in orbs:
 i=O[0];R=[{}for _ in range(725)]
 for j in J:
  if i==j:continue
  a,b=min(i,j),max(i,j);B=V[a,b]if i<j else transpose(V[a,b])
  for c,x in enumerate(B):
   for d,y in enumerate(B):
    ix,s=col(a,b,c,d)
    if ix is None:continue
    yt=tuple(y[t*5+u]for u,t in product(range(5),repeat=2))
    for k,v in panel(j,x,yt).items():
     R[k][ix]=R[k].get(ix,0)+s*int(v)
 # self term minus RHS, multiplied by actual rank d_i
 selfp=panel(i,I,I)
 for k in range(725):
  r=int(selfp.get(k,0))-(I[k%25]if k<125 else 0)
  if r:R[k][len(roots)+ri[i]]=r
 A.extend({k:v for k,v in rr.items()if v}for rr in R);rhs.extend([0]*725)
 print('built anchor',i,'rows',len(A),flush=True)
A.append({len(roots)+k:len(O)for k,O in enumerate(orbs)});rhs.append(1)
# Exact affine RREF and explicit six nonnegative quadratic forms.
data={i:{k:QQ(v)for k,v in row.items()if v}|({n:QQ(rhs[i])}if rhs[i]else{})for i,row in enumerate(A)}
R,piv=DomainMatrix({i:v for i,v in data.items()if v},(len(A),n+1),QQ).rref()
assert len(piv)==108 and piv[-1]!=n
co=[QQ(0)]*(n+1);co[len(roots)+2]=QQ(1);co[len(roots)+3]=QQ(1)
terms=[(1,4,(1,0,0,0,0),6),(1,13,(1,1),4),(1,15,(0,1,0,0,0),6),(1,23,(0,0,1,0,0),14),(3,13,(0,0,1,0,0),2),(3,13,(0,0,0,1,0),4)]
for i,j,v,w in terms:
 assert w>0 and len(v)==len(V[i,j]);norm=sum(x*x for x in v);assert norm>0
 for c,d in product(range(len(v)),repeat=2):
  ix,ss=col(i,j,c,d)
  if ix is not None:co[ix]+=QQ(w*ss*v[c]*v[d],norm)
# Affine equation co(x)=0 iff augmented coefficient row belongs to row span of equations A*x=rhs,
# where augmented matrix stores [A|rhs]; co[-1]=0. Explicit RREF row subtraction.
rr=R.to_list()
for k,i in enumerate(piv):
 q=co[i]
 if q:co=[v-q*t for v,t in zip(co,rr[k])]
assert not any(co)
print('PASS exact six nonnegative Gram forms plus both incomplete-class ranks identically zero; both ranks vanish',flush=True)
