"""Exact rank-independent five-slope-class obstruction.
All linear algebra over QQ; no numerical optimization or input.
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
groups=[];left=set(range(24))
while left:
 i=min(left);g={fi[tuple(a*x%5 for x in profiles[i])]for a in range(1,5)};groups.append(g);left-=g
J=tuple(sorted(set.union(*groups[:5])));V={j:[tuple(map(int,v))for v in W0[0,j]]for j in J if j!=0}
G=[]
for p in permutations(range(5)):
 for alpha in range(1,5):
  m=tuple(fi[tuple(alpha*(f[p[a]]-f[p[0]])%5 for a in range(5))]for f in profiles)
  if {m[j]for j in J}==set(J):G.append((p,m))
assert len(G)==80 and {m[0]for p,m in G}==set(J)
allimages=set()
for p in permutations(range(5)):
 for alpha in range(1,5):
  m=tuple(fi[tuple(alpha*(f[p[a]]-f[p[0]])%5 for a in range(5))]for f in profiles)
  allimages.add(tuple(sorted(m[j]for j in J)))
assert allimages=={tuple(sorted(set(range(24))-g))for g in groups}
print('PASS all six five-class allowed supports in one action orbit',flush=True)
print('allowed',J,'G',len(G),flush=True)
# Relative profile is normalized row permutation and common slope.
def transform(v,p):return tuple(v[p[a]*5+p[t]]for a,t in product(range(5),repeat=2))
def signs_map(A,B):
 out=[]
 for v in A:
  assert v in B or tuple(-x for x in v)in B
  if v in B:out.append((B.index(v),1))
  else:out.append((B.index(tuple(-x for x in v)),-1))
 return out
keys=[(j,c,d)for j in V for c in range(len(V[j]))for d in range(c,len(V[j]))]
idx={k:i for i,k in enumerate(keys)}
parent=list(range(len(keys)));sg=[1]*len(keys);dead=set()
def find(i):
 if parent[i]==i:return i,1
 p,s=find(parent[i]);sg[i]*=s;parent[i]=p;return p,sg[i]
def union(i,j,s):
 # var_i=s*var_j
 a,x=find(i);b,y=find(j)
 if a==b:
  if x!=s*y:dead.add(a)
  return
 parent[a]=b;sg[a]=x*s*y
 if a in dead:dead.add(b)
def bind(j,h,mp):
 for c in range(len(V[j])):
  for d in range(c,len(V[j])):
   e,s=mp[c];f,t=mp[d];union(idx[j,c,d],idx[h,min(e,f),max(e,f)],s*t)
for j in V:
 for p,m in G:
  if m[j]==0:
   h=m[0]
   bind(j,h,signs_map([transform(tuple(v[t*5+a]for a,t in product(range(5),repeat=2)),p)for v in V[j]],V[h]))
  if m[0]==0:
   h=m[j];bind(j,h,signs_map([transform(v,p)for v in V[j]],V[h]))
roots=sorted({find(i)[0]for i in range(len(keys))}-dead);columns={r:i for i,r in enumerate(roots)}
def col(j,c,d):
 a,s=find(idx[j,min(c,d),max(c,d)]);return (columns[a],s)if a in columns else(None,0)
assert len(keys)==229 and len(roots)==40 and sum(find(i)[0]not in columns for i in range(len(keys)))==1
print('PASS signed Gram symmetry 229->40, one coordinate forced zero',flush=True)
# panel selectors. Use panel(j,A,transpose(B)) exact.
N=725;A=[[0]*len(roots)for _ in range(N)]
for j in V:
 for c,x in enumerate(V[j]):
  for d,y in enumerate(V[j]):
   ix,s=col(j,c,d)
   if ix is None:continue
   yt=tuple(y[t*5+a]for a,t in product(range(5),repeat=2))
   for k,v in panel(j,x,yt).items():A[k][ix]+=s*int(v)
I=tuple(int(a==t)for a,t in product(range(5),repeat=2));rhs=[int(x)for x in I*5]+[0]*600
for k,v in panel(0,I,I).items():rhs[k]-=int(v)
# Exact PSD facial reduction. A Gram diagonal identically zero in the affine
# solution space forces its actual operator coefficient, hence its row/column, zero.
rank_log=[];cut_log=[];nulls={}
for rnd in range(8):
 M=dm([row+[b]for row,b in zip(A,rhs)],len(roots)+1);R,piv=M.rref()
 assert piv[-1]!=len(roots)
 rank_log.append(len(piv));print('affine rank',len(piv),flush=True)
 free=[i for i in range(len(roots))if i not in piv];RR=R.to_list()
 zero={i for i in piv if RR[piv.index(i)][-1]==0 and all(RR[piv.index(i)][z]==0 for z in free)}
 cut=set();nulls={}
 for j in V:
  for c in range(len(V[j])):
   q,_=col(j,c,c)
   if q is None or q in zero:
    nulls.setdefault(j,set()).add(c)
    for d in range(len(V[j])):
     ix,_=col(j,c,d)
     if ix is not None and ix not in zero:cut.add(ix)
 if not cut:break
 cut_log.append(len(cut))
 for i in sorted(cut):
  A.append([int(k==i)for k in range(len(roots))]);rhs.append(0)
 print('exact null diag rows',len(cut),flush=True)
assert rank_log==[25,28] and cut_log==[4]
assert nulls=={1:{0},2:{3},6:{0},9:{3},10:{3},13:{1},14:{0},17:{0},21:{1},22:{2}}
print('PASS canonical 10 forced zero cycle coefficients',flush=True)
import time
# W0[0,j] restricted to exact zero diagonal cycles computed above.
R0={0:W0[0,0]}
for j in V:R0[j]=[w for c,w in enumerate(W0[0,j])if c not in nulls.get(j,set())]
def back(v,p):
 pinv=tuple(p.index(a)for a in range(5))
 return transform(v,pinv)
rel={}
for i,j in product(J,repeat=2):
 p,m=next((p,m)for p,m in G if m[i]==0)
 rel[i,j]=(m[j],p)
def full(R):
 return {(i,j):[back(v,p)for v in R[h]]for (i,j),(h,p)in rel.items()}
W=full(R0)
# Verify that choice of normalizer and reversal are immaterial in exact spans.
def check(W):
 for i,j in product(J,repeat=2):
  assert len(W[i,j])==len(W[j,i])==dm(W[i,j]+transpose(W[j,i]),25).rank(),(i,j)
  for p,m in G:
   if m[i]!=0:continue
   rr=[transform(v,p)for v in W[i,j]]
   assert len(rr)==len(W[0,m[j]])==dm(rr+W[0,m[j]],25).rank(),(i,j,m[j])
check(W)
assert sum(map(len,W.values()))==1340
print('initial after exact diagonal Gram face cuts',sum(map(len,W.values())),flush=True)
dimlog=[1340]
for rn in range(10):
 t=time.monotonic();R={}
 # Anchor-stabilizer orbit representatives and covariance.
 todo=set(J);rep={}
 while todo:
  j=min(todo); orb={m[j]for p,m in G if m[0]==0};todo-=orb
  T=[v for k in J for x in W[0,k]for y in W[k,j]if(v:=panel(k,x,y))]
  Vnew=intersect2(W[0,j],T)
  for h in orb:
   p,m=next((p,m)for p,m in G if m[0]==0 and m[j]==h)
   R[h]=[transform(v,p)for v in Vnew]
 W2=full(R);old=sum(map(len,W.values()));new=sum(map(len,W2.values()))
 print('round',rn,old,new,'canonical dims',[(j,len(R[j]))for j in J],time.monotonic()-t,flush=True)
 dimlog.append(new)
 if not W2[0,0]: print('EMPTY',flush=True);break
 assert old!=new
 W=W2
 check(W)

assert dimlog==[1340,700,20,0]
print('PASS complete exact all five-slope-class exclusion at arbitrary finite rank',flush=True)
