"""Exact controlled-Fourier rank-eleven and rank-twelve obstruction via simultaneous Gram-product closure.
All linear algebra is over QQ. Integer orbit masks are purely combinatorial.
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

def reduce_support(J):
    # Any eliminated diagonal forces physical absence. Retain a valid upper
    # support even if the iteration bound is reached without a fixed point.
    W={(i,j):W0[i,j]for i,j in product(J,repeat=2)}
    for rnd in range(15):
        if not J:return ()
        old=sum(map(len,W.values()));W2={}
        for ii,i in enumerate(J):
            for j in J[ii:]:
                T=[r for k in J for r in prod_rows(W[i,k],W[k,j])]
                W2[i,j]=intersect(W[i,j],T)
                if i!=j:W2[j,i]=transpose(W2[i,j])
        J=tuple(i for i in J if W2[i,i])
        W={k:v for k,v in W2.items()if k[0]in J and k[1]in J}
        new=sum(map(len,W.values()))
        if not J:return ()
        if old==new:return J
    return J


# Partition the 24 normalized profiles into the six classes under
# multiplying the Fourier slope by a nonzero element of F5.
groups=[];left=set(range(24))
while left:
    i=min(left)
    g=tuple(sorted(fi[tuple(a*x%5 for x in profiles[i])]for a in range(1,5)))
    assert len(set(g))==4 and set(g)<=left
    groups.append(g);left-=set(g)
assert len(groups)==6
S=tuple(sorted(set.union(*(set(g)for g in groups[:4]))))
assert S==(0,1,2,3,6,7,10,11,12,13,16,17,20,21,22,23)
# Exact profile action permutes these classes and covers all choices of four.
actions=set()
for p in permutations(range(5)):
    for a in range(1,5):
        m=tuple(fi[tuple(a*(f[p[j]]-f[p[0]])%5 for j in range(5))]
                for f in profiles)
        assert sorted(m)==list(range(24));actions.add(m)
assert len(actions)==480
Gset={frozenset(g)for g in groups}
for p in actions:
    assert all(frozenset(p[i]for i in g)in Gset for g in groups)
images={frozenset(p[i]for i in S)for p in actions}
assert images=={frozenset(set.union(*(set(g)for g in H)))for H in combinations(groups,4)}
print('PASS all 15 choices of four slope classes are in one exact action orbit.',flush=True)
# Rank-independent positivity certificate: each row list contains
# the four positive coefficients; the reversed pairs are negative.
pos={
0:((0,2),(0,3),(2,1),(3,4)),
1:((0,2),(0,4),(2,1),(4,3)),
2:((0,1),(0,4),(1,2),(4,3)),
3:((0,1),(0,3),(1,2),(3,4))}
centers={i:0 for i in groups[0]}|{i:1 for i in groups[1]}|{i:2 for i in groups[2]}|{i:3 for i in groups[3]}
def y(i,a,t):
    L=pos[centers[i]]
    return int((a,t)in L)-int((t,a)in L)
assert all(sum(y(i,a,t)for a,t in product(range(5),repeat=2)if a!=t)==0 for i in S)
cnt=cut=0;h=Counter()
for i,j in combinations(S,2):
    for c in cycles(transport(profiles[i],profiles[j])):
        if len(c)%2:continue
        cnt+=1
        v=sum(y(i,a,t)+y(j,t,a)for a,t in c)
        assert v>=0
        h[v]+=1
        if v:
            cut+=1
            A=[QQ(0)]*25
            for k,(a,t)in enumerate(c):A[a*5+t]=QQ((-1)**k)
            W0[i,j].remove(tuple(A));W0[j,i]=transpose(W0[i,j])
assert cnt==496 and cut==80
print('PASS exact trace positivity certificate forces 80 cycle blocks zero; coefficients',dict(h),flush=True)
assert not reduce_support(S)
print('PASS exact four-slope-class support impossible at arbitrary finite rank.')
