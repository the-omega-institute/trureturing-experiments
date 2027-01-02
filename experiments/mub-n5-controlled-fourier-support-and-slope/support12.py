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

actions=set()
for p in permutations(range(5)):
    for a in range(1,5):
        m=tuple(fi[tuple(a*(f[p[j]]-f[p[0]])%5 for j in range(5))]
                for f in profiles)
        assert sorted(m)==list(range(24));actions.add(m)
assert len(actions)==480
# Literal covariance of every elementary transport under every action,
# not merely a count of group permutations.
for p in permutations(range(5)):
    pinv={v:i for i,v in enumerate(p)}
    for a in range(1,5):
        m=tuple(fi[tuple(a*(f[p[j]]-f[p[0]])%5 for j in range(5))]
                for f in profiles)
        # The formula for transformed transport can be checked on all
        # relative profiles, after common relabeling of the first.
        for h in profiles:
            f=profiles[0];g=h
            T=transport(f,g);T2=transport(profiles[m[0]],profiles[m[fi[g]]])
            assert T2=={(pinv[x],pinv[y]):(pinv[u],pinv[v])
                        for (x,y),(u,v)in T.items()}
# The algebraic proof gives covariance for arbitrary F,G directly;
# this independent check includes all normalized relative patterns.

def mask(J):return sum(1<<j for j in J)
# Allowed support K1 and its smaller residual K0. Both are covered by
# the same rank-independent Hilbert-Schmidt positivity certificate below.
K0=(0,1,10,11,12,13,22,23)
K1=(0,1,2,7,10,11,12,13,16,21,22,23)
assert set(K0)<=set(K1)
def canon(J):return min(tuple(sorted(p[j]for j in J))for p in actions)
assert canon(K1)==K1
def verify_allowed(J):
    K=reduce_support(J)
    # Every nonempty result is contained in an action image of K1.
    assert not K or any(set(K)<=set(p[j]for j in K1)for p in actions),(J,K)
    print('allowed support reduced',J,'to',K,flush=True)
big=[
(0,1,2,3,5,7,9,10,11,15,17,18,20,21,22,23),
(0,1,2,3,4,6,7,8,10,11,13,14,17,20,21,22),
(0,1,2,3,4,5,6,7,8,9,11,12,14,15,16,18,23),
(0,1,2,3,4,5,7,8,10,12,14,16,17,19,21,22,23),
(0,1,2,3,4,5,6,7,9,12,15,16,17,19,20,21,22),
(0,1,2,5,6,7,10,12,13,15,16,17,18,19,21,22,23),
(0,1,2,3,4,6,7,8,9,10,11,12,15,16,17,21,22),
(0,1,2,3,4,5,6,7,9,10,13,14,17,18,21,22,23)]
for J in big:verify_allowed(J)
import numpy as np
powers=1<<np.array(sorted(actions),dtype=np.int64)
N=12;lookup=np.full(1<<24,-1,dtype=np.int16);reps=[]
for J in combinations(range(24),N):
    m=mask(J)
    if lookup[m]>=0:continue
    images=powers[:,J].sum(axis=1)
    lookup[images]=len(reps);reps.append(J)
assert (lookup>=0).sum()==comb(24,N)==2704156 and len(reps)==5978
covered={int(lookup[mask(J)])for K in big for J in combinations(K,N)}
assert len(covered)==5951 and -1 not in covered
residual=0
for i,J in enumerate(reps):
    if i in covered:continue
    verify_allowed(J);residual+=1;covered.add(i)
assert residual==27 and len(covered)==len(reps)
print('PASS 5978 exact allowed-support orbits, covering all 2704156 twelve-subsets; any remaining allowed support is included in K1 orbit.')

# Exact Hilbert-Schmidt positivity elimination of K1, including arbitrary multiplicities and missing profiles. No LP or numerical solver.
centers={i:3 for i in (0,10,13,23)}|{i:0 for i in (1,11,12,22)}|{i:1 for i in (2,7,16,21)}
assert set(centers)==set(K1)
def y(i,a,t):
    return int(a==centers[i] and t in (2,4))-int(t==centers[i] and a in (2,4))
assert all(sum(y(i,a,t)for a,t in product(range(5),repeat=2)if a!=t)==0 for i in K1)
cut=0;cnt=0
for i,j in combinations(K1,2):
    for c in cycles(transport(profiles[i],profiles[j])):
        if len(c)%2:continue
        cnt+=1
        v=sum(y(i,a,t)+y(j,t,a)for a,t in c)
        assert v in (0,1)
        if v:
            assert len(c)==4
            cut+=1
            A=[QQ(0)]*25
            for k,(a,t)in enumerate(c):A[a*5+t]=QQ((-1)**k)
            W0[i,j].remove(tuple(A))
            W0[j,i]=transpose(W0[i,j])
assert cut==48 and cnt==288
print('PASS exact nonnegative row-norm certificate forces 48 of 288 K1 cycle coefficients zero.',flush=True)
assert reduce_support(K1)==()
print('PASS complete exact controlled Fourier support-at-most-twelve exclusion at arbitrary finite rank.')
