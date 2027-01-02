"""Exact controlled-Fourier rank-ten obstruction via simultaneous Gram-product closure.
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
    N=A.nullspace()
    assert A.matmul(N.transpose()).is_zero_matrix
    assert N.shape[0]==A.shape[1]-A.rank()==N.rank()
    return N
def rbasis(A):
    R,p=A.rref()
    assert len(p)==A.rank()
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

def fully_empty(J,must_present=False):
    # Profiles allowed in J may be absent; identity-block elimination
    # forces a zero projection and hence every incident block zero.
    W={(i,j):W0[i,j]for i,j in product(J,repeat=2)}
    for rnd in range(12):
        if not J:return True
        old=sum(map(len,W.values()));W2={}
        for ii,i in enumerate(J):
            for j in J[ii:]:
                V=W[i,j]
                T=[r for k in J for r in prod_rows(W[i,k],W[k,j])]
                W2[i,j]=intersect(V,T)
                if i!=j:W2[j,i]=transpose(W2[i,j])
        dead=[i for i in J if not W2[i,i]]
        if must_present and dead:return True
        J=tuple(i for i in J if i not in dead)
        W={k:v for k,v in W2.items()if k[0]in J and k[1]in J}
        new=sum(map(len,W.values()))
        if not J:return True
        if old==new:return False
    return False

# Repeated-profile rank-ten reduction. Exact relative transport types.
ident=profiles[0]
types={}
for h in profiles:
    C=cycles(transport(ident,h))
    types[h]=tuple(sorted(len(c)for c in C if len(c)%2==0))
assert Counter(types.values())==Counter({():1,(2,2):10,(2,2,2,4,4):10,(4,4,4,4,4):2,(2,)*10:1})
for h,t in types.items():
    if t==(2,2):
        used={b for c in cycles(transport(ident,h))if len(c)%2==0 for a,b in c}
        assert len(used)==4
medium={h for h,t in types.items()if t==(2,2,2,4,4)}
canonical=(0,1,2,4,3)
assert medium=={tuple(a*(canonical[(pow(a,-1,5)*x+t)%5]-canonical[t])%5 for x in range(5))
               for a,t in product(range(1,5),range(5))}
# Check the exact five cycle variables and signs of the canonical medium
# pattern used in the column-isometry dimension obstruction.
C=[c for c in cycles(transport(ident,canonical))if len(c)%2==0]
M=[[0]*5 for _ in range(5)]
for i,c in enumerate(C,1):
    for k,(a,b)in enumerate(c):M[a][b]=i*(-1)**k
assert M==[[0,1,0,2,0],[-2,0,-1,3,4],[0,2,0,0,1],[0,-3,-2,0,5],[-1,-4,0,-5,0]]
print('PASS all 24 relative types and medium canonical column pattern.',flush=True)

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
# Compact cover: every orbit of ten allowed profiles is either contained
# in an action image of one of two fully emptied larger support sets,
# or is a residual representative checked directly.
big=[(0,1,2,3,5,7,9,10,11,15,17,18,20,21,22,23),
     (0,1,2,3,4,6,7,8,10,11,13,14,17,20,21,22)]
for J in big:
    assert fully_empty(J);print('fully emptied support',J,flush=True)

# Store exact orbit index for every 10-subset. NumPy is used only as a
# 24-bit mask lookup table; it does not participate in the proof algebra.
import numpy as np
powers=1<<np.array(sorted(actions),dtype=np.int64)
N=10;lookup=np.full(1<<24,-1,dtype=np.int16);reps=[]
for J in combinations(range(24),N):
    m=mask(J)
    if lookup[m]>=0:continue
    images=powers[:,J].sum(axis=1)
    lookup[images]=len(reps);reps.append(J)
assert (lookup>=0).sum()==comb(24,N)==1961256 and len(reps)==4366
covered={int(lookup[mask(J)])for K in big for J in combinations(K,N)}
assert len(covered)==4232 and -1 not in covered
residual=0
for i,J in enumerate(reps):
    if i in covered:continue
    assert fully_empty(J,must_present=True),J
    residual+=1;covered.add(i)
    if residual%20==0:print('residual orbits verified',residual,flush=True)
assert residual==134 and len(covered)==len(reps)
print('PASS 4366 exact support orbits, covering all 1961256 ten-subsets; ten distinct nonzero profiles impossible at any rank.')
