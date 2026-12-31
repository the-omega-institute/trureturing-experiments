#!/usr/bin/env python3
"""Exact controls of the categorical semigroup -> PSD/EDM lattice embedding."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import gcd, lcm
from random import Random

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mv(A,x):
    return tuple(dot(a,x) for a in A)

def rank(A):
    a=[list(map(F,row)) for row in A]
    r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None: continue
        a[r],a[k]=a[k],a[r]
        scale=a[r][j]
        a[r]=[x/scale for x in a[r]]
        for i in range(r+1,len(a)):
            if a[i][j]:
                t=a[i][j]
                a[i]=[x-t*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a): break
    return r

def denominator(values):
    return lcm(*(F(x).denominator for x in values))

def flatten(G):
    return (x for row in G for x in row)

def construct(A,w,b,x,check_rank=False):
    m,n=len(A),len(A[0])
    assert len(x)==n and mv(A,x)==tuple(b)
    c=tuple(sum(w[a]*A[a][i] for a in range(m)) for i in range(n))
    assert min(c)>=1
    H=2*dot(w,b)
    N=2*n+m+1
    P=2*n
    Q=lambda a: 2*n+1+a
    # Explicit all-entry reconstruction from matching slots.
    z=[v-H for v in x]
    G=[[0]*N for _ in range(N)]
    E={}
    def put(i,j,v,observe=True):
        G[i][j]=G[j][i]=v
        if observe:
            key=(min(i,j),max(i,j))
            assert key not in E or E[key]==v
            E[key]=v
    for i in range(n):
        for j in range(i,n):
            put(i,j,H*int(i==j))
            put(n+i,n+j,H*int(i==j))
        for j in range(n):
            put(i,n+j,z[i] if i==j else 0,i!=j)
        put(P,i,H)
        put(P,n+i,z[i],False)
    put(P,P,n*H)
    for a in range(m):
        for i in range(n):
            put(Q(a),n+i,H*A[a][i])
            put(Q(a),i,A[a][i]*z[i],False)
        for d in range(a,m):
            put(Q(a),Q(d),H*dot(A[a],A[d]))
        put(P,Q(a),b[a]-H*sum(A[a]))
    # Independent exact linear-sum certificate: G = L B L^T.
    # Compute all entries directly by sparse integer row sums.
    L=[{i:1} for i in range(2*n)]
    L.append({i:1 for i in range(n)})
    L.extend({n+i:A[a][i] for i in range(n) if A[a][i]} for a in range(m))
    B=lambda i,j: H if i==j else z[min(i,j)] if abs(i-j)==n else 0
    for i in range(N):
        for j in range(i,N):
            assert G[i][j]==sum(s*t*B(k,l) for k,s in L[i].items() for l,t in L[j].items())
    # Actual mask independent of x, and left inverse from observed data.
    assert all(E.get((i,i))==G[i][i] for i in range(N))
    for a in range(m):
        assert E[min(P,Q(a)),max(P,Q(a))]+H*sum(A[a])==b[a]
    assert tuple(G[i][n+i]+H for i in range(n))==tuple(x)
    assert all((i,n+i) not in E for i in range(n))
    # Exact PSD iff all block eigenvalues nonnegative (L contains identity).
    psd=all(v>=0 and 2*H-v>=0 for v in x) and H>=0
    assert psd==(min(x)>=0)
    r=sum(int(v!=0)+int(2*H-v!=0) for v in x)
    if psd:
        assert r==(n+sum(v>0 for v in x) if H>0 else 0)
        if check_rank:
            assert rank(G)==r
    # Every diagonal is even for integral b. EDM of Gram G/2; exact affine inverse.
    diag=[F(G[i][i],2) if isinstance(G[i][i],int) else F(G[i][i])/2 for i in range(N)]
    D=[[F(0)]*(N+1) for _ in range(N+1)]
    for i in range(N):
        D[i+1][0]=D[0][i+1]=diag[i]
        for j in range(N):
            D[i+1][j+1]=diag[i]+diag[j]-G[i][j]
            assert D[i+1][j+1]==D[j+1][i+1] or j>i
            assert diag[i]+diag[j]-D[i+1][j+1]==G[i][j]
    ED={(0,i+1):diag[i] for i in range(N)}
    ED.update({(i+1,j+1):D[i+1][j+1] for i,j in E if i!=j})
    if all(F(v).denominator==1 for v in b):
        assert denominator(E.values())==1==denominator(ED.values())
        assert denominator(x)==denominator(flatten(G))==denominator(flatten(D))
    return G,E,D,ED,r

def add(A,B):
    if isinstance(A,dict):
        assert A.keys()==B.keys()
        return {k:v+B[k] for k,v in A.items()}
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]

def scale(A,k):
    if isinstance(A,dict): return {i:k*v for i,v in A.items()}
    return [[k*v for v in row] for row in A]

# Actual protected cyclic categorical carriers.
def cyclic(q):
    cells=[(i,k,v) for i in range(2) for k in range(q) for v in (1,0)]
    labels=[[(i,k) for i in range(2) for k in range(q)],
            [(i,k) for i in range(2) for k in range(q)], [0,1]]
    own=lambda ch,p: (p[0],p[1]) if ch==0 else (p[0],(p[1]+(p[2]==0))%q) if ch==1 else (0 if (p[0]==0 and p[2]) or p==(1,0,0) else 1)
    A=[tuple(int(own(ch,p)==a) for p in cells) for ch,ls in enumerate(labels) for a in ls]
    w=[1]*(2*q)+[0]*(2*q+2)
    b=tuple([1]*q+[0]*q+[1]*q+[0]*q+[1,q-1])
    return A,w,b,cells

modcases=0
for q in range(2,9):
    A,w,b,cells=cyclic(q)
    # Exact signed lattice witness: proves b is a normalization hole, not merely outside lattice.
    signed=tuple((0 if v else 1) if i==0 else (-1 if v else 1) for i,k,v in cells)
    assert mv(A,signed)==b
    sg=construct(A,w,b,signed)
    assert sg[0][0][0]==2*q
    first=None
    for k in range(1,2*q+1):
        x=tuple((F(k,q) if v else k-F(k,q)) if i==0 else F(0) for i,j,v in cells)
        d=tuple(k*v for v in b)
        assert mv(A,x)==d
        g,e,dmat,ed,r=construct(A,w,d,x,check_rank=(q<=3 and k in (1,q)))
        assert r==6*q
        assert denominator(x)==q//gcd(k,q)
        assert (denominator(flatten(g))==1)==(k%q==0)
        if k==1: first=(g,e,dmat,ed)
        else:
            for M,base in zip((g,e,dmat,ed),first):
                assert M==scale(base,k)
        modcases+=1

# Actual 2x2 row-column margins, all cells integral.  Four-cycle Markov move.
A=((1,1,0,0),(0,0,1,1),(1,0,1,0),(0,1,0,1))
w=(1,1,0,0); b=(2,2,2,2)
fiber=[x for x in product(range(3),repeat=4) if mv(A,x)==b]
assert set(fiber)=={(0,2,2,0),(1,1,1,1),(2,0,0,2)}
matrices=[]
for x in sorted(fiber):
    rec=construct(A,w,b,x,True)
    matrices.append(rec)
assert [v[4] for v in matrices]==[6,8,6]
assert len({repr(v[1]) for v in matrices})==1
for a,d in zip(matrices,matrices[1:]):
    h=tuple(d[0][i][4+i]-a[0][i][4+i] for i in range(4))
    assert h==(1,-1,-1,1) and mv(A,h)==(0,0,0,0)
    assert gcd(*h)==1

# Generic signed integer configurations with strict positive grading, arbitrary b.
rng=Random(230491)
cases=addcases=ranks=holes=0
for _ in range(28):
    n=rng.randint(2,5); m=rng.randint(2,4)
    A=[tuple(rng.randint(1,4) for i in range(n))]
    A.extend(tuple(rng.randint(-3,3) for i in range(n)) for a in range(m-1))
    w=(1,)+(0,)*(m-1)
    fibers=defaultdict(list)
    for x in product(range(3),repeat=n):
        if sum(x)<=3:
            fibers[mv(A,x)].append(x)
    for b,vs in fibers.items():
        reference=None
        for x in vs:
            g,e,d,ed,r=construct(A,w,b,x,check_rank=(ranks<30))
            if ranks<30:ranks+=1
            if reference:
                assert reference==(e,ed)
            else: reference=(e,ed)
            cases+=1
    for __ in range(10):
        x=tuple(rng.randint(0,2) for i in range(n))
        y=tuple(rng.randint(0,2) for i in range(n))
        a=construct(A,w,mv(A,x),x)
        d=construct(A,w,mv(A,y),y)
        z=tuple(v+t for v,t in zip(x,y))
        c=construct(A,w,mv(A,z),z)
        for M,N,P in zip(a[:4],d[:4],c[:4]):
            assert add(M,N)==P
        addcases+=1
print("PASS: actual cyclic modular dilations",modcases,"(+ 7 signed lattice witnesses);")
print("2x2 all 3 integer fibers/rank strata/primitive Markov move;")
print("generic signed A exact fibers",cases,", additive comparisons",addcases,", extra exact ranks",ranks)
