#!/usr/bin/env python3
"""Independent exact arithmetic checks for the RT two-contact rank proof."""
from fractions import Fraction as F
from random import Random
from collections import Counter
from itertools import product

rng=Random(20261229)
def tr(A):return list(map(list,zip(*A)))
def mm(A,B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))),F(0))
             for j in range(len(B[0]))] for i in range(len(A))]
def diag(a):return [[x if i==j else F(0) for j in range(len(a))] for i,x in enumerate(a)]
def sub(A,B):return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(A,a):return [[a*x for x in row] for row in A]
def rank(A):
    A=[row[:] for row in A];m=len(A);n=len(A[0]);r=0
    for j in range(n):
        k=next((k for k in range(r,m) if A[k][j]),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k]; piv=A[r][j]
        A[r]=[x/piv for x in A[r]]
        for k in range(r+1,m):
            v=A[k][j]
            if v:A[k]=[x-v*y for x,y in zip(A[k],A[r])]
        r+=1
        if r==m:return r
    return r
def delta(m):
    return [[F(int(i==j)-int(i+1==j)) for j in range(m)] for i in range(m)]
def inv_delta(m):
    return [[F(j>=i) for j in range(m)] for i in range(m)]
def Z(A):
    return all(not x for row in A for x in row)

counts=Counter()
# Identities deliberately tested without relying on feasible optimal contact
# construction: the algebra is valid on the entire stated parameter domain.
for m in range(1,10):
 for trial in range(36):
    sizes=[rng.randrange(1,5) for _ in range(m)]
    group=[g for g,b in enumerate(sizes) for _ in range(b)]
    n=len(group); k=rng.randrange(2,9)
    ns=[rng.randrange(k,2*k+3) if sizes[g]>1 else rng.randrange(1,2*k+3) for g in group]
    h=[];x=F(1)
    for _ in range(n):
        x+=F(rng.randrange(1,8),rng.randrange(2,10));h.append(x)
    P=[];x=F(1)
    for _ in range(m):
        x+=F(rng.randrange(1,9),rng.randrange(2,10));P.append(x)
    P=P[::-1]
    d=[F(min(ns[group.index(g)],k),k) for g in range(m)]
    Hbar=[[d[i]*P[i] if i==j else P[max(i,j)] for j in range(m)]for i in range(m)]
    E=[[F(g==j) for j in range(m)]for g in group]
    H=mm(mm(E,Hbar),tr(E))
    assert rank(H)==rank(Hbar)
    D=diag([h[i]/ns[i] for i in range(n)])
    Di=diag([F(ns[i],1)/h[i] for i in range(n)])
    L=scale(mm(mm(Di,H),Di),F(k))
    N=[[h[i]/h[j]*L[i][j] for j in range(n)] for i in range(n)]
    pi=[F(ns[i])*P[group[i]]/h[i]**2 for i in range(n)]
    for i,j in product(range(n),repeat=2):
        cost=F(ns[i]*(min(ns[i],k) if i==j else k))
        assert N[i][j]<=pi[j]*cost
        if i<=j:assert N[i][j]==pi[j]*cost
        counts['route_inequalities']+=1
    t=F(rng.randrange(1,9),10)
    S=[[F(0) for _ in range(n)]for _ in range(n)]
    for i in range(n):
        S[i][i]=F(1)+F(rng.randrange(10),9)
        for j in range(i+1,n):
            val=t*h[j]/h[i]
            if group[i]==group[j]:val+=F(rng.randrange(6),7)
            S[i][j]=S[j][i]=val
    K=mm(mm(Di,sub(S,[[F(1)]*n for _ in range(n)])),Di)
    Kbar=mm(mm(tr(E),K),E)
    a=[sum(F(ns[i])/h[i]**2 for i in range(n) if group[i]==g)for g in range(m)]
    b=[sum(F(ns[i])/h[i] for i in range(n) if group[i]==g)for g in range(m)]
    c=[sum(ns[i] for i in range(n) if group[i]==g)for g in range(m)]
    for g in range(m):
        for j in range(g+1,m):
            assert Kbar[g][j]==t*a[g]*c[j]-b[g]*b[j]
            assert c[g]/b[g]<c[j]/b[j]
            counts['compressed_offdiagonal']+=1
    de=delta(m);di=inv_delta(m)
    G=mm(mm(de,Hbar),tr(de))
    R=mm(mm(tr(di),Kbar),di)
    for i,j in product(range(m),repeat=2):
        if i==j:
            want=d[i]*P[i] if i==m-1 else d[i]*P[i]-(2-d[i+1])*P[i+1]
        elif abs(i-j)==1:
            u=max(i,j);want=(1-d[u])*P[u]
        else:want=0
        assert G[i][j]==want
        assert R[i][j]==sum(Kbar[u][v] for u in range(i+1) for v in range(j+1))
        counts['tridiagonal_cumulative_cells']+=1
    for i in range(m):
        for v in range(i+1,m):
            assert R[i][v]-R[i][v-1]==t*sum(a[:i+1])*c[v]-sum(b[:i+1])*b[v]
            counts['row_difference']+=1
    for i in range(m-2):assert any(R[i])
    # Independent shorter rank proof: compressed S scaled by reciprocal a.
    Sbar=mm(mm(tr(E),mm(mm(Di,S),Di)),E)
    sk=mm(mm(diag([1/v for v in a]),Sbar),diag([1/v for v in a]))
    for i in range(m):
        assert sk[i][i]>t*F(c[i])/a[i]
        for j in range(i+1,m):assert sk[i][j]==t*F(c[j])/a[j]
    sd=mm(mm(de,sk),tr(de))
    for i,j in product(range(m),repeat=2):
        if abs(i-j)>=2:assert sd[i][j]==0
        if j==i+1:assert sd[i][j]==t*F(c[j])/a[j]-sk[j][j]<0
        counts['independent_tridiagonal_cells']+=1
    assert rank(sk)>=m-1 and rank(Kbar)>=m-2
    counts['random_gauge_panels']+=1
# Actual #1437 optimum, using exact rational S=J+vv^T without radicals.
X=F(1001,1000);A2=(X-1)/(2*X**2+4);beta=2*X+3/X
n=[2,1,3];k=2;h=[F(1),X,X*X];t=(1+A2)/X**2
v=[F(1),-beta,F(1)]
S=[[1+A2*a*b for b in v]for a in v]
W3=F(1);W2=6*X**2/(3-2*X**2);W1=W2*(6*X**2+3)/4
T=[[W1,W2*X,X**2],[W2*X,W2/2,X],[X**2,X,1]]
L=[[2*n[i]*n[j]*T[i][j]for j in range(3)]for i in range(3)]
D=diag([h[i]/n[i]for i in range(3)]);Di=diag([F(n[i])/h[i]for i in range(3)])
H=scale(mm(mm(D,L),D),F(1,k))
K=mm(mm(Di,sub(S,[[F(1)]*3 for _ in range(3)])),Di)
assert Z(mm(K,H))
assert rank(H)==2 and rank(K)==1
de=delta(3);di=inv_delta(3)
G=mm(mm(de,H),tr(de));R=mm(mm(tr(di),K),di)
assert Z(mm(G,R)) and rank(G)==2
assert all(H[i][j]>=0 for i,j in product(range(3),repeat=2))
assert G[1][2]==0 # last label is full rank
counts['actual_source_root_controls']+=1
# Independent planar nonnegative Gram-factor existence check: rotate random
# nonnegative rational row vectors by a rational orthogonal matrix, then
# choose an extremal ray based only on exact determinants and dot products.
for trial in range(350):
    rows=[(F(rng.randrange(11)),F(rng.randrange(11))) for _ in range(rng.randrange(2,24))]
    rows=[u for u in rows if u!=(0,0)]
    if not rows:continue
    # fixed rational rotation, sometimes reflected
    rot=[[F(3,5),F(-4,5)],[F(4,5),F(3,5)]]
    r=[tuple(sum(u[j]*rot[j][i] for j in range(2)) for i in range(2))for u in rows]
    cross=lambda u,v:u[0]*v[1]-u[1]*v[0]
    dot=lambda u,v:u[0]*v[0]+u[1]*v[1]
    e=next(u for u in r if all(cross(u,v)>=0 for v in r))
    c=[(dot(e,u),cross(e,u))for u in r]
    assert all(x>=0 and y>=0 for x,y in c)
    d=dot(e,e)
    for i,j in product(range(len(r)),repeat=2):
        assert dot(r[i],r[j])*d==dot(c[i],c[j])
        counts['planar_gram_pairs']+=1
    counts['planar_panels']+=1
print(dict(counts))
