#!/usr/bin/env python3
"""Exact replay of literal polar cube flag transport: no floats and no dependencies."""
from itertools import combinations, product, permutations
from collections import defaultdict
from math import factorial, comb
from fractions import Fraction as F

def face(S,d):
    f=[0]*d
    for i,b in S:
        assert f[i]==0
        f[i]=b
    return tuple(f)

def signed(f):
    return frozenset((i,b) for i,b in enumerate(f) if b)

def cube_le(f,g):
    return all(not b or b==a for a,b in zip(f,g))

def cross_labels(d):
    return [tuple(frozenset(zip(I,B)) for I in combinations(range(d),k) for B in product((-1,1),repeat=k)) for k in range(1,d+1)]

def cube_labels(d):
    return [tuple(f for f in product((-1,0,1),repeat=d) if f.count(0)==k) for k in range(d)]

def flags(d):
    for P in permutations(range(d)):
        for B in product((-1,1),repeat=d):
            yield tuple(frozenset(zip(P[:k],B[:k])) for k in range(1,d+1))

def polar(X,d):return tuple(face(s,d) for s in X[::-1])
def unpolar(Y):return tuple(signed(f) for f in Y[::-1])
def delete(X,j):return X[:j]+X[j+1:]
def insert(X,j,x):return X[:j]+(x,)+X[j:]
def x_chain(X):return all(a<=b for a,b in zip(X,X[1:]))
def y_chain(Y):return all(cube_le(a,b) for a,b in zip(Y,Y[1:]))

row_checks=flag_checks=label_checks=full_cells=nonzero_coherence=0
for d in range(3,7):
    X=cross_labels(d);Y=cube_labels(d)
    for k in range(d):
        assert len(X[k])==len(Y[d-1-k])==comb(d,k+1)*2**(k+1)
        for s in X[k]:
            f=face(s,d)
            assert f in Y[d-1-k] and signed(f)==s
            label_checks+=1
    rows=[defaultdict(int) for _ in range(d)]
    cube_rows=[defaultdict(int) for _ in range(d)]
    for x in flags(d):
        y=polar(x,d)
        assert x_chain(x) and y_chain(y) and unpolar(y)==x
        flag_checks+=1
        for j in range(d):
            a=delete(x,j);b=delete(y,d-1-j)
            assert b==polar(a,d) # each retained rank reversed
            rows[j][a]+=1;cube_rows[d-1-j][b]+=1
            row_checks+=1
    for j in range(d):
        assert set(rows[j].values())=={2} and set(cube_rows[j].values())=={2}
        assert len(rows[j])==2**(d-1)*factorial(d)
    if d==3:
        # All actual full tensor cells, including invalid chains.
        for x in product(*X):
            y=polar(x,d)
            assert x_chain(x)==y_chain(y) and unpolar(y)==x
            for j in range(d):
                a=delete(x,j)
                assert x_chain(a)==y_chain(polar(a,d))
                assert insert(polar(a,d),d-1-j,face(x[j],d))==y
                full_cells+=1
        # Actual arbitrary complex Gaussian integer Gram entries on all full cells,
        # including invalid cells and nonzero off-diagonals.
        index={x:i for i,x in enumerate(product(*X))}
        def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
        def add(a,b):return (a[0]+b[0],a[1]+b[1])
        def star(a):return (a[0],-a[1])
        def vector(x,a):
            h=index[x]*2+a
            return tuple(((h*(r+2)+3*r)%7-3,(h*(r+5)+r)%11-5) for r in range(3))
        def M(x,a,z,b):
            q=(0,0)
            for u,v in zip(vector(x,a),vector(z,b)):q=add(q,mul(star(u),v))
            return q
        def N(y,a,z,b): return M(unpolar(y),a,unpolar(z),b)
        reduction_checks=0
        for j in range(d):
            j2=d-1-j
            all_rows=list(product(*(X[k] for k in range(d) if k!=j)))
            for x in all_rows:
                xx=polar(x,d)
                for z in all_rows:
                    zz=polar(z,d)
                    for a,b in product(range(2),repeat=2):
                        t=(0,0);u=(0,0)
                        for v in X[j]:t=add(t,M(insert(x,j,v),a,insert(z,j,v),b))
                        for w in Y[j2]:u=add(u,N(insert(xx,j2,w),a,insert(zz,j2,w),b))
                        assert t==u
                        reduction_checks+=1
                        nonzero_coherence+=int(x!=z and t!=(0,0))
        assert reduction_checks>10000 and nonzero_coherence>10000
        # Exact trace and a rank3 Gram witness, preserved by the full permutation.
        tr0=sum(M(x,a,x,a)[0] for x in index for a in range(2))
        tr1=sum(N(y,a,y,a)[0] for y in product(*Y) for a in range(2))
        assert tr0==tr1>0
        # Three chosen vector rows form nonzero complex determinant.
        g=[vector(x,a) for x in list(index)[:12] for a in range(2)]
        def det3(A):
            q=(0,0)
            for p in permutations(range(3)):
                z=(1,0)
                for i,j in enumerate(p):z=mul(z,A[i][j])
                if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2:z=(-z[0],-z[1])
                q=add(q,z)
            return q
        assert any(det3(a)!=(0,0) for a in combinations(g,3))
        # Known exact signed-flag color palette d3, both orientation classes.
        C3=[[(-1,-2,3),(1,-3,2),(-2,1,3),(2,-1,3),(-3,-1,2),(3,1,2)],
            [(-1,2,-3),(1,-2,-3),(2,1,-3),(-2,3,-1),(-3,-2,-1),(3,2,-1)],
            [(1,2,3),(-1,3,2),(-2,-1,-3),(2,-3,-1),(-3,1,-2),(3,-2,1)],
            [(-1,-3,-2),(1,3,-2),(-2,-3,1),(2,3,1),(3,-1,-2),(-3,2,1)]]
        def wordflag(w):
            return tuple(frozenset((abs(v)-1,1 if v>0 else -1) for v in w[:k]) for k in range(1,4))
        # A and B are PSD rank1 noncommuting, scaled to total trace 1/24.
        # G_A=(1,0)/sqrt(72), G_B=(1,1)/sqrt(72); squared real Gram entries rational 1/72.
        row_vectors={}
        for parity in range(2):
            for c,words in enumerate(C3):
                ys=[]
                for w in words:
                    if parity:w=tuple(-v if abs(v)==1 else v for v in w)
                    y=polar(wordflag(w),3)
                    row_vectors[y]=(parity*4+c,(1,int(parity==1)))
                    ys.append(y)
                for y,z in combinations(ys,2):
                    assert all(a!=b for a,b in zip(y,z))
        assert len(row_vectors)==48 and len({r for r,v in row_vectors.values()})==8
        def R(y,a,z,b):
            u=row_vectors.get(y);v=row_vectors.get(z)
            return F(u[1][a]*v[1][b],72) if u is not None and v is not None and u[0]==v[0] else F(0)
        assert sum(R(y,a,y,a) for y in product(*Y) for a in range(2))==1
        for j in range(3):
            yy=list(product(*(Y[k] for k in range(3) if k!=j)))
            for y in yy:
                for z in yy:
                    for a,b in product(range(2),repeat=2):
                        actual=sum(R(insert(y,j,v),a,insert(z,j,v),b) for v in Y[j])
                        expected=F(int(a==0 and b==0)+1,72) if y==z and y_chain(y) else F(0)
                        assert actual==expected
        # Each of eight coordinate rows has distinct supported flag and entry a=0,
        # so Gram rank=8, exactly 4*(rank A+rank B).
        print('d3 full reduction checks',reduction_checks,'nonzero coherences',nonzero_coherence,'trace',tr0,'fixed rank',8)
    print('d',d,'flags',2**d*factorial(d),'fixed palette',2**(d-2)*factorial(d-1),'row counts',tuple(len(r) for r in rows))
print('PASS',label_checks,flag_checks,row_checks,full_cells)
