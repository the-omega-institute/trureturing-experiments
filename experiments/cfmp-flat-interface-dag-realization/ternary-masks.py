#!/usr/bin/env python3
"""Exact ternary graphic-comparison masks, FL determinant, and Ferrers counts."""
import itertools as it
from fractions import Fraction as Q
from math import comb,factorial
from functools import lru_cache
from collections import deque
import sympy as S

@lru_cache(None)
def stir(n,k):
    if n==0:return int(k==0)
    if k<=0:return 0
    return stir(n-1,k-1)+k*stir(n-1,k)
def fall(z,r):
    out=1
    for j in range(r):out*=z-j
    return out
def chrom(a,b,z):
    return sum(stir(a,r)*fall(z,r)*(z-r)**b for r in range(a+1))
def binary_count(p,q):
    return sum(factorial(k)**2*stir(p+1,k+1)*stir(q+1,k+1) for k in range(min(p,q)+1))
def ternary_count(p,q):
    return sum(comb(p,a)*comb(q,b)*factorial(k)**2*stir(p-a,k)*stir(q-b,k)*(-1)**(a+b)*chrom(a,b,-1-k)
               for a in range(p+1) for b in range(q+1) for k in range(min(p-a,q-b)+1))
def sign(x):return (x>0)-(x<0)
def weak_orders(n):
    if n==0:
        yield []
    else:
        for x in weak_orders(n-1):
            for k in range(len(x)):
                yield [b+[n-1] if i==k else b for i,b in enumerate(x)]
            for k in range(len(x)+1):
                yield x[:k]+[[n-1]]+x[k:]
def weak_masks(p,q):
    s=set()
    for blocks in weak_orders(p+q):
        r=[0]*(p+q)
        for k,B in enumerate(blocks):
            for i in B:r[i]=k
        s.add(tuple(sign(r[i]-r[p+j]) for i in range(p) for j in range(q)))
    return s

def witness(M,p,q):
    # -1 ordinary (row<col), 0 boundary, +1 strict-flat
    parent=list(range(p+q))
    def root(x):
        while parent[x]!=x:x=parent[x]
        return x
    for i in range(p):
        for j in range(q):
            if M[i*q+j]==0:parent[root(i)]=root(p+j)
    comps=set(root(i) for i in range(p+q))
    A={i:set() for i in comps}
    for i in range(p):
        for j in range(q):
            t=M[i*q+j]
            if not t:continue
            a,b=root(i),root(p+j)
            if t>0:a,b=b,a
            if a==b:return None
            A[a].add(b)
    deg={a:0 for a in A}
    for v in A.values():
        for j in v:deg[j]+=1
    s=deque(sorted(a for a in A if deg[a]==0));r={}
    while s:
        a=s.popleft();r[a]=len(r)
        for j in sorted(A[a]):
            deg[j]-=1
            if deg[j]==0:s.append(j)
    if len(r)!=len(A):return None
    return [r[root(i)] for i in range(p+q)],len(comps)

def checker(M,p,q):
    return any(M[i*q+j]==M[k*q+l] and M[i*q+l]==M[k*q+j] and M[i*q+j]!=M[i*q+l]
               for i,k in it.combinations(range(p),2) for j,l in it.combinations(range(q),2))

tern=0;real=0;gram=0;rankchecks=0;binpanel=0
for p in range(1,4):
    for q in range(1,4):
        weak=weak_masks(p,q)
        N=0;Nbin=0
        for M in it.product([-1,0,1],repeat=p*q):
            result=witness(M,p,q);tern+=1
            assert (result is not None)==(M in weak)
            if 0 not in M:
                assert (result is not None)==(not checker(M,p,q))
                if result is not None:Nbin+=1
            if result is None:continue
            r,c=result;N+=1;real+=1
            # Rational physical witness near a true finite positive boundary:
            # sinh(L_X/2)=2*t^r_i, sinh(L_Y/2)=2*t^(-r_j),
            # cosh L_Z=4, base cosh axial=9.  All local length Grams exact rational.
            t=Q(101,100)
            for i in range(p):
                for j in range(q):
                    u=2*t**r[i];v=2*t**(-r[p+j]);w=Q(4)
                    a=1+2*u*u;f=1+2*v*v
                    det=(1+a)*(1+f)*((a-1)*(f-1)-4*w*w)
                    assert a>1 and f>1 and sign(det)==M[i*q+j]
                    assert sign(u*v-w)==M[i*q+j]
                    gram+=1
            if real%13==0:
                eq=[]
                for i in range(p):
                    for j in range(q):
                        if M[i*q+j]==0:
                            x=[0]*(p+q);x[i]=1;x[p+j]=-1;eq.append(x)
                rank=S.Matrix(eq).rank() if eq else 0
                assert rank==p+q-c
                rankchecks+=1
        assert N==len(weak)==ternary_count(p,q)
        assert Nbin==binary_count(p,q)
# Larger exact strict checkerboard vs contracted comparison DAG panels.
for p,q in [(3,4),(4,3),(4,4)]:
    N=0
    for M in it.product([-1,1],repeat=p*q):
        ok=witness(M,p,q) is not None
        assert ok==(not checker(M,p,q))
        N+=ok;binpanel+=1
    assert N==binary_count(p,q)
# Independent symbolic FL Gram determinant with arbitrary cosh axes and transverse.
a,f,w=S.symbols('a f w')
G=S.Matrix([[1,-a,-w,-w],[-a,1,-w,-w],[-w,-w,1,-f],[-w,-w,-f,1]])
assert S.factor(G.det()-(1+a)*(1+f)*((a-1)*(f-1)-4*w*w))==0
print("PASS",tern,"ternary masks;",real,"actual feasible comparison patterns;",gram,"exact rational physical determinant signs;",rankchecks,"equality-codimension ranks;",binpanel,"larger strict Checkerboard/Ferrers panels")
print("p=2,q=3:",binary_count(2,3),"strict;",ternary_count(2,3),"ternary including walls")
