#!/usr/bin/env python3
"""Exact rational and outward dyadic interval controls for the all-state MIC.
No floating-point arithmetic; analytical proof treats every d and real p."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial,isqrt
from random import Random

def parameters(d):
    L=1<<(d+2)
    m=d*(d-1)//2
    e=Q(4,L)**m / ((1<<(d+1))*factorial(d)*d*d)
    return L,m,e

def matrix(d,p,e):
    return [[Q(1,d)+e*((b==i)-p[b]) for i in range(d)] for b in range(d)]

def det(A):
    A=[row[:] for row in A]; ans=Q(1); n=len(A)
    for k in range(n):
        piv=next((i for i in range(k,n) if A[i][k]),None)
        if piv is None:return Q(0)
        if piv!=k:A[k],A[piv]=A[piv],A[k];ans=-ans
        x=A[k][k];ans*=x
        for i in range(k+1,n):
            z=A[i][k]/x
            for j in range(k+1,n):A[i][j]-=z*A[k][j]
            A[i][k]=Q(0)
    return ans

rng=Random(217901)
def profiles(d):
    yield [Q(int(i==0)) for i in range(d)]
    yield [Q(1,d)]*d
    yield [Q(i+1,d*(d+1)//2) for i in range(d)]
    yield [Q(1,2),Q(1,2)]+[Q(0)]*(d-2)
    a=[rng.randrange(12) for i in range(d)]
    if not sum(a):a[0]=1
    yield [Q(x,sum(a)) for x in a]

# Outward-rounded closed real dyadic intervals [lo/S,hi/S].
S=1<<512
def rat(x):
    x=Q(x);a=x.numerator*S;b=x.denominator
    return (a//b, -((-a)//b))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    t=[a*b for a in x for b in y]
    return (min(t)//S,-((-max(t))//S))
def sqrt(x):
    assert x[0]>=0
    a=isqrt(x[0]*S);b=isqrt(x[1]*S)
    return a,b+int(b*b!=x[1]*S)
def cmul(x,y):
    return (sub(mul(x[0],y[0]),mul(x[1],y[1])),add(mul(x[0],y[1]),mul(x[1],y[0])))
def cadd(x,y):return (add(x[0],y[0]),add(x[1],y[1]))
def cneg(x):return (neg(x[0]),neg(x[1]))
def cpow(x,k):
    if k<0:x=(x[0],neg(x[1]));k=-k  # exact unit modulus
    z=(rat(1),rat(0))
    while k:
        if k&1:z=cmul(z,x)
        x=cmul(x,x);k//=2
    return z
def cscale(t,x):return (mul(t,x[0]),mul(t,x[1]))
def root(d):
    c,s=rat(0),rat(1) # pi/2
    for _ in range(d):
        c,s=sqrt(mul(add(rat(1),c),rat(Q(1,2)))),sqrt(mul(sub(rat(1),c),rat(Q(1,2))))
    return c,s
def cdet(A):
    d=len(A);ans=(rat(0),rat(0))
    for perm in permutations(range(d)):
        term=(rat(1),rat(0))
        for b,i in enumerate(perm):term=cmul(term,A[b][i])
        if sum(perm[i]>perm[j] for i in range(d) for j in range(i+1,d))%2:term=cneg(term)
        ans=cadd(ans,term)
    return ans
def nonzero(z):return any(lo>0 or hi<0 for lo,hi in z)

phase=bound=panels=literal=0
for d in range(2,97):
    L,m,e=parameters(d)
    diff=[(1<<i)-(1<<k) for i in range(d) for k in range(d) if i!=k]
    assert len(set(diff))==len(diff)==d*(d-1)
    assert len({x%L for x in diff})==len(diff)
    for delta in range(1,d):
        z=[((1<<i)-(1<<((i-delta)%d)))%L for i in range(d)]
        assert len(set(z))==d
        phase+=1
    D=Q(1,d)**d*Q(4,L)**m
    assert e>0 and e<Q(1,2*d)
    assert factorial(d)*d*e*Q(2,d)**(d-1)==D/4
    bound+=1
for d in range(2,17):
    L,m,e=parameters(d)
    for p in profiles(d):
        A=matrix(d,p,e)
        assert sum(p)==1 and min(p)>=0
        assert all(Q(1,d)-e<=v<=Q(1,d)+e for row in A for v in row)
        assert all(sum(A[b][i] for b in range(d))==1 for i in range(d))
        assert all(sum(A[b][i]*p[i] for i in range(d))==Q(1,d) for b in range(d))
        assert det(A)==e**(d-1)
        panels+=1
        if d>6:continue
        w=root(d)
        assert nonzero(cpow(w,1)) and not nonzero(cadd(cpow(w,L),(rat(-1),rat(0))))
        for delta in range(1,d):
            B=[]
            for b in range(d):
                row=[]
                for i in range(d):
                    k=(i-delta)%d
                    amp=sqrt(rat(A[b][i]*A[b][k]))
                    row.append(cscale(amp,cpow(w,b*((1<<i)-(1<<k)))))
                B.append(row)
            assert nonzero(cdet(B)),(d,p,delta)
            literal+=1
print(f"PASS {phase} cyclic phase panels; {bound} exact bound panels; {panels} rational state-weight determinants; {literal} literal off-diagonal complex determinant interval controls (512 bits, outward rounded).")
