#!/usr/bin/env python3
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from itertools import product
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    a,b=x;c,d=y;return a*c-b*d,a*d+b*c
def div(x,y):
    a,b=x;c,d=y;s=c*c+d*d
    return Q(a*c+b*d,s),Q(b*c-a*d,s)
def scale(x,c):return x[0]*c,x[1]*c
def prodg(xs):
    q=(1,0)
    for x in xs:q=mul(q,x)
    return q
@lru_cache(None)
def F(A,B):return prodg(product(range(1,A+1),range(1,B+1)))
def fact(C,D):return factorial(C)**D*factorial(D)**C
@lru_cache(None)
def raw(A,B,C,D):
    return div(prodg(product(range(A-C+1,A+1),range(B-D+1,B+1))),F(C,D))
@lru_cache(None)
def norm(A,B,C,D):
    return scale(mul(raw(A,B,C,D),F(C,D)),Q(1,fact(C,D)))
def acoeff(A,B,C,D):
    Y=range(B-D+1,B+1)
    out=sub(prodg((A+1,y) for y in Y),prodg((A-C+1,y) for y in Y))
    return scale(out,Q(1,C**D*factorial(D)))
def bcoeff(A,B,C,D):
    X=range(A-C+1,A+1)
    out=sub(prodg((x,B+1) for x in X),prodg((x,B-D+1) for x in X))
    return scale(out,Q(1,D**C*factorial(C)))
def strip(a,u,v):
    if u<=v:return prodg(product(range(1,a+1),range(u+1,v+1)))
    return div((1,0),strip(a,v,u))
def complement_factor(A,B,C,D):
    return scale(div(mul(strip(C,D,B),strip(A,B-D,D)),strip(A-C,B-D,B)),Q(fact(A-C,B-D),fact(C,D)))
def symmetric(A,B,C,D):
    return div(mul(raw(A,B,C,D),mul(F(C,D),F(C,D))),mul(F(C,B),F(A,D)))
def telescoping_diff(u,v):
    ans=(0,0)
    for j in range(len(u)):
        ans=add(ans,mul(sub(u[j],v[j]),mul(prodg(u[:j]),prodg(v[j+1:]))))
    return ans
ca=cb=comp=sym=divdiff=boundary=0
for A,B in product(range(1,9),repeat=2):
 for C,D in product(range(A+1),range(B+1)):
    q=norm(A,B,C,D)
    assert q==scale(prodg(product(range(A-C+1,A+1),range(B-D+1,B+1))),Q(1,fact(C,D)))
    if C==0 or D==0:
        assert q==(1,0);boundary+=1
    if C and D:
        K=acoeff(A,B,C,D)
        assert norm(A+1,B,C,D)==add(q,mul(K,norm(A,B,C-1,D)))
        ca+=1
        L=bcoeff(A,B,C,D)
        assert norm(A,B+1,C,D)==add(q,mul(L,norm(A,B,C,D-1)))
        cb+=1
        if D==1:assert K==(1,0)
        if C==1:assert L==(0,1)
        ys=range(B-D+1,B+1);xs=range(A-C+1,A+1)
        u=[(A+1,y) for y in ys];v=[(A-C+1,y) for y in ys]
        assert sub(prodg(u),prodg(v))==telescoping_diff(u,v)
        u=[(x,B+1) for x in xs];v=[(x,B-D+1) for x in xs]
        assert sub(prodg(u),prodg(v))==telescoping_diff(u,v)
        divdiff+=2
    assert q==mul(complement_factor(A,B,C,D),norm(A,B,A-C,B-D));comp+=1
    assert symmetric(A,B,C,D)==symmetric(A,B,A-C,B-D);sym+=1
# Degree-(D-1) leading term via exact forward differences, independently from formulas.
degree=0
for B in range(2,8):
 for D in range(2,B+1):
  for C in range(1,6):
    Y=range(B-D+1,B+1)
    vals=[sub(prodg((A+1,y) for y in Y),prodg((A-C+1,y) for y in Y)) for A in range(C,C+D+2)]
    for j in range(D-1):vals=[sub(vals[i+1],vals[i]) for i in range(len(vals)-1)]
    assert all(v==(factorial(D)*C,0) for v in vals)
    assert factorial(D)*C>0
    degree+=1
print(dict(A_Pascal=ca,B_Pascal=cb,divided_difference=divdiff,complements=comp,symmetric= sym,boundary=boundary,nonconstant_degree=degree))
print("RESULT PASS")
