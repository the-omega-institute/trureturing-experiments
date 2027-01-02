#!/usr/bin/env python3
# Exact finite controls for the Sanna nondegenerate/irreducible-power reduction.
import sympy as sp
from itertools import product
from fractions import Fraction
X=sp.symbols("X")
f=sp.Poly(X**4-X**2-3,X)
g=sp.Poly(X**2-X-3,X)
assert f.is_irreducible and g.is_irreducible
assert sp.expand(g.as_expr().subs(X,X**2))==f.as_expr()
# g has valuations 0,1 at 3; f slopes 0,1/2.
assert g.eval(0)==-3 and g.nth(1)==-1 and g.nth(2)==1
assert f.eval(0)==-3 and f.nth(2)==-1 and f.nth(4)==1
count=actual=zero=surv=0
def sequence(poly,seed,N):
    d=poly.degree()
    a=list(seed)
    while len(a)<N:
        a.append(-sum(int(poly.nth(i))*a[len(a)-d+i] for i in range(d)))
    return a
def kills(poly,a):
    d=poly.degree()
    return all(sum(int(poly.nth(i))*a[n+i] for i in range(d+1))==0
               for n in range(len(a)-d))
for d in range(1,5):
    F=f**d
    seeds=[tuple((i==j) for i in range(4*d)) for j in range(4*d)]
    seeds += [tuple(((i+j*j+3*j*i)%7)-3 for i in range(4*d)) for j in range(12)]
    for seed in seeds:
        a=sequence(F,seed,16*d+8)
        assert kills(F,a)
        if not kills(f**(d-1),a):
            actual+=1
        for r in (0,1):
            b=a[r::2]
            assert kills(g**d,b)
            if all(v==0 for v in b):
                zero+=1
                assert kills(sp.Poly(1,X),b)
            else:
                surv+=1
                e=min(e for e in range(1,d+1) if kills(g**e,b))
                assert not kills(g**(e-1),b)
            count+=1
# Nondegenerate rational bases: for p=3 only constant survives as unit term.
bases=(1,3,6,12,15)
assert len(set(bases))==len(bases)
for a,b in product(bases,repeat=2):
    if a!=b:
        assert Fraction(a,b) not in (1,-1)
for n in range(1,50):
    assert sum(a**n for a in bases)%3==1
assert sum(a**0 for a in bases)%3==2
# At n=0 sum=5, still unit. Positive polynomial root-of-unity coefficient
# remains positive degree after every affine substitution.
for T in range(1,12):
    for r in range(T):
        for d in range(1,5):
            P=sp.Poly((r+T*X)**d+7,X)
            assert P.degree()==d and P.LC()==T**d
print(f"PASS {count} parity branches; {actual} full minimal seeds; {zero} zero, {surv} surviving; 264 affine root-of-unity polynomial controls")
