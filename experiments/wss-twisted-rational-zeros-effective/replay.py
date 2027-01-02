#!/usr/bin/env python3
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
import sympy as sp
X=sp.symbols("X")
# Rational exponent equality |lambda|^(m/q)=r iff |lambda|^m=r^q.
count=0
for q in range(1,31):
    for m in range(-36,37):
        if gcd(m,q)!=1: continue
        a=Q(m,q)
        assert (Q(2)**m==Q(4)**q)==(a==2)
        assert (Q(3)**m==Q(1,9)**q)==(a==-2)
        # sqrt(2): square both sides to avoid representing irrational magnitude.
        assert (Q(2)**(2*m)==Q(2)**q)==(a==Q(1,2))
        # Same torsion class n^2*2^n+n*(-2)^n.
        assert (abs(a*a)==abs(a))==(a in (-1,0,1))
        count+=4
# Grouping exact torsion degeneration: ordinary H(m)=1-(-1)^m+2^m-(-2)^m.
# Every even-index zero is nonprimitive because both class sums vanish.
def primitive(terms):
    if sum(terms)!=0:return False
    return all(sum(terms[i] for i in J)!=0
               for k in range(1,len(terms))
               for J in combinations(range(len(terms)),k))
zero=0
for m in range(-32,33):
    terms=[Q(1),-Q(-1)**m,Q(2)**m,-Q(-2)**m]
    assert (sum(terms)==0)==(m%2==0)
    if sum(terms)==0:
        assert sum(terms[:2])==sum(terms[2:])==0
        assert not primitive(terms)
        zero+=1
# Cross-class primitive isolated zero: H(m)=1+(-1)^m-2^(m-1).
prim=[]
for m in range(-32,33):
    terms=[Q(1),Q(-1)**m,-Q(2)**(m-1)]
    assert (sum(terms)==0)==(m==2)
    if primitive(terms): prim.append(m)
assert prim==[2]
# Algebraic polynomial identity on all-Q torsion class; finite case lacks it.
for t in range(-5,6):
    a=Q(t,7)
    assert a*a-a*a==0
assert sp.Poly(X**2-X**2,X).is_zero
assert not sp.Poly(X**2-X,X).is_zero
# Exact phase enumeration in Q(zeta_6) (field element polynomial mod X²-X+1):
# three equal coefficients have a minimal phase-zero relation 1+zeta²+zeta⁴=0.
poly=sp.Poly(X**2-X+1,X)
z=[sp.rem(X**k,poly.as_expr(),X) for k in range(6)]
assert sp.rem(1+z[2]+z[4],poly.as_expr(),X)==0
assert all(sp.rem(u+v,poly.as_expr(),X)!=0 for u,v in combinations([1,z[2],z[4]],2))
# Norm conversion in Q(sqrt2), literal product integer LRS:
# H(n)=sqrt2*2^n-4, D=1; Norm=16-2*4^n.
for n in range(20):
    v=sp.expand((sp.sqrt(2)*2**n-4)*(-sp.sqrt(2)*2**n-4))
    assert v==16-2*4**n and bool(v.is_Integer)
print(f"PASS {count} rational-power/phase comparisons, {zero} recurrent nonprimitive zeros, {prim} isolated primitive cross zero, cyclotomic and norm controls")
