"""Exact arithmetic for native rotation of an integral quaternion instruction."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod
from pathlib import Path
from runpy import run_path


def verify():
    base = Path(__file__).resolve().parent
    ops = run_path(str(base/"six-native-order-response.py"))
    gate = run_path(str(base/"native-axis-frame.py"))["gate"]
    units, mul, conj = ops["H"], ops["mul"], ops["conjugate"]
    basis = tuple(tuple(Q(i==j) for j in range(4)) for i in range(4))
    def integral(vec):
        return all(Q(x).denominator==1 for x in vec)
    def hurwitz(vec):
        return integral(vec) or all(Q(x).denominator==2 for x in vec)
    transforms=set()
    for left,right in product(units,repeat=2):
        transforms.add(tuple(mul(mul(left,v),conj(right)) for v in basis))
    preserving=[M for M in transforms if all(integral(row) for row in M)]
    assert len(transforms)==288 and len(preserving)==96
    primes=(2,3,5,7,11,13)
    take=Counter()
    for signs in product((False,True),repeat=6):
        address=prod(p for p,t in zip(primes,signs) if t)
        matrix=tuple(gate(address,v) for v in basis)
        safe=matrix in preserving
        assert safe==(sum(signs[:3])%2==sum(signs[3:])%2)
        take[safe]+=1
    assert take=={True:32,False:32}
    inputs=[(m,n,r,s) for m in range(1,9) for n in range(1,9)
            for r in range(1,9) for s in range(1,9) if gcd(m,n)==gcd(r,s)==1]
    for m,n,r,s in inputs:
        A,B=(m,n,0,0),(r,0,s,0)
        forward,reverse=mul(A,B),mul(B,A)
        M=r*r+s*s
        raw=mul(reverse,conj(B))
        assert mul(forward,conj(B))==tuple(M*x for x in A)
        assert raw==(M*m,n*(r*r-s*s),0,-2*n*r*s)
        denom=M//gcd(M,2)
        least=denom//gcd(denom,n)
        true_scale=M//gcd(M,*raw)
        assert true_scale==least
    A,B=(2,1,0,0),(3,0,1,0)
    forward,reverse=mul(A,B),mul(B,A)
    assert gate(182,forward)==reverse and gate(165,reverse)==forward
    assert gate(182,reverse)==(5,4,3,0)
    def divide(q,n):
        return tuple(Q(x,n) for x in q)
    original=divide(mul(reverse,conj(B)),10)
    moved=divide(mul(reverse,(3,1,0,0)),10)
    assert original==(2,Q(4,5),0,Q(-3,5))
    assert moved==gate(182,A)==tuple(Q(v,2) for v in (3,3,1,-1))
    assert not hurwitz(original) and hurwitz(moved) and not integral(moved)
    print("primitive pairs",len(inputs),"native lattice stabilizer",len(preserving),
          "single-gate lattice stabilizer",take[True],"original and transported rule outputs",original,moved)


if __name__=="__main__":
    verify()
