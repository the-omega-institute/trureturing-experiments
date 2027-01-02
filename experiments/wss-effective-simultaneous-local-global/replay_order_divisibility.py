#!/usr/bin/env python3
from itertools import product
from math import gcd,lcm
import random
from sympy import Matrix, factorint
rng=random.Random(270103)
# Pairing annihilator and guaranteed B*C vector.
pairtests=0
for M in range(2,13):
    V=list(product(range(M),repeat=2))
    for B in range(1,14):
        # arbitrary subgroup kernel contained in vectors killed by B,
        # generate with two such vectors then exact annihilator.
        allowed=[v for v in V if all(B*x%M==0 for x in v)]
        for _ in range(3):
            k1,k2=rng.choice(allowed),rng.choice(allowed)
            ker={( (i*k1[0]+j*k2[0])%M, (i*k1[1]+j*k2[1])%M)
                 for i in range(M) for j in range(M)}
            image=[v for v in V if all(sum(a*b for a,b in zip(v,k))%M==0 for k in ker)]
            for w in V:
                assert tuple(B*x%M for x in w) in image
                pairtests+=1
# Saturation coordinates identity C U^{-1} integral.
sat=0
for _ in range(100):
    U=Matrix([[rng.randrange(-5,6) for _ in range(2)] for _ in range(2)])
    if not U.det():continue
    C=abs(int(U.det())); W=C*U.inv()
    assert all(x.is_Integer for x in W)
    for M in range(2,13):
        for B in range(1,10):
            b=Matrix([rng.randrange(-M,M),rng.randrange(-M,M)])
            a=B*U*b
            if all(int(x)%M==0 for x in a):
                assert all(B*C*int(x)%M==0 for x in b)
                sat+=1
# Actual symbol order construction in cyclic group integers with torsion phases
# killed by choosing residue order divisible M*R.
symbols=0
for _ in range(1500):
    r=rng.randrange(1,5);s=rng.randrange(1,6)
    A=[]
    while len(A)<s:
        a=[rng.randrange(-7,8) for _ in range(r)]
        if any(a):A.append(a)
    t=next(t for t in range(1,s*(r-1)+2)
           if all(sum(a[j]*t**j for j in range(r))!=0 for a in A))
    w=[t**j for j in range(r)]
    B=rng.randrange(1,22);C=rng.randrange(1,12)
    u=[B*C*sum(a[j]*w[j] for j in range(r)) for a in A]
    assert all(u)
    m=rng.randrange(2,70);M=1
    for l,v in factorint(m).items():
        mx=max(factorint(abs(x)).get(l,0) for x in u)
        M*=l**(v+mx)
    for x in u:
        assert (M//gcd(M,x))%m==0
        # exponent e of mu residue in group of order Q; power symbol is M-th root
        R=rng.randrange(1,12);Q=M*R*rng.randrange(1,6)
        phase=Q//R*rng.randrange(R)
        assert (phase*(Q//M))%Q==0
        powered=(x*(Q//M))%Q
        assert (Q//gcd(Q,powered))%m==0
        symbols+=1
print(f"PASS {pairtests} pairing members, {sat} exact saturation lattice controls, {symbols} prescribed order and torsion-kill panels")
