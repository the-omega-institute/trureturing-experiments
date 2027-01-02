#!/usr/bin/env python3
import itertools, math, random
from sympy import primerange, factorint, primitive_root
rng=random.Random(270102)
def model(N,M,c,pairs):
    for l in factorint(M):
        d=0; t=1
        while N%(t*l)==0:t*=l;d+=1
        if d==0:continue
        # Power symbols use N/t; in multiplicative cyclic notation equality
        # is exactly e*n=h mod t.
        if not any(all((e*n-h)%t==0 for e,h in pairs) for n in range(t)):
            return False
    return True
count=0; mismatched_separate=0
for N in range(1,81):
    for M in range(1,18):
        for c in range(-5,6):
            possible=[(e,h) for e in range(N) for h in range(N)
                      if (M*h-c*e)%N==0]
            if not possible:continue
            for _ in range(6):
                pairs=[rng.choice(possible) for _ in range(1+rng.randrange(4))]
                brute=any(all((e*n-h)%N==0 for e,h in pairs) for n in range(N))
                assert model(N,M,c,pairs)==brute
                if not brute and all(any((e*n-h)%N==0 for n in range(N)) for e,h in pairs):
                    mismatched_separate+=1
                count+=1
assert mismatched_separate>0
# Literal finite fields for U(n)=2^n+1 and target rational a=0.
fields=order_tests=0
for p in primerange(3,300):
    N=p-1
    cyc=int(primitive_root(p))
    logs={pow(cyc,i,p):i for i in range(N)}
    actual=any(pow(2,n,p)==p-1 for n in range(N))
    assert actual==model(N,2,0,[(logs[2],logs[p-1])])
    order=min(n for n in range(1,N+1) if pow(2,n,p)==1)
    assert actual==(order%2==0)
    order_tests+=1
    for M in range(1,9):
        for c in range(-2,3):
            e=rng.randrange(N)
            possible=[h for h in range(N) if (M*h-c*e)%N==0]
            if not possible:continue
            h=rng.choice(possible); a=pow(cyc,e,p); b=pow(cyc,h,p)
            assert pow(b,M,p)==pow(a,c,p)
            for l in factorint(M):
                t=1
                while N%(t*l)==0:t*=l
                if t==1:continue
                sa=pow(a,N//t,p); sb=pow(b,N//t,p)
                assert pow(sa,t,p)==pow(sb,t,p)==1
                for n in range(t):
                    assert (pow(sa,n,p)==sb)==((e*n-h)%t==0)
                    fields+=1
tail=0
for l in [2,3,5,7,11]:
    for H in range(1,5):
        mod=l**(H+1)
        phi=mod-mod//l
        if mod>100000:continue
        for f in range(1,20):
            n=sum(1 for a in range(1,mod) if math.gcd(a,mod)==1 and pow(a,f,mod)==1)
            assert n<=(2*f if l==2 else f)
            assert n<=phi
            tail+=1
print(f"PASS {count} full cyclic systems, {mismatched_separate} separate-vs-common witness failures, {fields} actual residue symbols, {order_tests} literal order checks, {tail} prime-power tail root counts")
