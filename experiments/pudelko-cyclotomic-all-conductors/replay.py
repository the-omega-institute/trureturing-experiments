from collections import Counter
from itertools import product
from math import gcd
from sympy import Poly, Symbol, cyclotomic_poly, divisors, mobius, factorint, totient, Matrix, eye, ZZ
from sympy.matrices.normalforms import smith_normal_form
x=Symbol('x')
counts={'smith_panels':0,'smith_nontrivial':0,'fixed_modular_panels':0,'direct_cases':0,'direct_states':0,'direct_orbits':0,'prime_power_cases':0,'support_exceptions':0}
def data(N):
    f=Poly(cyclotomic_poly(N,x),x,domain=ZZ)
    d=f.degree()
    c=[int(f.nth(j)) for j in range(d)]
    T=Matrix(d,d,lambda i,j:(1 if j==i+1 else 0) if i<d-1 else -c[j])
    return d,c,T
def fixed(N,m,r):
    assert N%r==0
    if r==N: return m**int(totient(N))
    g=N//r
    fac=factorint(g)
    if len(fac)!=1:return 1
    p=int(next(iter(fac)))
    return gcd(p,m)**int(totient(N)//totient(g))
def orbits_formula(N,m):
    ds=[int(a) for a in divisors(N)]
    out={}
    for r in ds:
        a=sum(int(mobius(r//e))*fixed(N,m,e) for e in ds if r%e==0)
        assert a>=0 and a%r==0
        out[r]=a//r
    return {r:v for r,v in out.items() if v}
def necklace(p,r):
    return sum(int(mobius(e))*p**(r//e) for e in divisors(r))//r
def c3(p,j,m):
    N=p**j;d=(p-1)*p**(j-1)
    if m%p:return (m**d-1)//N+1
    small=sum(p**i*necklace(p,p**i) for i in range(j))
    assert (m**d-small)%N==0
    return (m**d-small)//N+sum(necklace(p,p**i) for i in range(j))
for N in range(1,101):
    d,c,T=data(N)
    assert T**N==eye(d)
    ds=[int(a) for a in divisors(N)]
    for r in ds:
        if r==N:continue
        S=smith_normal_form(T**r-eye(d),domain=ZZ)
        diag=[abs(int(S[i,i])) for i in range(d)]
        fac=factorint(N//r)
        if len(fac)==1:
            p=int(next(iter(fac)));e=int(totient(N)//totient(N//r))
            assert sorted(diag)==[1]*(d-e)+[p]*e,(N,r,diag)
            counts['smith_nontrivial']+=1
        else:assert diag==[1]*d,(N,r,diag)
        counts['smith_panels']+=1
        for m in range(1,25):
            z=1
            for a in diag:z*=gcd(a,m)
            assert z==fixed(N,m,r)
            counts['fixed_modular_panels']+=1
    for m in range(1,13):
        if m**d>100000:continue
        seen=set();co=Counter()
        for u in product(range(m),repeat=d):
            if u in seen:continue
            v=u;L=0
            while True:
                assert v not in seen
                seen.add(v);L+=1
                v=v[1:]+((-sum(a*b for a,b in zip(c,v)))%m,)
                if v==u:break
            assert N%L==0;co[L]+=1
        assert dict(co)==orbits_formula(N,m),(N,m,co,orbits_formula(N,m))
        counts['direct_cases']+=1;counts['direct_states']+=len(seen);counts['direct_orbits']+=sum(co.values())
for p in [2,3,5,7,11,13,17,19]:
    for j in range(1,5):
        N=p**j
        if N>10000:continue
        for m in range(1,45):
            o=orbits_formula(N,m)
            assert c3(p,j,m)==sum(o.values())
            counts['prime_power_cases']+=1
            expected=set(p**i for i in range(j+1)) if m%p==0 else {1,N}
            if m==1 or (p==2 and m==2):
                assert set(o)!=expected
                counts['support_exceptions']+=1
            else:assert set(o)==expected,(p,j,m,o)
print(counts)
