from math import gcd,lcm
from itertools import product
from random import Random

def val(x,p):
    assert x != 0
    e=0
    while x%p==0:
        e+=1;x//=p
    return e

def H(u,mod):
    s={1}; x=u%mod
    while x not in s:
        s.add(x);x=x*u%mod
    return s

def mul(S,c,mod):
    return {x*c%mod for x in S}

def affine_formula(si,sj,ai,aj,ui,uj,di,dj,t,mod,Q):
    g=gcd(si,sj)
    return {di*pow(dj,-1,mod)*pow(ui,r,mod)*pow(uj,-q,mod)%mod
            for r in range(Q) for q in range(Q)
            if (t-ai+aj-si*r+sj*q)%(Q*g)==0}

def affine_other(si,sj,ai,aj,ui,uj,di,dj,t,mod):
    g=gcd(si,sj); b=t-ai+aj
    if b%g:return set()
    # Independent particular solution found by n residue modulo sj/g
    n=next(n for n in range(sj//g) if (si*n-b)%sj==0)
    m=(si*n-b)//sj
    eta=pow(ui,sj//g,mod)*pow(uj,-si//g,mod)%mod
    return mul(H(eta,mod),di*pow(dj,-1,mod)*pow(ui,n,mod)*pow(uj,-m,mod),mod)

rng=Random(310)
checks=0
for p,M in [(2,2),(2,3),(2,4),(3,2),(3,3),(5,2),(7,2)]:
    mod=p**M;G=[n for n in range(mod) if n%p];Q=len(G)
    for _ in range(80):
        si,sj=rng.randint(1,9),rng.randint(1,9)
        ai,aj=rng.randint(-3,6),rng.randint(-3,6)
        ui,uj,di,dj=(rng.choice(G) for _ in range(4))
        t=rng.randint(-50,50)
        S=affine_formula(si,sj,ai,aj,ui,uj,di,dj,t,mod,Q)
        assert S==affine_other(si,sj,ai,aj,ui,uj,di,dj,t,mod)
        assert S==affine_other(si,sj,ai,aj,ui,uj,di,dj,t+Q*gcd(si,sj),mod)
        checks+=1

# Non-torsion subgroup local conductor from lifting actual integer p-units.
cyclic=0
for p in (2,3,5,7):
    for u in range(2,24):
        if u%p==0:continue
        T=len(H(u,p**2));e=val(u**T-1,p)
        assert e>=2
        for M in (e,min(e+1,5),min(e+2,5)):
            if M<e or p**M>50000:continue
            low=H(u,p**e);high=H(u,p**M)
            assert high=={v for v in range(1,p**M) if v%p and v%(p**e) in low}
            cyclic+=1

# Actual interlaced geometric tails, shifts give deterministic errors thresholds.
def x(branch,n,p,q):
    return (p**n+p**(2*n)) if branch==0 else ((p*q)**n+p**(3*n))
actual=0
for p,q in [(2,3),(3,2),(5,2),(7,3),(3,1)]:
    M=3;mod=p**M;G={x for x in range(mod) if x%p}
    Q=len(G);u=[1,q]
    for t in range(-9,10):
        expected=set()
        for i,j in [(0,1),(1,0)]:
            expected|=affine_other(1,1,0,0,u[i],u[j],1,1,t,mod)
        got=set()
        for i,j in [(0,1),(1,0)]:
            for m in range(M+max(0,-t),M+max(0,-t)+Q):
                n=m+t
                a=x(i,n,p,q);b=x(j,m,p,q)
                va,vb=val(a,p),val(b,p)
                assert va==n and vb==m and va-vb==t
                got.add((a//p**va)*pow(b//p**vb,-1,mod)%mod)
                actual+=1
        assert got==expected
        if p in (3,5,7) and q!=1: assert got==G
        if q==1:assert got=={1}

# Zero-slope actual tails: union of actual residue cosets plus both-tail groups.
zero=0
for p,q in [(2,3),(3,2),(5,4),(7,2)]:
    mod=p**3;G=[n for n in range(mod) if n%p];Q=len(G)
    K=3
    def W(n):return q**n+p**(n+1)
    allres={W(n)%mod for n in range(K)}|H(q,mod)
    assert allres=={W(n)%mod for n in range(K+Q)}
    for s in (1,2,3):
        def A(n):return (p**s)**n*(1+p**(n+1))
        a=0
        for t in range(-5,5+Q*s):
            def cov(t):
                if t<0 or t%s:return set()
                n=t//s; w=A(n)//p**(s*n)%mod
                return mul(H(pow(q,-1,mod),mod),w,mod)
            if t>=K*s:assert cov(t)==cov(t+Q*s)
            if t>=0 and t%s==0:
                n=t//s
                got={(A(n)//p**(s*n))*pow(W(m),-1,mod)%mod for m in range(K,K+Q)}
                assert got==cov(t)
            zero+=1
    # Exact zero-zero one-tail residues using any fixed term from same branch.
    cosets={pow(a,-1,mod)*h%mod for a in allres for h in H(q,mod)}
    got={pow(W(n),-1,mod)*W(m)%mod for n in range(K+Q) for m in range(K,K+Q)}
    assert cosets==got
print("PASS affine",checks,"cyclic",cyclic,"literal positive pairs",actual,"zero-slope",zero)
