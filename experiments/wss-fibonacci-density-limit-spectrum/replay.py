#!/usr/bin/env python3
from fractions import Fraction as Q
from collections import Counter
from sympy import primerange
primes=split=iner=odd=even=panel=pairs=0
for p in primerange(7,401):
    leg=pow(5,(p-1)//2,p)
    inert=leg==p-1
    def mul(u,v):return ((u[0]*v[0]+5*u[1]*v[1])%p,(u[0]*v[1]+u[1]*v[0])%p)
    def pw(u,n):
        a=(1,0)
        while n:
            if n&1:a=mul(a,u)
            u=mul(u,u);n//=2
        return a
    def inv(u):
        norm=(u[0]*u[0]-5*u[1]*u[1])%p
        z=pow(norm,-1,p)
        return (u[0]*z%p,-u[1]*z%p)
    def add(u,v):return ((u[0]+v[0])%p,(u[1]+v[1])%p)
    def neg(u):return ((-u[0])%p,(-u[1])%p)
    if inert:
        iner+=1; eps=-1
        s=(0,1);phi=(pow(2,-1,p),pow(2,-1,p))
        G=[(a,b) for a in range(p) for b in range(p) if (a*a-5*b*b)%p==1]
    else:
        split+=1;eps=1
        root=next(x for x in range(p) if x*x%p==5)
        s=(root,0);phi=((1+root)*pow(2,-1,p)%p,0)
        G=[(a,0) for a in range(1,p)]
    assert len(G)==p-eps
    ph2=mul(phi,phi)
    H=[(1,0)];x=ph2
    while x!=(1,0):
        H.append(x);x=mul(x,ph2)
    h=len(H);d=(p-eps)//h
    assert h*d==p-eps
    assert set(H)=={pw(x,d) for x in G}
    if inert: assert d%2==1 and d%5!=0 and h%2==0
    else: assert d%2==0
    m=2 if h%2==0 else 1
    if m==1:odd+=1
    else:even+=1
    Ocos=[mul(phi,y) for y in H]
    def ev(y):
        z=mul(add(y,neg(inv(y))),inv(s))
        assert z[1]==0;return z[0]
    def od(y):
        z=mul(add(y,inv(y)),inv(s))
        assert z[1]==0;return z[0]
    E=Counter(map(ev,H));O=Counter(map(od,Ocos))
    a=b=0;aa,bb=0,1
    seq=[]; lucas=[]
    for i in range(2*h):
        seq.append(aa);lucas.append((2*bb-aa)%p);aa,bb=bb,(aa+bb)%p
    assert (aa,bb)==(0,1)
    assert set(seq[::2])==set(E) and set(seq[1::2])==set(O)
    assert all(x in (1,m) for x in E.values())
    assert all(x in (1,2) for x in O.values())
    J=sum(E[x]*O[x] for x in set(E)&set(O))
    assert abs(Q(J,2*m)-len(set(E)&set(O)))<=4
    coverE=Counter(ev(pw(v,d)) for v in G)
    coverO=Counter(od(mul(phi,pw(w,d))) for w in G)
    cover=sum(coverE[x]*coverO[x] for x in set(coverE)&set(coverO))
    assert cover==d*d*J
    Diff=abs(Q(J)-Q(p,d*d))
    if Diff>5:assert (Diff-5)**2<=36*p
    A=Q(1,d*m)+Q(1,2*d)-Q(1,2*d*d*m)
    Diff=abs(len(set(seq))-p*A)
    if Diff>12:assert (Diff-12)**2<=9*p
    # e=1 check directly F_(p-epsilon) mod p².
    u,v=0,1
    for _ in range(p-eps):u,v=v,(u+v)%(p*p)
    assert u%p==0
    if u:
        N=len({x for x,l in zip(seq,lucas) if l})
        Z=sum(1 for x,l in zip(seq,lucas) if not l and x not in {y for y,k in zip(seq,lucas) if k})
        assert 0<=Z<=2
        dens=Q(N,p)+Q(Z,2*p*(p+1))
        assert abs(dens-Q(len(set(seq)),p))<Q(3,p)
    panel+=len(G)+len(H);pairs+=J
    primes+=1
for d in range(1,301):
    cand=[(a,b) for a in range(d) for b in range(d)
          if (a+b)%d==0 and (a-b)%d==0]
    assert cand==([(0,0)] if d%2 else [(0,0),(d//2,d//2)])
print(f"PASS {primes} actual primes ({split} split,{iner} inert; {odd} odd H,{even} even H), {panel} exact field/orbit controls, {pairs} mixed pairs, 300 Kummer residue class panels")
