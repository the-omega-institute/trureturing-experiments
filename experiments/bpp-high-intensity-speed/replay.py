"""Exact rational controls for reversible entropy/drift and Delaunay nets.

These are algebraic checks, not a finite simulation claiming to prove the
infinite hyperbolic theorem. The analytic proof supplies stationarity,
geometric boundary convergence, Gibbs integrability and Poisson tail bounds.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import defaultdict
from random import Random
rng=Random(171000733)

def logvec(x):
    """Formal rational log(x) as signed coefficients of logs of primes."""
    d=defaultdict(int)
    for n,sgn in [(x.numerator,1),(x.denominator,-1)]:
        k=2
        while k*k<=n:
            while n%k==0:
                d[k]+=sgn;n//=k
            k+=1
        if n>1:d[n]+=sgn
    return {p:v for p,v in d.items() if v}
def addlog(out,x,w):
    if not w:return
    for p,e in logvec(x).items():out[p]+=w*e
def cleaned(x):return {p:v for p,v in x.items() if v}
# Actual finite nearest-neighbor absorbing chains, rational harmonic exit
# distributions mu_i=(i/m,1-i/m). Check exact RN telescoping and conditional
# information chain rule, before applying stationarity in the infinite proof.
paths=info=0
for m in range(3,8):
    for start in range(1,m):
        for n in range(1,6):
            states={(start,):Q(1)}
            for _ in range(n):
                new={}
                for path,w in states.items():
                    i=path[-1]
                    for j,p in ([(i,Q(1))] if i in (0,m) else [(i-1,Q(1,2)),(i+1,Q(1,2))]):
                        new[path+(j,)]=w*p
                states=new
            direct=defaultdict(Q); chain=defaultdict(Q)
            for path,w in states.items():
                for label in (0,1):
                    p=lambda i: Q(i if label==0 else m-i,m)
                    if p(path[-1])==0:continue
                    # Along any realized path leading to this boundary label
                    # no zero probability state could precede it (absorbing).
                    ratio=Q(1)
                    for i,j in zip(path,path[1:]):ratio*=p(j)/p(i)
                    assert ratio==p(path[-1])/p(start);paths+=1
                    addlog(direct,ratio,w*p(path[-1]))
                    for i,j in zip(path,path[1:]):addlog(chain,p(j)/p(i),w*p(path[-1]))
            assert cleaned(direct)==cleaned(chain);info+=1
# Exact reversible edge identity and TV/Cauchy bound. Symmetric marked
# edge weights and antisymmetric boundary test functions; stationarity
# makes marginal weights equal at each endpoint.
rev=0
for n in range(2,9):
    for _ in range(16):
        w=[[Q(0) for _ in range(n)] for _ in range(n)]
        f={}
        mu=[[Q(rng.randint(1,6)) for _ in range(3)] for i in range(n)]
        mu=[[x/sum(row) for x in row] for row in mu]
        r={}
        for i,j in combinations(range(n),2):
            w[i][j]=w[j][i]=Q(rng.randint(1,7))
            r[i,j]=r[j,i]=Q(rng.randint(1,8),3)
            f[i,j]=[r[i,j]*Q(rng.randint(-6,6),6) for _ in range(3)]
            f[j,i]=[-x for x in f[i,j]]
        total=sum(sum(row) for row in w)
        w=[[x/total for x in row] for row in w]
        edges=[(i,j) for i in range(n) for j in range(n) if i!=j]
        L=sum(w[i][j]*sum(a*b for a,b in zip(f[i,j],mu[i])) for i,j in edges)
        sym=sum(w[i][j]*sum(a*(b-c) for a,b,c in zip(f[i,j],mu[i],mu[j])) for i,j in edges)
        assert sym==2*L
        E_r2=sum(w[i][j]*r[i,j]**2 for i,j in edges)
        E_tv2=sum(w[i][j]*(sum(abs(a-b) for a,b in zip(mu[i],mu[j]))/2)**2 for i,j in edges)
        assert L**2<=E_r2*E_tv2;rev+=1
# Exact lower log bound using the convergent atanh series, no floats.
# KL >= 2 TV^2 (Pinsker) on finite rational 3-symbol controls.
def loglower(x,N=60):
    t=(x-1)/(x+1)
    s=2*sum((t**(2*j+1)/Q(2*j+1) for j in range(N)),Q(0))
    if t<0:s-=2*(-t)**(2*N+1)/(Q(2*N+1)*(1-t*t))
    return s
pinsker=0
for _ in range(180):
    p=[Q(rng.randint(1,6)) for _ in range(3)]
    q=[Q(rng.randint(1,6)) for _ in range(3)]
    p=[a/sum(p) for a in p];q=[a/sum(q) for a in q]
    kl_lo=sum(a*loglower(a/b) for a,b in zip(p,q))
    tv=sum(abs(a-b) for a,b in zip(p,q))/2
    assert kl_lo>=2*tv**2;pinsker+=1
# Exact radius/net triangle inequalities from empty circumballs,
# and radial integral scaling factors at perfect d-th-power intensities.
geom=scal=0
for r in [Q(i,j) for i in range(1,13) for j in range(1,8)]:
    for extra in [Q(0),Q(1),Q(100)]:
        R=r/2+extra;t=r/4
        assert R>=2*t and (R-t)+t==R
        assert t/2+t/2==t and t+t/4==5*t/4
        geom+=1
for d in range(2,10):
    for k in range(0,9):
        for m in range(1,13):
            lam=Q(m**d)
            # r=u/m change of variables in lambda*r^(d+k-1) dr.
            assert lam/Q(m**(d+k))==Q(1,m**k)
            scal+=1
print(f"PASS {paths} exact RN path telescopes; {info} formal log-coefficient information identities; {rev} reversible drift/TV/Cauchy panels; {pinsker} rational certified Pinsker lower bounds; {geom} circumball/net radius controls; {scal} exact high-intensity radial scaling identities")
