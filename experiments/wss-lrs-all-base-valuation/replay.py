from fractions import Fraction as Q
from math import lcm
from itertools import product

def vp(x,p):
    x=Q(x); assert x
    a,b=abs(x.numerator),x.denominator
    v=0
    while a%p==0:a//=p;v+=1
    while b%p==0:b//=p;v-=1
    return v

def padmod(q,p,t):
    q=Q(q); M=p**t
    assert vp(q,p)>=0 if q else True
    return q.numerator*pow(q.denominator,-1,M)%M

def bv(x,ps):
    return min(vp(x,p)//l for p,l in ps)

# Explicit mixed positive/unit and tied minima on common affine refinements.
count=0
for a,b,l,h in product(range(4),range(4),range(1,4),range(1,4)):
    ps=[(2,l),(3,h)]; L=lcm(l,h)
    lam=min(Q(a,l),Q(b,h)); I=[(p,e,s) for (p,e),s in zip(ps,[a,b]) if Q(s,e)==lam]
    C=lam*L; assert C.denominator==1; C=int(C)
    for c in range(L):
        for m in range(8,18):
            n=L*m+c
            # Nonconstant polynomial whose p-valuations grow at most logarithmically.
            X=2**(a*n)*3**(b*n)*(2*n+1)
            # G_i on literal integer n via p-adic unit exponential residual.
            gs=[Q(X,p**(s*L*m)) for p,e,s in I]
            # Verify eventual inactive drop only when gap dominates observed correction.
            z=[vp(X,p)//e for p,e in ps]
            if all(z[j]>min(vp(X,p)//e for p,e,s in I) for j,(p,e) in enumerate(ps) if (p,e) not in [(q,t) for q,t,s in I]):
                assert bv(X,ps)==C*m+min(vp(g,p)//e for g,(p,e,s) in zip(gs,I))
                count+=1

# Primepower exact digits commute with normalization and deep relative perturbation.
precision=0
for p,l,d,v,t,u in product([2,3,5],range(1,4),range(1,4),range(-5,6),range(-2,3),[1,7,11]):
    if u%p==0: continue
    G=Q(p)**v*u; X=Q(p)**(l*max(0,-v)+l*3)*G*(1+t*p**(l*d))
    assert X!=0
    aa=vp(X,p)//l; bb=vp(G,p)//l
    assert padmod(X/Q(p)**(l*aa),p,l*d)==padmod(G/Q(p)**(l*bb),p,l*d)
    precision+=1

# Composite digit twist with different Q_p valuations, including negative tuple minima.
twist=0
for l,h,d,u,v,m in product(range(1,4),range(1,4),range(1,3),range(-2,4),range(-2,4),range(3,7)):
    b=2**l*3**h; ps=[(2,l),(3,h)]
    Y=Q(2)**u*Q(3)**v*7; X=b**m*Y
    gs=[X/Q(p)**(e*m) for p,e in ps]
    z=min(vp(g,p)//e for g,(p,e) in zip(gs,ps))
    for g,(p,e) in zip(gs,ps):
        unit=b//p**e
        actual=X/Q(b)**bv(X,ps)
        bracket=g/Q(b)**z
        assert padmod(actual,p,e*d)==padmod(bracket*Q(unit)**(-m),p,e*d)
        twist+=1

# Explicit zero and mixed class examples.
for n in range(1,100):
    assert bv(2**n*(2*n+1),[(2,1),(3,1)])==vp(2*n+1,3)
for n in range(100):
    if n==1: continue
    assert bv(6**n*(n-1),[(2,1),(3,1)])==n+bv(n-1,[(2,1),(3,1)])
assert all((Q(n*n+7)/2**vp(n*n+7,2)).numerator%2==1 for n in range(100))
print('PASS',count,'mixed/tie affine',precision,'primepower precision',twist,'composite twists; examples and zero convention')
