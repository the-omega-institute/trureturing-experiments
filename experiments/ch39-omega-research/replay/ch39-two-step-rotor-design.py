"""Exact 72-ray quadrature from two synchronized bilateral tetrahedral gate steps."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

def mul(a,b):
    w,x,y,z=a
    W,X,Y,Z=b
    return (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y+y*W+z*X-x*Z, w*Z+z*W+x*Y-y*X)

def conjugate(a):
    return (a[0],-a[1],-a[2],-a[3])

def canonical(q):
    for c in q:
        if c:
            return tuple(-v for v in q) if c<0 else q
    raise ValueError('zero quaternion')

# A quadratic-field element represents a+b sqrt(2).
def mult(u,v):
    a,b=u
    c,d=v
    return a*c+2*b*d,a*d+b*c

def powseq(u,n):
    powers=[(F(1),F(0))]
    for _ in range(n):powers.append(mult(powers[-1],u))
    return powers

def monomial(exponents,powers):
    term=F(1),F(0)
    for j,e in enumerate(exponents):term=mult(term,powers[j][e])
    return term

def haar(exps):
    if any(e%2 for e in exps):return F(0)
    top=prod(prod(range(1,e,2)) for e in exps)
    return F(top,prod(range(4,4+sum(exps),2)))

trigrams=[tuple(F(a,2) for a in (1,*s)) for s in product((-1,1),repeat=3)]
axes=[tuple(F(i==j) for i in range(4)) for j in range(4)]
group=axes+trigrams
weights=Counter()
for a,b in product(trigrams,repeat=2):
    same=prod(a[1:])*prod(b[1:])>0
    weights[canonical(mul(b,a))]+= F(1,48) if same else F(1,96)
assert set(weights)==set(group) and set(weights.values())=={F(1,12)}

# The numerator of the unnormalized seed is (1,0,0,-1+sqrt(2)).
seed0=(1,0,0,-1)
seed1=(0,0,0,1)
norm_squared=(F(4),F(-2))
rays=Counter()
for left,right in product(group,repeat=2):
    u=mul(mul(left,seed0),conjugate(right))
    v=mul(mul(left,seed1),conjugate(right))
    flat=canonical(tuple(n for pair in zip(u,v) for n in pair))
    rays[flat]+=1
assert len(rays)==72 and set(rays.values())=={2}

powers=[[powseq((ray[2*i],ray[2*i+1]),8) for i in range(4)] for ray in rays]
denoms=powseq(norm_squared,4)
def moment(exps):
    vals=[monomial(exps,p) for p in powers]
    return tuple(sum(a)/len(vals) for a in zip(*vals))

counts=[]
for degree in (2,4,6):
    count=0
    for e in product(range(degree+1),repeat=4):
        if sum(e)!=degree:continue
        target=tuple(c*haar(e) for c in denoms[degree//2])
        assert moment(e)==target,(e,moment(e),target)
        count+=1
    counts.append(count)
quartic_failure=None
for a in range(9):
    exps=(8-a,a,0,0)
    actual=moment(exps)
    target=tuple(x*haar(exps) for x in denoms[4])
    if actual!=target:
        quartic_failure=(exps,actual,target)
        break
print('net side weights, ray counts, tested monomials',set(weights.values()),len(rays),counts)
assert quartic_failure
print('first degree-eight mismatch (prior to normalization)',quartic_failure)

assert counts == [10,35,84]
assert moment((8,0,0,0)) == tuple(x*F(85,1536) for x in denoms[4])
assert F(85,1536)-haar((8,0,0,0)) == F(1,1536)
