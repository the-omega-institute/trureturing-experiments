"""A complete orbit invariant after complementary differencing, including zero entries."""
from fractions import Fraction as Q
from itertools import product, permutations
from flint import arb, acb, ctx
ctx.prec=180

def code(v):
    return tuple(sorted(map(abs,v))), v[0]*v[1]*v[2]<0

group=[(p,s) for p in permutations(range(3)) for s in product((-1,1),repeat=3)
       if s[0]*s[1]*s[2]==1]

def act(v,p,s):
    return tuple(s[i]*v[p[i]] for i in range(3))

def F(q):
    w,x,y,z=q
    return (w*x+y*z,w*y+x*z,w*z+x*y)

groups={}
for v in product(range(-3,4),repeat=3):
    groups.setdefault(code(v),set()).add(v)
for values in groups.values():
    v=next(iter(values))
    assert {act(v,p,s) for p,s in group}==values
    for p,s in group:
        assert act(F((8,*v)),p,s)==F((8,*act(v,p,s)))
print('integer control states',7**3,'orbits',len(groups),'signed permutations',len(group))

v=(Q(-1,8),Q(1,8),Q(0))
errors=list(product((Q(-1,8),Q(0),Q(1,8)),repeat=2))
for pairs in product(errors,repeat=3):
    bias=(Q(31,4),-Q(7,3),Q(11,9))
    measured=tuple(((bias[i]+v[i]+a)-(bias[i]-v[i]+b))/2 for i,(a,b) in enumerate(pairs))
    assert max(abs(a-b) for a,b in zip(measured,v))<=Q(1,8)
    assert code(measured) in {code(act(measured,p,s)) for p,s in group}
print('independent positive/negative error combinations through zero',len(errors)**3)

root3=arb(3).sqrt()
def code_signal(r):
    return r*(1-r*r).sqrt()/root3-r*r/3

def Dgamma(g):
    return (2*root3*g-1)/(3*(1+4*g*g))

d=arb(575761).sqrt()
print('actual first confusion with the bit',((code_signal(144/d)-code_signal(65/d))/2).str(20))
ends=[int(arb(h).zeta_nzeros().unique_fmpz()) for h in (500,1000,2000)]
zs=acb.zeta_zeros(ends[0]+1,ends[-1]-ends[0])
D=[Dgamma(z.imag) for z in zs]
assert all(a>b for a,b in zip(D,D[1:]))
for low,high in zip(ends,ends[1:]):
    a,b=low-ends[0],high-ends[0]
    gaps=[(D[j]-D[j+1])/2 for j in range(a,b-1)]
    k=min(range(len(gaps)),key=lambda j:float(gaps[j]))
    assert all(g>gaps[k] for j,g in enumerate(gaps) if j!=k)
    print('restored sharp catalogue threshold',low+k+1,low+k+2,gaps[k].str(20))
