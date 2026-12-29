from fractions import Fraction
from math import gcd, lcm
from itertools import product
checks=0
def marginal(l,m,a,b):
    rows,cols={},{}
    colors=[0,0]
    for i,k,s in product(range(2),range(l+1),range(2)):
        t=(a,b)[i]
        x=t if s else m-t
        r=(i,k); c=(i,k if s else (k+1)%(l+1))
        rows[r]=rows.get(r,0)+x
        cols[c]=cols.get(c,0)+x
        colors[int(bool(s and (i==0 or k!=0)))]+=x
    assert set(rows.values())=={m}
    assert set(cols.values())=={m}
    assert colors==[2*(l+1)*m-((l+1)*a+l*b),(l+1)*a+l*b]
    return colors
for l in range(2,34):
    assert marginal(l,1,1,-1)==[2*l+1,1]; checks+=1
    assert marginal(l,2*l+1,1,1)==[(2*l+1)**2,2*l+1]; checks+=1
    assert marginal(l,l,0,1)==[(2*l+1)*l,l]; checks+=1
    for m in range(l*(l-1)+l+1):
        got=any((m-(l+1)*a)>=0 and (m-(l+1)*a)%l==0 for a in range(m//(l+1)+1))
        q,r=divmod(m,l)
        assert got==(q>=r); checks+=1
    missing=[m for m in range(l*(l-1)) if m//l<m%l]
    assert len(missing)==l*(l-1)//2 and max(missing)==l*(l-1)-1
    checks+=2
# rank-one exact sharp common multiplier: isolate any nonzero column, and
# exhaustive boxes show common M sends every lattice-cone target into box image.
boxchecks=0
for D in product(range(-3,4),repeat=3):
    g=gcd(*D)
    if not g: continue
    M=lcm(*(abs(d)//g for d in D if d))
    for caps in product(range(3),repeat=3):
        lo=sum(min(0,d*u) for d,u in zip(D,caps))
        hi=sum(max(0,d*u) for d,u in zip(D,caps))
        reachable={sum(d*a for d,a in zip(D,x)) for x in product(*(range(M*u+1) for u in caps))}
        for y in range(lo,hi+1,g):
            assert M*y in reachable; boxchecks+=1
    for j,d in enumerate(D):
        if not d:continue
        assert M%(abs(d)//g)==0
print('literal/categorical numerical semigroup checks',checks,'rank-one common multiplier box checks',boxchecks)
