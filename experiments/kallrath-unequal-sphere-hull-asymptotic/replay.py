from fractions import Fraction as Q
from itertools import product
from random import Random
# Exact gap cube checks, no numerical optimization.
assert Q(123,400)<Q(36,49)
assert Q(442,400)>1
assert Q(277,400)>Q(9,16)
assert Q(7,2)/2==Q(7,4)
checks=0
for m in (1,2,3,4,5,7,10,16,24,32):
    n=m**3; s=Q(1,10*m)
    radii=[Q(n+1+j,50*m*(n+1)) for j in range(1,n+1)]
    assert len(set(radii))==n
    assert all(Q(1,50*m)<r<Q(1,25*m)<s/2 for r in radii)
    assert Q(1,125000)<sum(r**3 for r in radii)<Q(1,15625)
    # actual centers, cube coordinates, radius fits every cell
    for k,(i,j,l) in enumerate(product(range(m),repeat=3)):
        x=Q(19,20)+(i+Q(1,2))*s
        y=Q(9,20)+(j+Q(1,2))*s
        z=-Q(1,20)+(l+Q(1,2))*s
        r=radii[k]
        assert Q(19,20)<x-r<x+r<Q(21,20)
        assert Q(9,20)<y-r<y+r<Q(11,20)
        assert -Q(1,20)<z-r<z+r<Q(1,20)
        # Any distinct pair of cell indices differs along at least one
        # coordinate by ≥s, exceeding sum radii <s.
        checks+=1
# Dyadic cell capacity exact at every insertion, many dimension/size types.
rng=Random(9491); dyadic=0
for dim in range(2,9):
    for _ in range(2000):
        exps=sorted((rng.randint(-6,2) for _ in range(rng.randint(1,50))),reverse=True)
        sizes=[Q(2)**k for k in exps]
        if sum(s**dim for s in sizes)>4**dim:continue
        occupied=Q(0)
        for s in sizes:
            a=occupied/s**dim;cap=(4/s)**dim
            assert a.denominator==1 and cap.denominator==1 and a+1<=cap
            occupied+=s**dim;dyadic+=1
# C_3 < 160 from pi>3 and sqrt(3)<2; exact rational control.
assert 2 + 3*Q(72)*2/3 + 3*2 < 160
print("PASS exact sphere-gap cell placements",checks,"dyadic insertion controls",dyadic)
