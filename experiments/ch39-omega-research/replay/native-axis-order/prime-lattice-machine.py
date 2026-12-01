"""Execute the three-lattice selector and certify its law on the inverse-square zero clock."""

from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import sys


def machine():
    halves=((2,3,5),(7,11,13))
    states=((17,19),(23,29))
    markers=(31,37,41)
    rules=[]
    for group,controls in zip(halves,states,strict=True):
        for prime in group:
            for parity in (0,1):
                rules.append((controls[1-parity],controls[parity]*prime))
    for left,right in product((0,1),repeat=2):
        delta=((2*left-1)-(2*right-1))%3
        rules.append((markers[delta],states[0][left]*states[1][right]))
    assert len(rules)==16
    for word in product((False,True),repeat=6):
        value=states[0][0]*states[1][0]*prod(p for p,yes in zip((*halves[0],*halves[1]),word) if yes)
        steps=0
        while True:
            target=next((value*n//d for n,d in rules if value*n%d==0),None)
            if target is None:break
            value=target;steps+=1
        a,b=prod(1 if t else -1 for t in word[:3]),prod(1 if t else -1 for t in word[3:])
        assert value==markers[(a-b)%3] and steps==1+sum(word)
    return rules


def spectral(replay,count=1500):
    from flint import acb,arb,arb_series,ctx
    ctx.prec,ctx.cap=144,3
    z=arb_series([arb(1)/2,1],prec=3)
    xi=run_path(str(replay/"ch39-six-of-seven-arrival-times.py"))["xi"]
    center=xi(z)
    rate2=center[0]/center[2]
    mass=[arb(0) for _ in range(3)]
    logs=[arb(p).log() for p in (2,3,5,7,11,13)]
    for zero in acb.zeta_zeros(1,count):
        h=zero.imag
        phases=[(h*v).cos() for v in logs]
        assert all(v>0 or v<0 for v in phases)
        signs=[1 if v>0 else -1 for v in phases]
        delta=(prod(signs[:3])-prod(signs[3:]))%3
        mass[delta]+=rate2/(h*h)
    tail=1-sum(mass)
    assert tail>0
    if count==1500:
        assert tail<arb("0.02348")
    values=[p+arb(0).union(tail) for p in mass]
    print("tail",tail.str(8),"three lattice class masses",[(v.lower().str(9),v.upper().str(9)) for v in values])
    drift=mass[1]-mass[2]+(-tail).union(tail)
    intervals=[("0.3361","0.3597"),("0.4464","0.4700"),("0.1939","0.2175")]
    if count==1500:
        for v,(lower,upper) in zip(values,intervals,strict=True):
            assert arb(lower)<v<arb(upper)
        assert arb("0.2289")<drift<arb("0.2760")
    # The three masses share one tail. The second-return probability is monotone on the simplex.
    small,big=mass[2],mass[1]
    first_return2=(2*small*big).union(2*(small+tail)*big)
    assert small+tail<big
    if count==1500:
        assert arb("0.1731")<first_return2<arb("0.1942")
    print("antisymmetric drift",drift.lower().str(9),drift.upper().str(9))
    print("fresh-zero second-tick first return",first_return2.lower().str(9),first_return2.upper().str(9))
    return mass,tail


if __name__=="__main__":
    machine()
    spectral(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 1500)
