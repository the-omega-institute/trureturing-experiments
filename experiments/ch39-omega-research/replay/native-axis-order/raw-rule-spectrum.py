"""Rank tests for quaternion numerators and a complete inverse-square zero-clock enclosure."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
from runpy import run_path
import sys


def verify(replay):
    from flint import acb, arb, arb_series, ctx
    mul=run_path(str(Path(__file__).with_name("native-axis-frame.py")))["mul"]
    basis=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
    pairs=list(combinations(range(4),2))
    for p in product(range(4),repeat=4):
        if gcd(*p)!=1: continue
        matrix=[mul(p,v) for v in basis]
        minors=[matrix[i][k]*matrix[j][l]-matrix[i][l]*matrix[j][k]
                for i,j in pairs for k,l in pairs]
        assert gcd(*minors)==(2 if all(v%2 for v in p) else 1)
    P,Q=(6,3,2,1),(6,3,2,-1)
    for prime,expected in [(2,(4,4,4)),(5,(25,25,1)),(7,(1,1,1))]:
        sets=[{u for u in product(range(prime),repeat=4) if all(v%prime==0 for v in mul(p,u))}
              for p in (P,Q)]
        assert (len(sets[0]),len(sets[1]),len(sets[0]&sets[1]))==expected
    primes=(2,3,5,7,11,13)
    def rate(signs):
        if not signs[2]: return Fraction(0)
        return Fraction(48,625)*prod(Fraction(1,4 if p==2 else p**4)
                                     for p,yes in zip(primes,signs) if p!=5 and yes)
    uniform=sum(rate(flags) for flags in product((False,True),repeat=6))/64
    assert uniform==Fraction(5148205688441,3388520263503375)
    ctx.prec,ctx.cap=144,3
    xi=run_path(str(replay/"ch39-six-of-seven-arrival-times.py"))["xi"]
    center=xi(arb_series([arb(1)/2,1],prec=3))
    rate2=center[0]/center[2]
    logs=[arb(p).log() for p in primes]
    weight=arb(0)
    distance=arb(0)
    for zero in acb.zeta_zeros(1,1500):
        height=zero.imag
        signs=[(height*v).cos() for v in logs]
        assert all(v>0 or v<0 for v in signs)
        gap=rate([v>0 for v in signs])
        w=rate2/(height*height)
        weight+=w
        distance+=w*gap.numerator/gap.denominator
    bound=distance+arb(0).union((1-weight)*48/625)
    assert arb("0.0047820")<bound<arb("0.0065853")
    print("uniform address variation",uniform,"true spectrum bounds",bound.lower().str(12),bound.upper().str(12))


if __name__=="__main__":
    verify(Path(sys.argv[1]))
