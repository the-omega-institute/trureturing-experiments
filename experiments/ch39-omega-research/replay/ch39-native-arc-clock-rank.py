"""十九站全部弧长的有理关系，以及两个原钟超出其他弧钟的维数。"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import isqrt,prod
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx,fmpz

directory = Path(__file__).parent


def verify():
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    ctx.prec = 256
    R = geo["R"]
    sites = geo["sites"]

    def squared(i,j):
        return sum((a-b)**2 for a,b in zip(sites[i],sites[j],strict=True))

    distances = sorted({squared(i,j) for i,j in combinations(range(len(sites)),2)})
    local = {squared(i,j) for i,j,_ in voronoi["conductances"](17,sites)}
    assert R==867 and len(distances)==30 and local=={12,32,52,56,68,72,136,152,216}
    fields = defaultdict(list)
    for d in distances:
        discriminant = d*(4*R-d)
        squarefree = prod(int(p) for p,j in fmpz(discriminant).factor() if j%2)
        fields[-squarefree].append(d)
        assert Fraction(2*R-d,R).denominator!=1
    assert len(fields)==28
    assert {k:ds for k,ds in fields.items() if len(ds)>1}=={-2:[12,68,136]}
    assert fields[-2534]==[724] and fields[-14874]==[804]
    assert [d for D,ds in fields.items() if D%181==0 for d in ds]==[724]
    assert [d for D,ds in fields.items() if D%67==0 for d in ds]==[804]

    def components(d):
        v=d*(4*R-d)//2
        b=isqrt(v)
        assert 2*b*b==d*(4*R-d)
        return Fraction(2*R-d,2*R),Fraction(b,2*R)

    a,b=components(12)
    c,d=components(68)
    assert (a*c-2*b*d,a*d+b*c)==components(136)
    assert (2*a).denominator%3!=0 and (2*c).denominator%3==0
    assert a>0 and c>0
    assert geo["theta"](12)+geo["theta"](68)<arb.pi()
    print("距离类、不同虚二次域、全部弧钟维数、删去两长弧的维数、局部弧钟维数",
          len(distances),len(fields),len(distances)-1,len(distances)-3,len(local)-1)
    for n in (1,19,11431):
        height=acb.zeta_zero(n).imag
        def clock(d):
            return acb(0,height*geo["theta"](d)).exp()
        assert (clock(12)*clock(68)).overlaps(clock(136))
        phases=geo["phases"](height)
        assert (phases[804]/phases[724]).overlaps(clock(804)/clock(724))


if __name__=="__main__":
    verify()
