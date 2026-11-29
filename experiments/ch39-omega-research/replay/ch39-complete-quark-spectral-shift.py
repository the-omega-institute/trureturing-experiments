"""五窗冻结夸克负载的全谱阈值界，含原表示权与解耦振子参考。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = list(map(arb,physical["CENTERS"][:6]))
    gain_sq = arb(27830)/(y[2]**2-y[1]**2)
    amplitudes = [gain_sq*v**2 for v in y]
    spring, mass = 2612342-amplitudes[1],arb(".02143")
    pi = arb.pi()
    branches = [(0,0,3)]+[(k,s,1) for k in range(3) for s in (-1,1)]
    modes(arb(".5"))

    def eigenvalue(t,k,sign):
        return sign*modes(t)[1][k] if sign else arb(0)

    def isolate(a,k,sign,lo,hi):
        def residual(t):
            react = spring/t-mass*t+a*t/(t*t-1)
            return react*(pi*t).cos()-(pi*t).sin()-eigenvalue(t,k,sign)
        left_sign = 1 if residual(lo)>0 else -1
        assert left_sign*residual(lo)>0 and left_sign*residual(hi)<0
        for _ in range(82):
            mid = (lo+hi)/2
            value = left_sign*residual(mid)
            if value>0:
                lo=mid
            else:
                assert value<0
                hi=mid
        return lo.union(hi)

    lo, hi = arb(".49999985"),arb(".499999999999")
    reference = [isolate(arb(0),k,sg,lo,hi) for k,sg,_ in branches]
    weights = []
    for a in amplitudes:
        lo2 = 1/(1+a/(spring-mass-1)).sqrt()
        hi2 = 1-a/(4*spring)
        logshift = arb(0)
        for base,(k,sg,mult) in zip(reference,branches,strict=True):
            first = isolate(a,k,sg,lo,hi)
            second = isolate(a,k,sg,lo2,hi2)
            logshift += mult*((base/first).log()-second.log())
        assert logshift>0
        weights.append(logshift)
    slopes = [Fraction(41,10),Fraction(-19,6),Fraction(-7)]
    ratio = (slopes[1]-slopes[2])/(slopes[0]-slopes[2])
    assert ratio==Fraction(115,333)
    def factor(b1,b2,b3):
        return -(b2-b3-ratio*(b1-b3))
    assert factor(Fraction(17,30),Fraction(1,2),Fraction(2,3))==Fraction(44,333)
    assert factor(Fraction(1,6),Fraction(1,2),Fraction(2,3))==Fraction(-2,333)
    bound=(44*sum(weights[:3])+2*sum(weights[3:]))/(666*pi)
    ew, sw, strong = arb("127.930"),arb(".23129"),arb(".1180")
    baseline=ew*sw-1/strong-arb(115)/333*(arb(3)/5*ew*(1-sw)-1/strong)
    assert arb("3.66403")<baseline<arb("3.66404")
    assert arb(".00100285420123")<bound<arb(".00100285420124")
    print("各味正对数谱移",*(v.str(10) for v in weights))
    print("基准三线残差、全谱阈值变化上界、所占百分比",baseline.str(13),bound.str(15),(100*bound/baseline).str(12))


if __name__ == "__main__":
    verify()
