"""固定参考壳的九个静态轻态。相同素数幂相干时逐目标需要的最少传播次数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

coherent = run_path(str(Path(__file__).with_name("ch39-prime-coherent-source-bounds.py")))
inv, joint = coherent["inv"],coherent["joint"]


def ordered(values):
    result = sorted(values,key=lambda x:float(x.mid()))
    assert all(a < b for a,b in zip(result,result[1:]))
    return result


def difference_spectrum(groups, delta_t, ratio):
    eigs = []
    for terms in groups.values():
        mass = sum(b*b for _,b in terms)
        trace = (1-ratio)*mass
        if len(terms)==1:
            eigs.append(trace)
            continue
        (g1,b1),(g2,b2) = terms
        area = 4*(b1*b2*((g1-g2)*delta_t/2).sin())**2
        assert area>0
        positive = 2*ratio*area/((trace**2+4*ratio*area).sqrt()-trace)
        eigs.extend((positive,trace-positive))
    return ordered(eigs)[::-1]


def verify():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    table = inv["band_table"](model)
    groups = {}
    for axis in table:
        for band in axis:
            for n,term in band.items():
                groups.setdefault(n,[]).append(term)
    reference = model["phases"](acb.zeta_zero(35).imag)
    matrix = model["matrix"](0,reference)
    levels = matrix.eig(algorithm="rump")
    assert len(levels)==19 and all(z.imag.contains(0) for z in levels)
    full = ordered([z.real for z in levels])
    assert full[0]>0 and full[8]<11 and full[9]>950000
    energies = full[:9]
    brackets = {5457:{2:("3.453","3.456")},6447:{1:(".357",".359"),2:("4.762","4.765")},
                7975:{2:("3.673","3.676")}}
    contrasts = {5457:("32.61","32.63"),6447:("20.01","20.02"),7975:("29.69","29.71")}
    anchor = acb.zeta_zero(36).imag
    for h,(_,s) in joint["gw"]["returns"]["expected_ratios"].items():
        ratio = 1/arb(s,arb(".000001"))**2
        diff = difference_spectrum(groups,acb.zeta_zero(h).imag-anchor,ratio)
        assert len(diff)==9 and diff[1]>0>diff[2] and sum(diff)<0
        contrast = 1-sum(diff)/sum(diff[:2])
        lower,upper = map(arb,contrasts[h])
        assert lower < contrast < upper
        def margin(shift, depth):
            return sum(v*((energies[0]+shift)/(e+shift))**(2*depth)
                       for v,e in zip(diff,energies))
        for depth in (1,2):
            bracket = brackets[h].get(depth)
            if bracket is None:
                assert margin(arb(0),depth)<0
                continue
            lo,hi = map(arb,bracket)
            assert margin(arb(0),depth)>0 and margin(lo,depth)>0>margin(hi,depth)
        print(h,"算术读数所需最小条件数",contrast.str(7),"最少传播次数",min(brackets[h]),
              "各可达次数的动量平方边界",brackets[h])


if __name__ == "__main__":
    verify()
