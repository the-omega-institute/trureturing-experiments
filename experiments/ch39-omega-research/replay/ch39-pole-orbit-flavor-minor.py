"""极点加三循环轨道的局域味作用中，非平凡字符两阶子式的标架因子。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-boundary-flavor-absorption.py")))
local = model["local"]


def verify():
    ctx.prec = 160
    shell = local["shell"]
    sites = shell["geo"]["sites"]
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    pole = shell["soft"]["pole"]
    orbits = [t for t in combinations(range(19),3) if {rotate[i] for i in t} == set(t)]
    assert len(orbits) == 6 and rotate[pole] == pole
    lengths = {(i,j):l for i,j,l,_ in shell["geo"]["edges"]}
    data = {t:{} for t in orbits}
    indices = (11429,11430,11431,11432,11433,2346312,94,13)
    for n in indices:
        height = acb.zeta_zero(n).imag
        for t in orbits:
            assert all(lengths.get(edge) not in (724,804) for edge in combinations(t,2))
        for charge in (4,-2):
            frame = local["light_basis"](height,charge)[1]
            for t in orbits:
                squared = [sum(abs(frame[i,k])**2 for i in t) for k in (1,2)]
                assert all(v > 0 for v in squared)
                area = (squared[0]*squared[1]).sqrt()
                data[t][n] = area if charge == 4 else data[t][n]/area
    thousandths = (14,4,857,163,130,34)
    for t,bound in zip(orbits,thousandths,strict=True):
        ratios = data[t]
        lo = min(indices,key=lambda n:float(ratios[n]))
        hi = max(indices,key=lambda n:float(ratios[n]))
        assert all(ratios[lo] < v for n,v in ratios.items() if n != lo)
        assert all(ratios[hi] > v for n,v in ratios.items() if n != hi)
        variation = ratios[lo]/ratios[hi]
        assert arb(bound-1)/1000 < variation < arb(bound)/1000
        print(t,lo,hi,variation.str(9))


if __name__ == "__main__":
    verify()
