"""反对称满占据态读出活动质量并正制备端谱，最后一次能量由总迹补回。"""
from fractions import Fraction
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def active_weights(first, total, t):
    values = (*first,total-sum(first))
    return [z if t*z<1 else 0 for z in values]


def verify():
    # 重根、恰落在断点、全关闭及次数少一的记录，均用精确有理数。
    spectrum = (1,2,2,5)
    for t in map(Fraction,("1/6","1/5","1/3","1/2","1","2")):
        expected = {z:spectrum.count(z)*z if t*z<1 else 0 for z in set(spectrum)}
        for order in permutations(spectrum):
            weights = active_weights(order[:-1],sum(spectrum),t)
            assert {z:sum(w for v,w in zip(order,weights) if v==z)
                    for z in set(spectrum)}==expected
    geom = cover["geometry"]
    geom["study"]["source"]["native"]["refresh_geometry"]()
    six = geom["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    counts = {}
    for scale,far in grids:
        reference = six["spectrum"](scale,35,far)
        n = len(reference)
        trace = geom["normalized"](scale,35,far).trace().real
        for h in (36,39):
            actual = geom["normalized"](scale,h,far)
            assert abs(trace-actual.trace().real)<arb("1e-70")
            values = six["spectrum"](scale,h,far)
            inferred = trace-sum(values[:-1])
            assert inferred.overlaps(values[-1]) and inferred.rad()<arb("1e-60")
        counts[(n-1,Fraction(1,n+1))] = counts.get((n-1,Fraction(1,n+1)),0)+1
    assert counts=={(42,Fraction(1,44)):4,(36,Fraction(1,38)):8}
    print("原壳能量读数、归一化制备接受率、网格数",counts)


if __name__=="__main__":
    verify()
