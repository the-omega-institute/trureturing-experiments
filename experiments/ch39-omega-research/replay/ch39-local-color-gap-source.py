"""在原壳一个站点上加入正质量平方项，使一条色支穿过共同空窗。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]
normalized = six["spectrum"].__globals__["normalized_stiffness"]


def site_source(matrix, scale, v):
    # 原站 0 的集总惯性为一。源以标定后的无量纲平方质量为单位。
    shifted = -scale*matrix
    for i in range(shifted.nrows()):
        shifted[i,i] += v
    source = acb_mat(shifted.nrows(),1)
    source[0,0] = 1
    column = shifted.solve(source)
    green = column[0,0]
    assert green.imag.contains(0) and green.real > 0
    return 1/green.real


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    means = {}
    matrices = {}
    for grid in small+large:
        scale, far = grid
        source = six["spectrum"](scale,35,far)
        means[grid] = (sum(x.log() for x in source[:9])/9).exp()
        matrices[grid] = normalized(scale,36,far)
    ranges = {16: [], 160000: []}
    for a,b in product(small,large):
        for g,c in ((a,means[b]/means[a]),(b,arb(1))):
            for v,values in ranges.items():
                values.append(site_source(matrices[g],c,v))
    for v, lo, hi in ((16, "11.6094", "11.6100"), (160000, "159998.46", "160038.66")):
        values = ranges[v]
        assert len(values) == 64 and all(arb(lo) < value < arb(hi) for value in values)
        print("目标平方质量、单站点正源的最小及最大值", v,
              min(x.lower() for x in values).str(12),max(x.upper() for x in values).str(12))


if __name__ == "__main__":
    verify()
