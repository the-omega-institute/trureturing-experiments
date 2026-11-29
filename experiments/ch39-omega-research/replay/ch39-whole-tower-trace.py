"""满塔正色权与一阶平方质量迹对共同裸物质内容的跨网格约束。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    data = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in data[g,35][:9])/9).exp() for g in small+large}
    signed_moments, intercepts, slopes = {}, {}, {}
    for a,b in product(small,large):
        scale = means[b]/means[a]
        rows = [[scale*v for v in data[a,h]] for h in (35,36)]
        rows.extend([data[b,36],data[b,35]])
        assert [len(row) for row in rows] == [43,43,37,37]
        traces = [sum(row) for row in rows]
        assert (traces[0]-traces[1]).contains(0) and (traces[2]-traces[3]).contains(0)
        pair = a[1],b[1]
        signed_moments[pair] = -sum(sign*sum(v*v.log() for v in row)
                                    for sign,row in zip((1,-1,1,-1),rows))
        intercepts[pair] = (traces[1]-traces[2])/6
        slopes[pair] = (37*traces[1]-43*traces[2])/6
    positive = ((632,), (724,804))
    negative = ((804,), (632,))
    assert signed_moments[positive] > arb("1.2544e-7")
    assert signed_moments[negative] < -arb("2.2830e-6")
    intercept_gap = intercepts[negative]-intercepts[positive]
    slope_gap = slopes[negative]-slopes[positive]
    assert intercept_gap > arb("31.2357") and slope_gap > arb("1155.72")
    assert sum(m > 0 for m in signed_moments.values()) == 7
    assert sum(m < 0 for m in signed_moments.values()) == 25
    same_large = ((632,804), (724,804))
    assert signed_moments[same_large] < 0
    assert intercepts[same_large]-intercepts[positive] > arb("1.5142e-5")
    print("全动量所需带号平方质量迹的两例", signed_moments[positive].str(12),
          signed_moments[negative].str(12))
    print("裸平均平方质量的互斥间距，常数项与 1/n 项",intercept_gap.str(12),slope_gap.str(12))
    print("固定大壳网格的两次反向要求，常数项",
          (intercepts[same_large]-intercepts[positive]).str(12))


if __name__ == "__main__":
    verify()
