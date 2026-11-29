"""在原壳一个站点上加入正质量平方项，使一条色支穿过共同空窗。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]
normalized = six["spectrum"].__globals__["normalized_stiffness"]


def site_source(matrix, scale, v, sites=(0,)):
    # 原站 0 的集总惯性为一。源以标定后的无量纲平方质量为单位。
    shifted = -scale*matrix
    for i in range(shifted.nrows()):
        shifted[i,i] += v
    source = acb_mat(shifted.nrows(),len(sites))
    for j,site in enumerate(sites):
        source[site,j] = 1
    columns = shifted.solve(source)
    result = []
    for j,site in enumerate(sites):
        green = columns[site,j]
        assert green.imag.contains(0) and green.real > 0
        result.append(1/green.real)
    return result


def low_band(matrix, levels):
    size = matrix.nrows()
    assert levels[0] < arb("1.54") and levels[1] > arb("1.65")
    shifted = acb_mat(matrix)
    for i in range(size):
        shifted[i,i] -= arb("1.54")
    inverse = shifted.inv()
    assert all(inverse[i,i].real > 0 for i in range(size))
    keep = [i for i in range(size) if i not in (6,7)]
    compression = acb_mat([[matrix[i,j] for j in keep] for i in keep])
    inertia = six["spectrum"].__globals__["finite"]["negative_inertia"]
    assert inertia(compression, [arb(1)]*len(keep), arb("1.9")) == 0


def finite_ground_test(vlight, vheavy):
    # 将有理正函数作部分分式后积分，直接得到有限个 log 核的线性组合。
    degree = 100000
    heavy_s = 1/vheavy
    light_y, heavy_y = 1/(4*vlight), heavy_s/4
    assert heavy_y/(1+heavy_y) > arb(1)/8
    r = 1-vlight/vheavy
    left, right = light_y*(1-r/2), light_y*(1-r/4)
    argument = 1+2*(left-heavy_y)/(heavy_y*(1+left))
    growth = (degree*argument.acosh()).cosh()**2
    tail = (r/4)*(r/4).sqrt()
    first = tail*(right-left)*growth/(arb(1).exp()*(1+light_y)**2)
    other_modes = 159*heavy_y
    heavy_cost_cap = 2*776*(1+256*heavy_s)/(1024-native["x0"])
    return (first-other_modes)/heavy_cost_cap


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    means, levels = {}, {}
    matrices = {}
    for grid in small+large:
        scale, far = grid
        source = six["spectrum"](scale,35,far)
        levels[grid,35] = source
        levels[grid,36] = six["spectrum"](scale,36,far)
        means[grid] = (sum(x.log() for x in source[:9])/9).exp()
        matrices[grid] = normalized(scale,36,far)
        low_band(matrices[grid], levels[grid,36])
    ranges = {16: [], 160000: []}
    inner_sources = []
    ratios, residuals, low_weights = [], [], []
    ground_gaps, opposite_weights, finite_ratios, lighter_small = [], [], [], 0
    for a,b in product(small,large):
        calibration = means[b]/means[a]
        rows = [[calibration*z for z in levels[a,h]] for h in (35,36)]
        rows.extend([levels[b,36], levels[b,35]])
        assert 1 < calibration < arb("1.0001")
        assert arb("1.01")*arb("1.54") < arb("1.56") < arb("1.63") < arb(".99")*arb("1.65")
        assert all(row[0] > arb("1.63") for row in (rows[0],rows[3]))
        va, vb = rows[1][0], rows[2][0]
        assert (va < vb or vb < va) and max(va,vb) < min(rows[1][1],rows[2][1],rows[0][0],rows[3][0])
        lighter_small += int(va < vb)
        vlight, vheavy = min(va,vb), max(va,vb)
        ground_gaps.append(vheavy-vlight)
        opposite_weights.append(1-vlight/vheavy)
        finite_ratios.append(finite_ground_test(vlight,vheavy))
        low_weights.append(abs(rows[2][0]-rows[1][0])*(1/arb("1.56")-1/arb("1.63")))
        signs = (1,-1,1,-1)
        density = sum(sign*sum(row[:9]) for sign,row in zip(signs,rows))
        band = density*(arb(1)/16-arb(1)/400**2)
        assert len(rows[1]) == 43 and len(rows[2]) == 37 and band > 0
        kernels, x0 = native["kernels"], native["x0"]
        target = abs(sum(sign*sum(kernels(1/z,arb(1))[0]-kernels(1/z,x0)[0] for z in row)
                         for sign,row in zip(signs,rows)))
        cap = max(sum(1/(10*z) for z in rows[1]), arb(43)/37*sum(1/(10*z) for z in rows[2]))
        ratios.append(target/(cap*band))
        residuals.append(target-cap*band)
        for g,c in ((a,calibration),(b,arb(1))):
            raised = c*matrices[g]
            raised[6,6] += 3
            raised[7,7] += 3
            inertia = six["spectrum"].__globals__["finite"]["negative_inertia"]
            assert inertia(raised, [arb(1)]*raised.nrows(), arb("1.63")) == 0
            assert c*levels[g,36][8] < arb("10.4")
            for v,values in ranges.items():
                sites = (0,6,7) if v == 16 else (0,)
                strengths = site_source(matrices[g],c,v,sites)
                values.append(strengths[0])
                inner_sources.extend(strengths[1:])
    for v, lo, hi in ((16, "11.6094", "11.6100"), (160000, "159998.46", "160038.66")):
        values = ranges[v]
        assert len(values) == 64 and all(arb(lo) < value < arb(hi) for value in values)
        print("目标平方质量、单站点正源的最小及最大值", v,
              min(x.lower() for x in values).str(12),max(x.upper() for x in values).str(12))
    assert all(x > 1061 for x in ratios) and all(x > arb("2.419e-9") for x in residuals)
    assert all(x > arb("2.0e-9") for x in low_weights)
    assert len(inner_sources)==128 and max(inner_sources) < arb("7.326")
    assert arb("7.326")/(arb("1.56")-arb("1.54")*arb("1.0001")) < 370
    assert (160000-arb("10.4"))/3 > 53329
    print("两个高窗端点同时保留低窗时的强弱比", "<370", ">53329")
    print("单站正源在低窗漏去的绝对色权下界", min(x.lower() for x in low_weights).str(12))
    print("单动量所需小壳整塔权重/窗内目标，最小值", min(x.lower() for x in ratios).str(12))
    print("配平后单侧填窗在该动量的最小残差下界", min(x.lower() for x in residuals).str(12))
    assert lighter_small == 14 and len(ground_gaps) == 32
    assert all(arb("7.3139e-8") < x < arb("7.696e-6") for x in ground_gaps)
    assert all(arb("5.1386e-8") < x < arb("5.407e-6") for x in opposite_weights)
    for label, values in (("两端最低平方质量的间距",ground_gaps),("相反一端必须补入的窗内色权",opposite_weights)):
        print(label,min(x.lower() for x in values).str(14),max(x.upper() for x in values).str(14))
    print("小壳最低层较轻、大壳最低层较轻的网格对",lighter_small,32-lighter_small)
    assert all(x > 38 for x in finite_ratios)
    print("200002 个预定动量处目标与较重端允许上限之比，下界",
          min(x.lower() for x in finite_ratios).str(12))


if __name__ == "__main__":
    verify()
