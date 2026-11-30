"""从两个欧氏能量的连续弧边矩阵和 27 的通带恢复完整对角壳。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))


def measured_ratio(first, fourth, reference, clock, error):
    # 只用矩阵条目以及两个标记端点对。非零项给出活动边。
    factor = (1+error)/(1-error)
    uncertainty = (1/factor).union(factor)
    lengths = {}
    for i, j in combinations(range(first.nrows()), 2):
        if fourth[i,j].is_zero():
            assert first[i,j].is_zero()
            continue
        ratio = uncertainty*abs(first[i,j])/abs(fourth[i,j])
        assert ratio > 1
        lengths[i,j] = ratio.acosh()**2
    shortest = arb(min(v.lower() for v in lengths.values())).union(
        min(v.upper() for v in lengths.values()))
    gap = lengths[clock]-lengths[reference]
    assert gap > 0
    return shortest/gap, len(lengths)


def verify():
    ctx.prec = 160
    # 标签来自既有模型的几何接线。反演函数不接收弦长、角度或 rho。
    tags = {d:(i,j) for i,j,d,_ in model["edges"] if d in (244,724)}
    s = arb(10000)
    band = ((arb(27).log()-arb(1)/32)/8, (arb(27).log()+arb(1)/32)/8)
    small = 2*((arb(8)/675).sqrt()/2).asin()
    large = 2*((arb(24)/1681).sqrt()/2).asin()
    rlo, rhi = arb(27)/100, arb(287)/1000
    assert small < rlo*band[0] < rhi*band[1] < large
    assert abs(8*model["a"]-arb(27).log()) < arb(1)/32
    for h in (35, 36):
        angles = model["phases"](acb.zeta_zero(h).imag)
        first, fourth = (model["matrix"](energy,angles) for energy in (s,4*s))
        ratio, edge_count = measured_ratio(first,fourth,tags[244],tags[724],arb(0))
        assert edge_count == 135
        assert rlo < arb(".28564117669125") < ratio < arb(".28564117669127") < rhi
        inferred_min = (ratio*band[0]).union(ratio*band[1])
        assert arb(".11656") < inferred_min < arb(".11880")
        noisy, _ = measured_ratio(first,fourth,tags[244],tags[724],arb("1e-5"))
        assert rlo < noisy < rhi
        print("逐边各能量独立相对误差 1e-5 的比值", noisy.str(15,more=True))
        print("零点、活动边数、无量纲响应比、用27恢复的最短角范围",
              h, edge_count, ratio.str(16), inferred_min.str(14,more=True))
    print("比值只读到 [0.270,0.287] 时最短角仍在", (rlo*band[0]).str(14), (rhi*band[1]).str(14))


if __name__ == "__main__":
    verify()
