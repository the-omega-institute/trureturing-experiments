"""完整连续弧上的低九个质量和第十层的统一变分界。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))
q = arb


def verify():
    cover["geometry"]["study"]["source"]["native"]["refresh_geometry"]()
    model = cover["model"]
    n = 64
    base, first_clock, second_clock = cover["centers"](n)
    light_lower, light_upper = None, 0
    for row in first_clock:
        low, high = cover["local_ranges"](cover["center_values"](base+row+second_clock),n)
        floor = int(np.min(low))
        light_lower = floor if light_lower is None else min(light_lower,floor)
        light_upper = max(light_upper,int(np.max(high)))
    assert q(light_lower)/cover["P"] > q(".853")
    assert q(light_upper)/cover["P"] < q("12.145")
    matrix = model["matrix"](0,{})
    counts = Counter(i for edge in model["edges"] for i in edge[:2])
    max_weight = max((model["rho"]*model["theta"](d)).upper() for _,_,d,_ in model["edges"])
    heavy_lower = min((matrix[i,i].real-sum(abs(matrix[i,j]) for j in range(9,19) if j!=i)).lower()
                      for i in range(9,19))
    assert heavy_lower > 950000 and max_weight < q(".00004851") and max(counts.values()) <= 18
    assert cover["row_bound"](cover["block"](matrix,range(9),range(9,19))) <= 10+q("1e-9")
    assert cover["row_bound"](cover["block"](matrix,range(9,19),range(9))) <= 9+q("1e-9")
    # 以 B 的行列和乘积夹住范数平方。为十重站消元后至少保留 .85 的顶点谱隙。
    cross_squared = 91
    assert q(".853")-q(".85")-cross_squared/(heavy_lower-q(".85")) > 0
    # 低阈值采用顶点值线性插值与零端点函数的范数上界。
    assert q(".84")*(1+18*max_weight) < q(".85")
    assert q(".84")*2*max_weight < arb.pi()**2
    # 高阈值只须在九个轻顶点值全零的余维九子空间上成立。
    assert 200000*(1+101*18*max_weight/2) < heavy_lower
    assert 200000*q("1.01")*max_weight < arb.pi()**2
    spread = (q("12.145")/q(".84")).sqrt()
    assert spread < q("3.803") and (q(200000)/q("12.145")).sqrt() > 128
    wide_edges = [d for _,_,d,_ in model["edges"] if d >= 724]
    tenth_upper = arb.pi()**2/(model["rho"]*model["theta"](724))
    assert len(wide_edges) >= 10 and tenth_upper < 220000
    print("轻站矩阵整环面区间",light_lower,light_upper,"分母",cover["P"])
    print("连续弧低九个质量最大比",spread.str(12),"第十与第九质量之比大于 128")
    print("第十个平方质量的上界",tenth_upper.str(14))


if __name__ == "__main__":
    verify()
