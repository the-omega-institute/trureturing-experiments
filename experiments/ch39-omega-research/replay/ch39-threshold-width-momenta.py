"""原壳前三项低动量系数排除公共非平凡展宽，再标定后的有限动量残差。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def coefficient(k):
    # 4YT 的分布为 Beta(1,3/2)，返回 k 阶对数系数的绝对值。
    moment = prod(arb(2*j)/(2*j+3) for j in range(1, k+1))
    return moment / (2*k*4**k)


def verify():
    data = source["endpoints"]()
    # 同时覆盖已证临界值及给出可行上界的展宽。
    width = arb(".20410324", ".000000021")
    squared = width*width
    shift = (1-4*squared)/(1-squared)
    weight = (1-squared)**2/(1-4*squared)
    ratio3 = (1-4*squared)**2/((1-squared)*(1-9*squared))
    ratio4 = weight*shift**4/(1-16*squared)
    location = arb(2)**-32
    gaps = []
    moments = [[], [], []]
    for a in data[:4]:
        for b in data[4:]:
            pos, neg = a[0]+b[1], a[1]+b[0]
            vals = [abs(sum(z**k for z in pos)-sum(z**k for z in neg)) for k in (1, 2, 3)]
            for bucket, val in zip(moments, vals):
                bucket.append(val)
            leading = (ratio3-1)*coefficient(3)*vals[2]*location**3
            remainder = (1+ratio4)*coefficient(4)*sum(z**4 for z in pos+neg)*location**4
            gaps.append(leading-remainder)
    assert all(min(row) > 0 for row in moments)
    assert ratio3 > arb("1.15936") and min(gaps) > arb("2.24e-39")
    print("三项跨壳阈值矩绝对值的最小值", [min(row).str(9) for row in moments])
    print("再标定后第三系数倍率、x=2^-32 处三十二对的最小响应差下界",
          ratio3.str(9), min(gaps).str(10))


if __name__ == "__main__":
    verify()
