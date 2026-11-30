"""六十四个真实零点上，固定物质端谱形的秩与有理质量窗证书。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]
scales = (37257,78597)
heights = range(36,100)


def verify():
    source["native"]["refresh_geometry"]()
    cuts = {}
    for scale in scales:
        ref = six["spectrum"](scale,35,())
        unit = (sum(v.log() for v in ref[:9])/9).exp()
        for h in (35,*heights):
            spectrum = ref if h==35 else six["spectrum"](scale,h,())
            for j,v in enumerate(spectrum):
                cuts[scale,h,j] = unit/v
    gaps, jumps, diagonal = [], [], []
    width = arb(1)/250000
    for h in heights:
        key = (scales[0],h,0)
        t = cuts[key]
        gap = min(abs(t-end) for k,end in cuts.items() if k!=key)
        gaps.append(gap)
        jumps.append(1/t)
        center = arb(int((t*2**40).lower().floor().unique_fmpz()))/2**40
        assert abs(t-center)<arb(2)**-39 and gap > 2*(width+abs(t-center))
        # 左窗积分减右窗积分，所有其他阶梯在两窗上为同一常数。
        diagonal.append((width-abs(t-center))/t)
    print("专属断点与所有其他断点的最小距离、最小跳高",min(gaps).str(12),min(jumps).str(12))
    assert min(gaps)>arb("8.32e-6") and min(jumps)>arb(".23919")
    assert min(diagonal) > 4*len(heights)*arb("3.73e-9")
    print("六十四维对角窗矩阵的最小对角绝对值",min(diagonal).str(12))


if __name__=="__main__":
    verify()
