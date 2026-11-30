"""原壳最短圆弧对低能两圈交点奇点的有限质量延拓。"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb

flow = run_path(str(Path(__file__).with_name("ch39-affine-scale-two-loop.py")))


def verify():
    model = flow["native"]["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    sites = model["sites"]
    radii = {sum(x*x for x in p) for p in sites}
    chords = [sum((x-y)**2 for x,y in zip(a,b)) for a,b in combinations(sites,2)]
    shortest = min(chords)
    assert len(sites) == 19 and radii == {867} and shortest == 12 and chords.count(12) == 3
    cosine = 1-F(shortest, 2*867)
    assert cosine == F(287,289)
    phase = acb(arb(287)/289, 24*arb(2).sqrt()/289)
    assert (abs(phase)-1).contains(0)
    # 实二次在奇点只可能取四组插值数据，相应倍率由有理数决定。
    alternatives = []
    for u, e in product((F(1,4),F(-1,4)), (F(9,4),F(-9,4))):
        den = 9+18*u-2*e
        if den:
            alternatives.append(abs((24-2*u+3*e)/den))
    assert len(alternatives) == 3 and max(alternatives) < 4
    masses, high = flow["actual_grids"](range(36,44))
    assert max(x.upper() for x in masses).exp() < arb(".11")
    assert min(x.lower() for x in masses).exp() > arb(".0309") and high.exp() > 1
    witness = flow["native"]["six"]["spectrum"](78597,39,())[0].sqrt()/32
    assert witness < arb(".03224")
    lam = flow["q"]((1-cosine)/shortest)
    assert (1734*lam-1).contains(0)
    for k in range(32):
        w = -arb(251)/1000 + flow["hull"](k,k+1)/16000
        u, e = 1+5*w, 1-5*w
        # 二次插值于 −1、4、−6。避免把两项中同一 w 的宽度重复引入分母。
        den = 1+4*w+18*u*(phase-1)/25
        num = 1-w-2*u*(phase-1)/25
        complex_ratio = abs(num/den)
        real_ratio = abs((1-w+24*lam)/(1+4*w-36*lam))
        assert 57 < complex_ratio < 60 and 50 < real_ratio < 76
        for chord in sorted(set(chords)):
            # 对实 a,b，|a+b(ζ−1)|²=a²+2b(b−a)(1−Re ζ)。
            def squared(a, b):
                return a*a+2*b*(b-a)*arb(chord)/1734
            ratio_squared = squared(1-w, -2*u/25)/squared(1+4*w, 18*u/25)
            if chord in (12,32):
                assert arb(".0309")**2*ratio_squared > 1
            else:
                assert witness**2*ratio_squared < 1
    assert sorted(set(chords))[:3] == [12,32,52]
    print("最小弦平方、出现条数、圆弧相位实部", shortest, chords.count(shortest), cosine)
    print("奇点处其余实二次分支的质量倍率", sorted(alternatives))
    print("连续有限质量因子的最低次数：复二次，实三次。倍率范围 (57,60)、(50,76)。")
    print("只旋转 U 插值相位时，在全部高度保持 D 关闭的弦平方与各自条数",
          [(d, chords.count(d)) for d in (12,32)])


if __name__ == "__main__":
    verify()
