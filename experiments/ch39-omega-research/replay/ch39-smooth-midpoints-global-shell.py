"""保持原壳与素数二高窗，逐项对比真实零点谱和同一截止的平滑计数中点谱。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
window = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))
control = run_path(str(here/"ch39-smooth-count-gauge-control.py"))
model = run_path(str(here/"ch39-arc-relative-determinant.py"))


def first_midpoint():
    def discrepancy(t):
        return acb(arb(1)/4,t/2).lgamma().imag - t*arb.pi().log()/2 + arb.pi()/2
    left, right = arb(14), arb(15)
    assert discrepancy(left) < 0 < discrepancy(right)
    assert acb(arb(1)/4,left/2).digamma().real > arb.pi().log()
    for _ in range(135):
        midpoint = ((left+right)/2).mid()
        value = discrepancy(midpoint)
        assert not value.contains(0)
        if value < 0:
            left = midpoint
        else:
            right = midpoint
    return left.union(right)


def verify():
    ctx.prec = 192
    distances = Counter(sum((x-y)**2 for x,y in zip(a,b))
                        for a,b in combinations(model["sites"],2))
    s = arb(19)/160
    frequencies = [(arb(2).log()-window["B"]*model["theta"](d)/s, n)
                   for d,n in distances.items()]
    pairs = sum(distances.values())
    total = sum(window["nonprime"](f)*n for f,n in frequencies)
    count = window["count_zeros"](window["HEIGHT"])
    assert count == 72152
    assert control["smooth"](count-1) < window["HEIGHT"] < control["smooth"](count)
    previous = arb(0)
    for n in range(1,count):
        height = first_midpoint() if n == 1 else control["smooth"](n)
        assert previous < height < window["HEIGHT"]
        previous = height
        weight = 2*(height*window["B"]/window["ORDER"]).sinc()**window["ORDER"]
        total -= weight*sum(m*(f*height).cos() for f,m in frequencies)
    residual = total/pairs
    assert arb(".5374393") < residual < arb(".5374394")
    assert residual > arb("1e-16")
    # 两种共同编号对照：把实际表去掉最后一项，或把光滑表补入第 72152 项。
    highest = acb.zeta_zero(count).imag
    smooth_extra = control["smooth"](count)
    influence = max((2*(384/t)**12).upper() for t in (highest, smooth_extra))
    assert influence < arb("2.162e-26")
    print("实际或平滑末一项的最大影响",influence.str(13))
    print("高度截止、平滑中点个数、同一高窗读数",window["HEIGHT"],count-1,residual.str(23))


if __name__ == "__main__":
    verify()
