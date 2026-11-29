"""固定正耦合与任意有限空间体积下最低可见激发能的九高度窗口。"""

from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb

previous = run_path(str(Path(__file__).with_name("ch39-shell-lowest-visible-pole.py")))


def mass_shift(squared_gap):
    return sum(comb(3, k)/(squared_gap+4+4*k).sqrt() for k in range(4))/16


def verify():
    heights = {}
    for z in range(35, 44):
        roots = [previous["model"]["density_spectrum"](arb(0), d, z, far)[0]
                 for d, grids in zip((37257, 78597), previous["options"]) for far in grids]
        heights[z] = (min(v.lower() for v in roots), max(v.upper() for v in roots))
    order = sorted(heights, key=lambda z: float(heights[z][0]))
    assert order == [39, 40, 36, 38, 42, 43, 41, 37, 35]
    critical = []
    margins = []
    coupling = arb(".01")
    for left, right in zip(order, order[1:]):
        lower, upper = heights[left]
        next_lower = heights[right][0]
        coefficient = mass_shift(lower)
        critical.append(((next_lower-upper)/coefficient).lower())
        margins.append((next_lower.sqrt()-(upper+coupling*coefficient).sqrt()).lower())
    print("相邻窗口仍可分开的共同耦合上界下界", min(critical))
    print("耦合 0.01 时激发能分隔与各非最高窗口的谱权下界", min(margins),
          1-coupling/min(critical))
    print("最紧的一对", order[critical.index(min(critical)):critical.index(min(critical))+2])
    assert min(critical) > arb(".0654") and min(margins) > arb(".00342")
    assert 1-coupling/min(critical) > arb(".847")


if __name__ == "__main__":
    verify()
