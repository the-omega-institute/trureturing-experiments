"""全关闭右下型标量的低能交点窗中，第 36 与 41 枚的超弱差分离。"""
from pathlib import Path
from runpy import run_path

from flint import ctx

flow = run_path(str(Path(__file__).with_name("ch39-affine-scale-two-loop.py")))
q, hull = flow["q"], flow["hull"]


def partition(lo, hi, count):
    lo, hi = q(lo), q(hi)
    return [hull(lo+(hi-lo)*k/count, lo+(hi-lo)*(k+1)/count) for k in range(count)]


def verify():
    grids = [flow["actual_grids"]([h]) for h in (36, 41)]
    ctx.prec = 128
    # 在完整五块的一圈斜率中，只有 D 块未开启，超弱差的系数为 −1/15。
    difference = sum(grids[0][0])-sum(grids[1][0])
    baseline = -difference/(30*flow["pi"])
    for yukawa in (False, True):
        bounds = []
        for w in partition("-.24997", "-.24907", 4):
            for length in partition("24.173", "24.235", 4):
                correction = [flow["evolve"](m, w, length, yukawa, 4096, heavy_span=6,
                              closed=(3,), heavy_projection=(1, -1, 0))[3] for m in grids]
                bounds.append((baseline+correction[0]-correction[1]).lower())
        print("轻味汤川、第36枚减第41枚超弱双差下界", yukawa, flow["edges"](min(bounds)), flush=True)
        assert min(bounds) > q(".0035")


if __name__ == "__main__":
    verify()
