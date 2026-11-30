"""完整固有时曲线的最少中性连续权及再配平首个截止修正的四场证书。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

repair = run_path(str(Path(__file__).with_name("ch39-color-gravity-neutral-repair.py")))
geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))


def mass(data, upper):
    ticks = 2**144
    def quantize(value, up):
        bound = (value*ticks).upper().ceil() if up else (value*ticks).lower().floor()
        return int(bound.unique_fmpz())
    events = defaultdict(list)
    for g, (ref, target) in enumerate(data):
        for sign, row in ((1, ref), (-1, target)):
            up = upper == (sign > 0)
            for width in row:
                events[quantize(width, up)].append((g, sign*quantize(1/width, up)))
    levels = [0]*len(data)
    area = 0
    last = max(events)
    for end in sorted({0, *events}, reverse=True):
        area += (last-end)*max(levels)
        for i, v in events.get(end, ()):
            levels[i] += v
        last = end
    return arb(area)/ticks**2


def verify():
    data = repair["source"]["endpoints"]()
    lower, upper = (mass(data, flag) for flag in (False, True))
    assert arb(".000253512801599171") < lower and upper < arb(".000253512801599173")
    print("完整曲线的每端最小中性热权包围", lower.str(15), upper.str(15))
    base = [arb(j) for j in range(1, 5)]
    def jacobian(x):
        return arb_mat([[1]*4, [2*t for t in x], [t*(1+2*t.log()) for t in x], [3*t*t for t in x]])
    inverse = jacobian(base).inv()
    radius = arb(".0015")
    box = [x+arb(0, radius) for x in base]
    ident = arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    absolute_rows = repair["absolute_rows"]
    contraction = max(absolute_rows(ident-inverse*jacobian(box)))
    profiles = []
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632,804))+grids(78597, (632,724,804))
    for g, (ref, target) in zip(meshes, data):
        matrix = geometry["normalized"](g[0], 35, g[1])
        # 每条钟边在细分链的第一步，两个端点没有第三个共同邻点。
        for i, j in geometry["clock_links"](g):
            assert all(matrix[i,k].is_zero() or matrix[k,j].is_zero()
                       for k in range(matrix.nrows()) if k not in (i,j))
        def diff(f):
            return sum(f(1/s) for s in target)-sum(f(1/s) for s in ref)
        profiles.append((diff(lambda z:z*z.log()), diff(lambda z:z**2*z.log()), diff(lambda z:z**4)/3))
    shifts = [max(absolute_rows(inverse*arb_mat([[profiles[0][0]-a],[0],[profiles[0][1]-b],[0]])))
              for a,b,_ in profiles]
    assert max(shifts)+radius*contraction < radius
    fourth = [a[2]-b[2] for a in profiles[:4] for b in profiles[4:]]
    assert min(fourth)>23761
    print("四场中心位移、压缩常数、第四热矩在32对的下界",
          max(shifts).str(12), contraction.str(10), min(fourth).str(13))


if __name__ == "__main__":
    verify()
