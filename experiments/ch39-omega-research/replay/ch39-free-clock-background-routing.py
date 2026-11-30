"""自由站点读数在整双钟环面选择 227 份固定谱的一份。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

free = run_path(str(Path(__file__).with_name("ch39-free-shell-clock-readout.py")))
geometry = free["geometry"]


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grid = (78597, ())
    matrix = geometry["normalized"](grid[0], 35, grid[1])
    margin, _, _ = free["grid_bounds"](grid)
    assert margin > arb(".059")
    dt = free["time"]
    graph = free["clock_graph"](grid, matrix)
    majorant = acb_mat([[dt*abs(z) for z in row] for row in matrix.tolist()]).exp()
    delta, calibration = arb(2)**-22, arb(2)**-24
    samples = 2**148
    failure = arb(0)
    for k, (i, j, d) in enumerate(free["pairs"][grid[0]]):
        assert d == 2
        q = free["leading_coefficient"](graph, i, j, d, (1, 0) if k < 2 else (0, 1))
        scale = abs(q)*dt**4/2
        accuracy = delta*scale
        probability = majorant[i, j].real**2
        failure += 2*(-samples*accuracy**2/(2*probability+2*accuracy/3)).exp()
    assert failure < arb("1e-8")
    depth = 22
    angle = arb.pi()/2*(arb("1.5")*arb.pi()/2**depth + 2*(delta+calibration))/margin
    assert angle < arb(".06")*arb.pi()/2**11
    count = (arb("1.5")*arb.pi() + 2*(delta+calibration)*2**depth)/(2*margin) + 2
    assert count < 65
    print("四组自由读数各自次数、合计失败概率上界、角误差上界、每层每轴中心数上界",
          samples, failure.str(10), angle.str(11), count.str(8))


if __name__ == "__main__":
    verify()
