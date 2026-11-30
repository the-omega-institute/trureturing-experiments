"""原一圈参数上，允许范数有界的新汤川矩阵并计入规范反馈。"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent
flow = run_path(str(root / "ch39-affine-scale-two-loop.py"))
vertices = run_path(str(root / "ch39-baryon-triality-yukawa-directions.py"))


def trace_bounds(cap, weights=None):
    weights = flow["monitor"] if weights is None else weights
    # 每一类标准模型 Weyl 场的三代分量共同参与算子迹。
    maxima = [F(0)]*3
    negative, positive = F(0), F(0)
    for name, (color, weak, _) in vertices["fields"].items():
        dim = 3*abs(color)*weak
        double_leg = vertices["gauge_row"](name, name)
        row = [dim*c/2 for c in double_leg]
        maxima = [x+y for x, y in zip(maxima, row)]
        coeff = flow["dot"](weights, row)
        negative += min(0, coeff)
        positive += max(0, coeff)
    assert maxima == [6, 6, 6]
    if weights == flow["monitor"]:
        assert (negative, positive) == (-1206, 1206)
    hull, q = flow["hull"], flow["q"]
    return [hull(0, q(v)*cap) for v in maxima]+[hull(q(negative)*cap, q(positive)*cap)]


def verify():
    w, length = flow["one_loop_point"]()
    masses = flow["actual_grids"](range(36, 44))
    for cap, lower in ((4*flow["pi"], "1.01"), (flow["q"](45), ".117")):
        rows = trace_bounds(cap)
        correction = flow["evolve"](masses, w, length, True, 768, heavy_yukawa_rows=rows)
        residual = correction[0]-correction[1]
        assert residual > flow["q"](lower)
        print("总汤川平方算子范数上限、带规范反馈的超弱逆耦合差",
              flow["edges"](cap), flow["edges"](residual))


if __name__ == "__main__":
    verify()
