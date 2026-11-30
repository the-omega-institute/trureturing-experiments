"""在固定对数编号滞后，认证两个端点命中而中间编号失配的正面积。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
positive = run_path(str(ROOT / "ch39-adjacent-phase-density-lower-six-boxes.py"))


def verify():
    ctx.prec = 384
    baseline = positive["baseline"]
    square = baseline["square"]
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    ref_height, left, right = [baseline["indexed_height"](data, n) for n in (35, 48067, 48068)]
    assert left < right
    model, reference = square["geometry"](ref_height)
    radius = arb(positive["RADIUS"])
    assert positive["RADIUS"] == "0.006"
    middle = model["phases"]((left + right)/2)
    tables = square["tables_for"](model, reference, middle, radius)
    excluded, contained = square["decade"]["classify"](tables, None)
    assert excluded > 0 and contained == 0
    theta = model["theta"]
    rates = [theta(key)-theta(244) for key in square["keys"]]
    centered_lag = (right-left)/(2*arb.pi())
    assert arb(".05190284726") < centered_lag < arb(".05190284727")
    centers = [[model["phases"](t)[key].arg() for key in square["keys"]] for t in (left, right)]
    # 两个矩形分别位于正起点盒与负终点盒内。第一坐标的圆周距离足以将它们分开。
    assert 2*radius < abs(centers[0][0]+centers[1][0]) < arb.pi()
    exact_area = 2*(radius/arb.pi())**2
    assert exact_area > arb(".0000072951252")
    rational_lag = arb(13)/250
    drift = 2*arb.pi()*rational_lag - (right-left)
    widths = [2*radius-abs(rate*drift) for rate in rates]
    assert min(width.lower() for width in widths) > 0
    area = 2*widths[0]*widths[1]/(2*arb.pi())**2
    assert area > arb(".0000069722396")
    print("中点盒全窗排除数", excluded, "精确对齐时的滞后与起点面积",
          centered_lag.str(15), exact_area.str(15))
    print("滞后 13/250，两起点矩形共同的边长及其合计归一面积",
          *(w.str(15) for w in widths), area.str(15))


if __name__ == "__main__":
    verify()
