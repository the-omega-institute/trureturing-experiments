"""七个固定 Dirac 质量在真实零点同时插值有限色、牛顿与真空读数。"""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]


def scalar(q, x):
    b = 1 + 4/(q*x)
    root = b.sqrt()
    return b*root*(1/root).atanh()-b-arb(1)/3


def dirac_series(q, x):
    # 4T 的 k 阶矩是 (2)_k/(5/2)_k，交错级数误差不超过下一项。
    a = q*x/4
    assert 0 < a and a < 1
    moment_power = arb(1)
    value = arb(0)
    for k in range(1, 121):
        moment_power *= a*2*(k+1)/(2*k+3)
        value += (-1)**(k-1)*moment_power/(2*k)
    return value + arb(0, moment_power*a/242)


def dirac(q, x):
    b = 1 + 4/(q*x)
    root = b.sqrt()
    return b/2-arb(4)/3 + (3-b)*root*(1/root).atanh()/2


def verify():
    source["native"]["refresh_geometry"]()
    q0 = arb(1)/16
    probes = [arb(1)/4, arb(1)]
    cutoffs = [arb(1), arb(2)]
    for q in [q0, *probes]:
        assert dirac(q,arb(1)).overlaps(dirac_series(q,arb(1)))
    widths = [arb(2)**j for j in (-6, -2, 0, 1, 4, 7, 14)]
    rows = [[arb(1)]*len(widths)]
    for order in (2, 3):
        for u in cutoffs:
            rows.append([(u/x).expint(order)/u**(order-1) for x in widths])
    rows.extend([[dirac(q,x)-dirac(q0,x) for x in widths] for q in probes])
    matrix = arb_mat(rows)
    assert not matrix.det().contains(0)
    inverse = matrix.inv()
    shifts = []
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    for scale, far in grids:
        reference = six["spectrum"](scale,35,far)
        unit = (sum(z.log() for z in reference[:9])/9).exp()
        def readings(values):
            xs = [unit/v for v in values]
            base = sum(scalar(q0,x) for x in xs)
            return [sum(scalar(q,x) for x in xs)-base for q in probes]
        baseline = readings(reference)
        for h in range(36,44):
            target = readings(six["spectrum"](scale,h,far))
            rhs = arb_mat([[0]]*5+[[a-b] for a,b in zip(baseline,target)])
            shift = inverse*rhs
            assert all(v.contains(0) for row in (matrix*shift-rhs).tolist() for v in row)
            shifts.append([row[0] for row in shift.tolist()])
    weights = [max(arb(0), *(-v for v in col)) for col in zip(*shifts)]
    budget = sum(weights)
    print("七点矩阵行列式、九十六端点的充分共同 Dirac 谱权", matrix.det().str(10),budget.str(14))
    assert len(shifts) == 96 and budget < arb("1.84")
    holdout = [(3/x).expint(2)/12 for x in widths]
    remaining = [sum(a*b for a,b in zip(change, holdout)) for change in shifts]
    spread = max(remaining)-min(remaining)
    print("第三个截止上的牛顿读数极差", spread.str(14))
    assert spread > arb("0.0000904004")
    print("各位置所需公共背景", [w.str(8) for w in weights])


if __name__ == "__main__":
    verify()
