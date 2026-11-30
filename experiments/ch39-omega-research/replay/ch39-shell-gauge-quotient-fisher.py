"""商去随高度变化的站点相位，计算原复高斯物质的 Fisher 度量。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))


def geometry(h, current):
    g = h.inv()
    gj = g*current
    total = ward["trace_real"](gj*gj)
    n = h.nrows()-1
    # 末站的规范速度设为零，剔除对所有站点取同一相位的自由度。
    gram = arb_mat([[2*(g[i,j]*h[j,i]).real-2*int(i==j) for j in range(n)] for i in range(n)])
    change = arb_mat([[2*gj[i,i].imag] for i in range(n)])
    return gj, total, gram, change


def fisher(t, charge, site_gauge=False):
    h, current, _ = ward["clock_kernel_and_derivatives"](t, charge, site_gauge)
    _, total, gram, change = geometry(h, current)
    coefficients = gram.solve(change)
    projected = total - (change.transpose()*coefficients)[0,0]
    assert 0 < projected < total
    return projected


def readings():
    rows = {}
    for h in ward["heights"]:
        t = acb.zeta_zero(h).imag
        vals = [fisher(t,q) for q in ward["charges"]]
        if h in (36,5457):
            assert abs(vals[0]-fisher(t,1,True)) < arb("1e-26")
        rows[h] = vals
    return rows


def best_positive(rows, anchored, active, signs):
    rates = ward["returns"]["expected_ratios"]
    matrix = {}
    delta = arb(0)
    for h, row in rows.items():
        ratio = arb(rates[h][1])**2 if h in rates else arb(1)
        if h in rates:
            true = arb(rates[h][1], arb(".000001"))**2
            delta = delta.max(abs(true/ratio-1))
        matrix[h] = [ratio*v/ref for v,ref in zip(row, rows[36])]
    chosen = (0,2)
    constraints = [[matrix[h][j] for j in chosen] + [s] for h,s in zip(active,signs)]
    if anchored:
        constraints.append([1,1,0])
    system = arb_mat(constraints)
    a, b, eps = system.solve(arb_mat([[1],[1],[1]])).entries()
    assert a>0 and b>0
    for h, row in matrix.items():
        if h not in active:
            assert abs(1-a*row[0]-b*row[2]) < eps
    dual = system.transpose().solve(arb_mat([[0],[0],[1]])).entries()
    assert all(d*s>0 for d,s in zip(dual,signs))
    offset = dual[-1] if anchored else 0
    for j in (1,3,4):
        assert sum(d*matrix[h][j] for d,h in zip(dual,active)) + offset < 0
    band = eps + arb(0,((1+eps)*delta).upper())
    print("固定参考" if anchored else "自由总量","计入原速度误差的最优最坏误差",
          band.str(10), "荷一与荷六归一系数", a.str(9), b.str(9))
    return band


if __name__ == "__main__":
    rows = readings()
    print("五种荷在5457相对36的正读数", *[(x/y).str(8) for x,y in zip(rows[5457],rows[36])])
    fixed = best_positive(rows, True, (6447,7975), (-1,-1))
    free = best_positive(rows, False, (1138,6447,7975), (1,-1,-1))
    assert arb(".10172") < fixed < arb(".10174") and arb(".05664") < free < arb(".05666")
