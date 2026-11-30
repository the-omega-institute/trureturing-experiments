"""原十九站高斯作用沿真实高度钟向量的 Ward 曲率与十一处高能交点。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

here = Path(__file__).resolve().parent
shell = run_path(str(here / "ch39-arc-relative-determinant.py"))
returns = run_path(str(here / "ch39-negative-clock-return-sources.py"))
charges = (1, -4, 6, 2, -3)
multiplicities = (6, 3, 1, 3, 2)
heights = (36, 236, 1138, 1342, 1649, 2183, 3539, 4725, 5457, 6447, 7975)


def trace_real(matrix):
    tr = sum(matrix[i, i] for i in range(matrix.nrows()))
    assert tr.imag.contains(0)
    return tr.real


def clock_kernel_and_derivatives(height, charge, site_gauge=False):
    phases = shell["phases"](height)
    clocks = {724: shell["a"], 804: shell["b"]}
    h = shell["matrix"](0, {})
    current, contact = acb_mat(19, 19), acb_mat(19, 19)
    for i, j, d, transport in shell["edges"]:
        h[i, j] = -(transport*phases.get(d, 1))**charge
        h[j, i] = h[i, j].conjugate()
        # 取站点相位 U_s(j,j)=exp(i*s*j) 检查随 s 改变的站点坐标。
        rate = charge*clocks.get(d, 0) + (i-j if site_gauge else 0)
        current[i, j] = acb(0, rate)*h[i, j]
        contact[i, j] = -rate**2*h[i, j]
        current[j, i] = current[i, j].conjugate()
        contact[j, i] = contact[i, j].conjugate()
    for k in range(1, 20):
        minor = acb_mat([[h[i, j] for j in range(k)] for i in range(k)]).det()
        assert minor.imag.contains(0) and minor.real > 0
    return h, current, contact


def clock_curvature(height, charge, site_gauge=False):
    h, current, contact = clock_kernel_and_derivatives(height, charge, site_gauge)
    g = h.inv()
    gj = g*current
    seagull = trace_real(g*contact)
    connected = trace_real(gj*gj)
    assert connected > 0
    return seagull, connected, seagull-connected


def verify():
    original = returns["expected_ratios"]
    rates = {n: arb(original[n][1], arb(".000001"))**2 if n in original else arb(1)
             for n in heights}
    table = {}
    for n in heights:
        t = acb.zeta_zero(n).imag
        row = [clock_curvature(t, q) for q in charges]
        table[n] = [components[2] for components in row]
        if n in (36, 5457):
            alt = clock_curvature(t, 1, site_gauge=True)
            assert abs(alt[0]-row[0][0]) > 1 and abs(alt[1]-row[0][1]) > 1
            assert alt[2].overlaps(row[0][2]) and (alt[2]-row[0][2]).abs_upper() < arb("1e-28")
            print(n, "荷一接触项、连通电流项、曲率", *(x.str(11) for x in row[0]))
    for k in range(5):
        assert table[36][k] > 0 and table[1138][k] > 0
    gains = [a/b for a, b in zip(table[5457], table[36])]
    print("5457 相对于 36 的五个曲率倍率", *(x.str(11) for x in gains))
    assert arb(".82001") < gains[0] < arb(".82002")
    assert all(r < gains[0] for r in gains[1:])
    # 先固定 36 归一，再允许任意正的共同总量。两者的投影只用实际核对的两行。
    v = {n: rates[n]*table[n][0] for n in heights}
    assert all(v[5457] < a for n, a in v.items() if n != 5457)
    assert all(v[1138] > a for n, a in v.items() if n != 1138)
    anchored = 1-v[5457]/v[36]
    assert v[1138]/v[36]-1 < anchored
    for k in range(1, 5):
        assert table[5457][k]*table[1138][0] < table[5457][0]*table[1138][k]
    free = (v[1138]-v[5457])/(v[1138]+v[5457])
    assert arb(".31555") < anchored < arb(".31557")
    assert arb(".18789") < free < arb(".18791")
    mult = 2/(v[1138]+v[5457])
    for n, value in v.items():
        if n not in (1138, 5457):
            assert abs(mult*value-1) < free
        gen = sum(w*x for w, x in zip(multiplicities, table[n]))
        if n in (3539, 4725, 7975):
            assert gen < 0
        else:
            assert gen > 0
        print(n, "荷一归一增益、修正平方比、按表示维数相加的曲率",
              (table[n][0]/table[36][0]).str(10), (value/v[36]).str(9), gen.str(11))
    print("第 36 枚归一及自由总量的最佳最坏误差", anchored.str(9), free.str(9))
    print("自由总量达到点的荷一系数", mult.str(9))


if __name__ == "__main__":
    verify()
