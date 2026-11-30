"""闭合五链的相位行列式次数、第 128 枚正零点的反向方盒与面积。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
closed = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))


def verify():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    degrees = []
    for axis in range(2):
        row_bound = dict.fromkeys(sites, 0)
        for (x, direction), address in edges.items():
            y = closed["shift"](x, closed["STEPS"][direction])
            for site in (x, y):
                row_bound[site] = max(row_bound[site], abs(address[axis]))
        degrees.append(4 * sum(row_bound.values()))
    assert degrees == [1876, 1384]
    print("Laurent 指数的分坐标绝对值上界", degrees, "总变差估计的常数", 4 * sum(degrees), flush=True)

    base, error, coeff = closed["base_candidate"](sites)
    inertia_gap = closed["prior"]["inertia_gap"]
    free, free_gap = inertia_gap(base)
    assert free == [518, 518] and free_gap > error
    print("自由压缩负正惯性与逆误差上界", free, error.upper().str(12), flush=True)
    radius = arb(1) / 10000
    a, b = closed["prior"]["search"]["clocks"](128)
    principal = [acb(0, angle).exp().arg() for angle in (a, b)]
    assert abs(principal[0]) > radius and abs(principal[0]) + radius < arb.pi()
    print("第 128 枚正零点双角主值", [v.str(16) for v in principal], flush=True)
    step_bounds = [max(abs(p)+abs(q) for (x, j), (p, q) in edges.items() if j == direction)
                   for direction in range(5)]
    assert step_bounds == [3, 3, 2, 2, 5]
    offset = {site: 4*i for i, site in enumerate(sites)}
    for power, expected in ((1, 0), (3, 3)):
        block = base*1
        for (x, j), (p, q) in edges.items():
            source = offset[x]
            target = offset[closed["shift"](x, closed["STEPS"][j])]
            hop = coeff[j] * (acb(0, power*(p*a + q*b)).exp() - 1)
            for s, t in product(range(4), repeat=2):
                block[source+s, target+t] += hop[s, t]
                block[target+t, source+s] += hop[s, t].conjugate()
        counts, gap = inertia_gap(block)
        index = counts[0] - free[0]
        assert index == expected and gap-error > 2*sum(step_bounds)*power*radius
        print("线幂、负正惯性、净指数与真实 Schur 谱隙下界", power, counts, index,
              (gap-error).lower().str(14), flush=True)
    for zero, width in ((38, arb(15)/100000), (128, radius)):
        print("正反两角盒的归一面积", zero, (2*(width/arb.pi())**2).str(15), flush=True)


if __name__ == "__main__":
    verify()
