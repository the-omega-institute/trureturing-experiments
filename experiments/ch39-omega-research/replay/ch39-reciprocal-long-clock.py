"""允许独立收发校相时，十二条长边的互易两向输运与最少破缺边数。"""
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def consistent(nodes, arrows, order):
    # 势差单位为一个双倍钟角。order=0 表示无整数周期。
    graph = {j: [] for j in nodes}
    for j,k in arrows:
        graph[j].append((k,1))
        graph[k].append((j,-1))
    labels = {}
    for seed in nodes:
        if seed in labels:
            continue
        labels[seed] = 0
        pending = [seed]
        while pending:
            j = pending.pop()
            for k,step in graph[j]:
                value = labels[j] + step
                if k not in labels:
                    labels[k] = value
                    pending.append(k)
                else:
                    residual = labels[k] - value
                    if (residual % order if order else residual) != 0:
                        return False
    return True


def midpoint(u,v):
    total = u + v
    assert abs(total) > 0
    return total/abs(total)


def verify():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 192
    sides = {i:{} for i in range(6)}
    for i,j,d,_ in geo["edges"]:
        if d in (724,804):
            sides[i][d] = j
    inner = sorted({j for row in sides.values() for j in row.values()})
    arrows = tuple((row[724],row[804]) for row in sides.values())
    assert len(arrows) == 6 and set(arrows) == set(permutations(inner,2))
    for order,answer in [(0,4),(1,0),(2,2),(3,3),(4,4),(5,4),(6,4)]:
        kept = max(k for k in range(7) for subset in combinations(arrows,k)
                   if consistent(inner,subset,order))
        assert 6-kept == answer
    pi = arb.pi()
    cube = acb(0,2*pi/3).exp()
    for n in (1,19,35,11430,11431,11432,964890,27804036):
        phases = geo["phases"](acb.zeta_zero(n).imag)
        u = (phases[804]/phases[724])**2
        delta = abs(u.arg())
        assert all(abs(u**j-1) > arb(".001") for j in (1,2,3))
        if delta < 2*pi/3:
            station = {i:acb(1) for i in inner}
            predicted = delta/4
        else:
            assert delta > 2*pi/3
            station = {j:cube**k for k,j in enumerate(inner)}
            predicted = (4*pi/3-delta)/4
        errors = []
        for i,row in sides.items():
            station[i] = midpoint(*(station[j]*phases[d]**2 for d,j in row.items()))
            for d,j in row.items():
                forward,reverse = phases[d],phases[d].conjugate()
                reciprocal = midpoint(forward/station[i],reverse/station[j])
                errors.extend([abs((station[i]*reciprocal/forward).arg()),
                               abs((station[j]*reciprocal/reverse).arg())])
        assert all(e.upper() <= predicted.upper() + arb("1e-45") for e in errors)
        assert any(e.overlaps(predicted) for e in errors)
        assert predicted > 0
        print("零点、互易两向最优最大角误差（度）、最少方向不对称长边",
              n,(180*predicted/pi).str(13),4)


if __name__ == "__main__":
    verify()
