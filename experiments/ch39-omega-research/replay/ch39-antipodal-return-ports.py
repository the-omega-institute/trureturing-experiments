"""固定正向端口，分类十二条时钟边反向读出所需的对跖端口。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def passes_cycles(edges, flips):
    # 去掉反向目标 -θ_d 后边上的残差为 π 或 2θ_d。
    # π, θ244, θ724, θ804 有理独立，四个整数系数可逐项对账。
    graph = [[] for _ in flips]
    for i,j,d in edges:
        residual = (1,0,0,0) if flips[i] != flips[j] else (
            0, 2*int(d == 244), 2*int(d == 724), 2*int(d == 804))
        graph[i].append((j,residual))
        graph[j].append((i,tuple(-x for x in residual)))
    station = {0:(0,0,0,0)}
    pending = [0]
    while pending:
        i = pending.pop()
        for j,step in graph[i]:
            label = tuple(a+b for a,b in zip(station[i],step,strict=True))
            if j in station:
                if station[j] != label:
                    return False
            else:
                station[j] = label
                pending.append(j)
    assert len(station) == len(flips)
    return True


def verify():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 192
    sites = geo["sites"]
    outer, inner = set(range(6)), {6,7,8}
    edges = [(i,j,sum((a-b)**2 for a,b in zip(sites[i],sites[j],strict=True)))
             for i in sorted(outer) for j in sorted(inner)]
    assert all(sorted(d for x,_,d in edges if x == i) == [244,724,804] for i in outer)
    for classes in [(724,804), (244,724,804)]:
        links = [edge for edge in edges if edge[2] in classes]
        solutions = [tuple(j for j,b in enumerate(bits) if b) for bits in product((0,1),repeat=9)
                     if passes_cycles(links,bits)]
        assert set(solutions) == {tuple(sorted(inner)),tuple(sorted(outer))}
        print("平方弦长、512 种指派中通过的两组对跖端口",classes,solutions)
    # 对跖在球半径相同的三维整数壳上取坐标负值，核对实际反向弧长。
    for i,j,d in edges:
        opposite = tuple(-x for x in sites[j])
        cosine = arb(sum(x*y for x,y in zip(sites[i],opposite,strict=True)))/geo["R"]
        assert cosine.acos().overlaps(arb.pi()-geo["theta"](d))
    for n in (1,19,35,11430,11431,11432,964890,27804036):
        h = acb.zeta_zero(n).imag
        original = geo["phases"](h)
        for d in (724,804):
            forward = acb(0,h*(geo["theta"](d)-geo["theta"](244))).exp()
            backward = acb(0,h*((arb.pi()-geo["theta"](d))-(arb.pi()-geo["theta"](244)))).exp()
            assert forward.overlaps(original[d]) and backward.overlaps(original[d].conjugate())
    print("核对三间距以及八个实际零点的正反相位")


if __name__ == "__main__":
    verify()
