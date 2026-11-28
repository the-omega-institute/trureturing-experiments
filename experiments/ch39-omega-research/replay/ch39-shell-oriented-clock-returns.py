"""由两个原站在两个谱参数的自然三阶返回辨认两钟的四个有向分量。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

cubic = run_path(str(Path(__file__).with_name("ch39-shell-cubic-clock-returns.py")))
shell, geo = cubic["shell"], cubic["geo"]
settings = [(14,0), (14,4), (9,0), (9,4)]


def row(station, scale):
    edges = shell["edges"]
    assert all(d not in (724,804) for edge,d in edges.items() if station in edge)
    def weight(d):
        if scale == 0:
            return arb(1)
        x = (scale*geo["theta"](d)).sqrt()
        return x/x.sinh()

    amplitudes = {724:acb(0), 804:acb(0)}
    for (i,j),d in edges.items():
        if d not in amplitudes:
            continue
        first = tuple(sorted((station,i)))
        last = tuple(sorted((station,j)))
        if first not in edges or last not in edges:
            continue
        a,b,clock = shell["walk_product"]([station,i,j,station])
        assert clock == {d:1}
        raw = acb(a,arb(3).sqrt()*b)
        amplitudes[d] += 2*(raw/abs(raw))*weight(edges[first])*weight(d)*weight(edges[last])
    u,v = amplitudes.values()
    return [u.real, v.real, u.imag, v.imag]


def returns(clocks):
    matrices = {s:geo["matrix"](s/geo["rho"], clocks) for s in (0,4)}
    return [cubic["moments"](matrices[s], station)[2] for station,s in settings]


def verify():
    ctx.prec = 256
    assert geo["sites"][9] == (7,17,23)
    system = arb_mat([row(station,s) for station,s in settings])
    assert arb("0.00014044") < system.det() < arb("0.00014045")
    assert all(system[i,j].contains(0) for i in (0,1) for j in (2,3))
    print("有向四读数的行列式", system.det().str(14))
    inverse = system.inv()
    gains = [sum(abs(inverse[i,j]) for j in range(4)) for i in range(4)]
    print("单位逐项绝对误差在四坐标上的放大", [g.str(12) for g in gains])
    base = returns({})
    controls = [{724:acb(0,1),804:acb(0,-1)}, {724:acb(-1),804:acb(0,1)}]
    controls.extend(geo["phases"](acb.zeta_zero(n).imag) for n in (11366,11431,2346312,2346314))
    for clocks in controls:
        u,v = (clocks[d] for d in (724,804))
        target = [1-u.real, 1-v.real, u.imag, v.imag]
        measured = arb_mat([[obs-ref] for obs,ref in zip(returns(clocks),base)])
        answer = inverse*measured
        assert all(answer[i,0].overlaps(x) and answer[i,0].rad() < arb("1e-34")
                   for i,x in enumerate(target))


if __name__ == "__main__":
    verify()
