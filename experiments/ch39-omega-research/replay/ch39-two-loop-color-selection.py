"""一个 Abelian Wilson 回路的二阶扭点障碍与两个三角实物读数的精度。"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

root = Path(__file__).resolve().parent
thermal = run_path(str(root/"ch39-thermal-phase-color-background.py"))
geom = thermal["cover"]["geometry"]
walk = run_path(str(root/"ch39-shell-shortest-flux.py"))


def sign_conflicts():
    geom["study"]["source"]["native"]["refresh_geometry"]()
    scale, far = 37257, ()
    reference = geom["six"]["spectrum"](scale,35,far)
    unit = (sum(v.log() for v in reference[:9])/9).exp()
    original = geom["normalized"](scale,35,far)
    phases = geom["model"]["phases"](acb.zeta_zero(35).imag)
    links = geom["clock_links"]((scale,far))
    kinds = [d for _,_,d,_ in geom["model"]["edges"] if d in phases]
    signs = list(product((1,-1),repeat=2))
    events = defaultdict(list)
    down = geom["study"]["source"]["downward"]
    for v in reference:
        events[-down(-unit/v)].append((4,-down(-v/unit)))
    for k,(a,b) in enumerate(signs):
        m = acb_mat(original)
        for (i,j),d in zip(links,kinds,strict=True):
            m[i,j] *= (a if d==724 else b)/phases[d]
            m[j,i] = m[i,j].conjugate()
        values = m.eig(multiple=True)
        assert all(v.imag.contains(0) and v.real>0 for v in values)
        for v in values:
            events[down(unit/v.real)].append((k,down(v.real/unit)))
    active, areas, last = [0]*5, [0]*3, max(events)
    for end in sorted({0,*events},reverse=True):
        for k in range(1,4):
            areas[k-1] += (last-end)*max(0,max(active[0],active[k])-active[4])
        for k,v in events.get(end,()):
            active[k] += v
        last=end
    lower = [arb(a)/geom["study"]["ticks"]**2 for a in areas]
    assert all(v>b for v,b in zip(lower,map(arb,("1.5056","1.5066","1.1769"))))
    print("平相位与翻转第二、第一、两钟所需共同色权的下界",[v.str(12) for v in lower])


def verify():
    sign_conflicts()
    for loop,kind,expected in [((14,0,7,14),724,(30,1)),((14,0,8,14),804,(69,-2))]:
        a,b,exponents = walk["walk_product"](loop)
        assert (a,b)==expected and exponents=={kind:1}
    # 给有理权重输入两只钟的近似复坐标，允许不在单位圆上。
    dilation = arb(53)/50
    max_good, min_bad = [], []
    for d in range(8,12):
        scale = arb(7*2**d)/22
        error = scale*(arb(2)**-31+arb(2)**-21)
        max_good.append(2*(1+error)**16)
        ratio = (arb(3141)/1000)*7/22
        min_bad.append((ratio*(dilation-dilation**3*(arb(22)/(7*2**d))**2/24)-error)**16)
    leakage = 101602*((1+max(max_good))/(1+min(min_bad)))**200
    assert leakage < arb("6.28e-9") < arb(1)/10**8
    print("两路各允许 2^-21 复误差时错窗微态总权上界",leakage.str(12))


if __name__=="__main__":
    verify()
