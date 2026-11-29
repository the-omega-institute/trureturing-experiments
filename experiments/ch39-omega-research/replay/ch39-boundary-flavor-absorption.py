"""核验三边界站对完整轻味矩阵的插值范数与异高度行列式检验。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

root = Path(__file__).parent
local = run_path(str(root/"ch39-unmarked-site-chord-response.py"))
inputs = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
boundary = local["shell"]["boundary_sites"]()


def restriction(height, charge):
    frame = local["light_basis"](height,charge)[1]
    return acb_mat([[frame[i,k] for k in range(3)] for i in boundary])


def volume_bounds(center, ratio_of_charges=False):
    parts = 64
    radius = arb(1)/(200*parts)
    values = []
    for i in range(parts):
        height = center+(2*i+1-parts)*radius+arb(0,radius.upper())
        up = abs(restriction(height,4).det())
        factor = (1/abs(restriction(height,-2).det()) if ratio_of_charges
                  else abs(restriction(height,1).det()))
        values.append(up*factor)
    return min(x.lower() for x in values).union(max(x.upper() for x in values))


def verify():
    ctx.prec = 160
    edges = {(i,j):length for i,j,length,_ in local["shell"]["geo"]["edges"]}
    assert boundary == [8,7,6]
    assert all(edges[tuple(sorted(pair))] == 200 for pair in combinations(boundary,2))
    centers = [acb.zeta_zero(i).imag for i in (11431,11432)]
    floors = list(map(arb,(".677",".646",".516")))
    for charge, floor in zip((1,4,-2),floors):
        frame = restriction(centers[0],charge)
        gram = frame.conjugate().transpose()*frame
        for i in range(3):
            gram[i,i] -= floor**2
        for size in (1,2,3):
            assert acb_mat([[gram[i,j] for j in range(size)] for i in range(size)]).det().real > 0
    masses = list(map(arb,inputs["CENTERS"][:6]))
    widths = list(map(arb,inputs["WIDTHS"][:6]))
    peaks = [x+y for x,y in zip(masses,widths)]
    cap = (sum(x*x for x in peaks[:3])/floors[1]**2
           +sum(x*x for x in peaks[3:])/floors[2]**2)/floors[0]**2
    assert cap < arb("3.922") and 3*cap/(16*arb.pi()) < arb(".2341")
    ratio = arb(1)
    for x,y in zip(masses[:3],widths[:3]):
        ratio *= (x-y)/(x+y)
    assert ratio > arb(".91605")
    at = [abs(restriction(c,1).det()*restriction(c,4).det()) for c in centers]
    assert arb(".87539") < at[1]/at[0] < arb(".87540")
    broad = volume_bounds(centers[1])/volume_bounds(centers[0])
    print("两个闭窗的固定顶角上型行列式倍率",broad.str(10))
    assert broad < arb(".91605")
    all_six = ratio
    for x,y in zip(masses[3:],widths[3:]):
        all_six *= (x-y)/(x+y)
    assert all_six > arb(".85852")
    initial = volume_bounds(centers[0],True)
    for n in (11429,11430,11433,2346312):
        relative = volume_bounds(acb.zeta_zero(n).imag,True)/initial
        print(n,"上下型味行列式双比值的闭窗",relative.str(10))
        assert relative < arb(".80")
    print("单高度任意轻矩阵的夸克割上界 0.2341，两窗上型质量盒需要倍率大于 0.91605。")


if __name__ == "__main__":
    verify()
