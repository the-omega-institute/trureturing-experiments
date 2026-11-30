"""逐站正四次复标量在强耦合端的高度曲率由原图三角 Wilson 和给出。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))
shell = ward["shell"]


def triangles():
    clock = {724:shell["a"],804:shell["b"]}
    edge = {(i,j):(u,clock.get(d,arb(0))) for i,j,d,u in shell["edges"]}
    loops = []
    for i,j,k in combinations(range(19),3):
        if not all(pair in edge for pair in ((i,j),(j,k),(i,k))):
            continue
        u,a = edge[i,j]
        v,b = edge[j,k]
        w,c = edge[i,k]
        frequency = a+b-c
        loops.append((u*v*w.conjugate(),frequency))
    return loops


def coefficients(t, loops):
    result = []
    for q in ward["charges"]:
        value = sum((q*g)**2*(u**q*acb(0,q*t*g).exp()).real for u,g in loops)
        result.append(2*value/arb.pi()**(arb(3)/2))
    return result


if __name__ == "__main__":
    loops = triangles()
    rates = ward["returns"]["expected_ratios"]
    for h in ward["heights"]:
        t = acb.zeta_zero(h).imag
        coeff = sum(n*v for n,v in zip(ward["multiplicities"],coefficients(t,loops)))
        if h == 36:
            ref = coeff
        r = arb(rates[h][1],arb(".000001"))**2 if h in rates else arb(1)
        assert coeff > 0
        ratio = r*coeff/ref
        if h == 5457:
            assert arb("1.09969") < ratio < arb("1.09971")
        print(h,"强耦合首项、归一修正平方比",coeff.str(10),ratio.str(9),flush=True)
