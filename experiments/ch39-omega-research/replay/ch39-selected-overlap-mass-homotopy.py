"""四个规范–希格斯极小背景上原五步 Wilson 重叠核的有隙同伦与两种调节质量。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
selection = run_path(str(ROOT/"ch39-gauge-higgs-zero-temperature-7830.py"))
source = selection["native"]["shell"]
smooth = run_path(str(ROOT/"ch39-smooth-count-gauge-control.py"))["smooth"]
free = run_path(str(ROOT/"ch39-simplex-overlap.py"))


def verify():
    ctx.prec = 192
    mass = arb(139)/40
    lower, upper = (25-5*arb(5).sqrt())/4, arb(7)/2
    free_gap = min(mass-lower,upper-mass)
    assert arb(".02008497187") < free_gap < arb(".02008497188")
    free["sharp_gap_bounds"]()
    table = free["cone_table"]()
    for value, expected in ((free["Q"](139,40),3),(free["Q"](1,4),1)):
        degrees = [(orientation,count) for (threshold,orientation),count in table.items()
                   if threshold < value]
        assert sum(n for _,n in degrees) == sum(s*n for s,n in degrees) == expected

    cos_eta = (arb(8741547)/12563572).sqrt()
    sin_eta = (1-cos_eta**2).sqrt()
    for n, actual, collinear, floor in ((6342,True,False,".01273"),(1870,False,False,".00514"),
                                       (7529,True,True,".02008"),(297,False,True,".02008")):
        t = acb.zeta_zero(n).imag if actual else smooth(n)
        a,b = [t*source[k] for k in ("a","b")]
        sa,sb = abs(a.sin()),abs(b.sin())
        # 先把 sin 较小的钟轴转近，再同时缩小余下的平坦两钟角。
        eta_cost = arb(0) if collinear else (4*min(sa,sb)*((1-cos_eta)/2).sqrt()
                                              +2*sa*sb*sin_eta)
        assert free_gap-eta_cost > arb(floor) and arb(1)/4-eta_cost > arb(".235")
        print(n,"扰动上界、原质量的间隙下界、1/4质量的间隙下界",
              *(x.str(15) for x in (eta_cost,free_gap-eta_cost,arb(1)/4-eta_cost)))
        if collinear:
            turns = 13*a/(2*arb.pi())
            distance = abs(turns-(turns+arb(1)/2).floor())
            assert arb(".005") < distance < arb(".007")
            print("第一钟与十三格绕数网格的最短距离",distance.str(15))
    # m=1/4 在小 Wilson 值处的解析下界是 m²+W²。
    # 检验 K² 中用于配方的 1/2 - 2m 项精确为零。
    assert arb(1)/2-2*(arb(1)/4) == 0


if __name__ == "__main__":
    verify()
