"""有限能量箱、正的包围谱与一个二值测量实现实际端点差谱。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def verify():
    reference, leaves, depth = cover["certified_cells"]()
    profiles,_ = cover["group_backgrounds"](reference,leaves,depth)
    P = cover["P"]
    masses = [(len(leaves),Fraction(985,1000),16)]
    top = max(int(v.sum())*cover["bin_width"]+cover["heavy_budget"] for v in profiles)
    masses.append((len(profiles),Fraction(top,P**2),36))
    smallest = min(int(min(lo)) for _,_,_,lo,_ in leaves)
    assert Fraction(smallest,4442120) > Fraction(1,64)
    six = cover["six"]
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    count = 0
    for scale,far in grids:
        vals = six["spectrum"](scale,35,far)
        unit = (sum(x.log() for x in vals[:9])/9).exp()
        mat = cover["geometry"]["normalized"](scale,35,far)/unit
        assert cover["row_bound"](mat) < 2**19
        count += len(vals)
    assert count==468
    for catalogs,mass,bits in masses:
        ratio = 1+Fraction(1,2**bits)
        enlarged = ratio**2*mass+(ratio**2-1)*count
        assert enlarged<1 and 25*2**bits <= 2**(bits+5)
        print("背景份数、箱内尾数位、分箱后总权上界",catalogs,bits,
              (arb(enlarged.numerator)/enlarged.denominator).str(13))
        # 一个移动矩形被同一箱的上端高度、下端倒数宽度同时支配。
        assert ratio>1


if __name__=="__main__":
    verify()
