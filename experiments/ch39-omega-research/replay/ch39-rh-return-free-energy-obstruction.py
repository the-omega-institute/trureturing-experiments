"""有限有理检测多项式的余量与一个双钟同时返回的可重放实例。"""
from fractions import Fraction
from math import comb
from pathlib import Path
from runpy import run_path
from flint import acb, arb, ctx

def verify():
    q = Fraction(1,6000)
    m = 2**20
    # 任一钟不在目标盒时，P 不超过 (1-q/2)^m；倒数大于此二项式的一项。
    term = comb(m,12)*(q/2)**12
    multiplicity = (2*m+1)**2
    assert term>2*multiplicity
    density = Fraction(1,2*multiplicity)
    cap = 48*q+128*q*q+256*q**3
    assert density>Fraction(1,10**13) and cap<Fraction(801,100000)
    print("RH返回比例的有理下界、全温背景超额的有理上界",density,cap)
    ctx.prec=160
    geom=run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    def gaps(n):
        t=acb.zeta_zero(n).imag
        return [1-(geom[key]*t).cos() for key in ("a","b")]
    params=gaps(315)
    assert all(p<arb(q.numerator)/q.denominator for p in params)
    x,y=[v*(2-v) for v in gaps(39)]
    shape=arb(3822025)/12563572
    gauge=8*shape*x*y*(1+2*(x+y)-4*shape*x*y)
    assert gauge>arb(cap.numerator)/cap.denominator
    print("315两钟的1−cos及39的规范下界",*(p.str(14) for p in (*params,gauge)))

if __name__=="__main__":
    verify()
