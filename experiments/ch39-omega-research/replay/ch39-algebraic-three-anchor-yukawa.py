"""以两个有理半角参数给出三锚删项的代数见证，并核对十三阶圆分根。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_poly, arb, ctx

ROOT = Path(__file__).resolve().parent
fiber = run_path(str(ROOT / "ch39-two-readout-fiber.py"))


def circle(parameter):
    square = parameter**2
    return (1-square)/(1+square), 2*parameter/(1+square)


def real(q):
    return arb(q.numerator)/q.denominator


def verify():
    ctx.prec = 256
    roots = acb_poly([1]*13).roots(tol=arb(2)**-170)
    selected = [z for z in roots if z.real > arb(4)/5 and z.imag > 0]
    assert len(roots) == 12 and len(selected) == 1
    zeta = selected[0]
    for k in range(13):
        reference = acb(0, 2*arb.pi()*k/13).exp()
        delta = zeta**k - reference
        assert delta.contains(0) and abs(delta) < arb("1e-42")
    axis = (arb(8741547)/12563572).sqrt()
    for sign in (1,-1):
        u, v = Fraction(sign*15,8), Fraction(1,2)
        x, sa = circle(u)
        y, sb = circle(v)
        assert (x, y, sa, sb) == (Fraction(-161,289), Fraction(3,5),
                                   Fraction(sign*240,289), Fraction(4,5))
        mixed = real(x*y) + axis*real(sa*sb)
        # 复用同一套数值证书。反正切仅将有理圆参数交给原程序的相位接口。
        a, b = (2*real(q).atan() for q in (u,v))
        for theta, c, s in ((a,x,sa), (b,y,sb)):
            assert (theta.cos()-real(c)).contains(0) and (theta.sin()-real(s)).contains(0)
        h, f, strength, gaps = fiber["matter"]((a,b))
        if sign == 1:
            assert h != f and strength.is_zero()
        else:
            assert h == f and arb(".56173855") < strength < arb(".56173858")
        print("有理半角参数、三锚混合半迹、动量、强度、谱隙",
              u, v, mixed.str(13), h, f, strength.str(13),
              [g.str(9) for g in gaps], flush=True)


if __name__ == "__main__":
    verify()
