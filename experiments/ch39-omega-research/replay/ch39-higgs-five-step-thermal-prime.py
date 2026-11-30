"""原单希格斯高温展开中的十个方环、二十四个五边形及素数通带。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
native = run_path(str(here / "ch39-five-link-wilson-prime-torque.py"))
ground = run_path(str(here / "ch39-higgs-first-ground-wave.py"))


def multiply(a, b):
    # 以 i times Pauli 为基底的四元数乘法。
    v, w = a[:3], b[:3]
    return tuple(a[3]*w[j]+b[3]*v[j] - v[(j+1)%3]*w[(j+2)%3]+v[(j+2)%3]*w[(j+1)%3]
                 for j in range(3)) + (a[3]*b[3]-sum(x*y for x,y in zip(v,w)),)


def verify():
    ctx.prec = 160
    u, v, ui, vi, end = ground["words"]
    s = 1-arb(8741547)/12563572
    h = (1-u[3]*u[3])*(1-v[3]*v[3])
    averaged = [arb(0) for _ in range(4)]
    direct = arb(0)
    for order in permutations((u, v, ui, vi)):
        p = (0, 0, 0, 1)
        for l in order:
            p = multiply(p, l)
        averaged = [c+d/24 for c,d in zip(averaged,p)]
        direct += 1-multiply(p,end)[3]
    assert abs(direct-(64*h*s-32*(h*s)**2)) < arb("1e-38")
    assert max(abs(d) for d in averaged[:3]) < arb("1e-38")
    assert abs(averaged[3]-(1-2*h*s/3)) < arb("1e-38")
    # 所有四步方环和五步原子环都有一个代表。五步关系为 (1,1,1,1,1)。
    band = native["band"]
    a,b = native["shell"]["a"], native["shell"]["b"]
    linear, quadratic = arb(0), arb(0)
    for r, coeff in ((1,64),(2,-32)):
        total = arb(0)
        atoms = set()
        for (i,j), c in native["coefficients"](r,r).items():
            if (i,j) <= (0,0):
                continue
            f = 2*abs(i*a+j*b)
            for n,(gap,_) in band["prime"]["prime_band"](f).items():
                atoms.add(n)
                p = band["prime"]["prime_base"](n)
                total += (arb(2*coeff*c.numerator)/c.denominator*arb(p).log()/arb(n).sqrt()
                          *band["finite"]["density"](gap,12))
        if r==1:
            assert not atoms
            linear = total
        else:
            assert atoms=={2,13}
            quadratic = total
    assert linear==0 and arb(".05332475683293") < quadratic < arb(".05332475683295")
    c = arb.pi().sqrt()/4
    dc = arb.pi()-4
    dw = 8*h*(1+2*(2-u[3]**2-v[3]**2)-8*h*s)
    dp = 64*h*(1-h*s)
    leading = 4*c**4*dw
    following = 16*c**3*dc*dw+4*c**5*dp
    assert leading > 0 and following < 0
    print("原壳第39枚五边形和、四步与五阶高温角导数系数",direct.str(14),leading.str(14),following.str(14))
    print("五边形的算术二次系数、五阶截断极小角的一阶移动（弧度）",quadratic.str(14),(-c/(2*arb(3).sqrt())).str(14))


if __name__ == "__main__":
    verify()
