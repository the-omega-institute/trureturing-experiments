"""未扣基线的正零点混合、正温配分与恢复零频项后的十方环算术测量。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_poly

here = Path(__file__).resolve().parent
native = run_path(str(here / "ch39-five-link-wilson-prime-torque.py"))
base = run_path(str(here / "ch39-baseband-twelvefold-archimedean.py"))


def linear_zero_frequency():
    # 密度 dψ→dx 在 x>=1 上替换，负对数侧取镜像。
    half_width, step = base["B"], base["STEP"]
    exponential = fmpq_poly([fmpq(1, factorial(j)*2**j) for j in range(17)])
    total = fmpq(0)
    for j in range(6):
        left, right = j*step, (j+1)*step
        density = base["density_piece"](0, (left+right)/2)
        primitive = (density*exponential).integral()
        total += 2*(primitive(right)-primitive(left))
    err = (arb(half_width)/2).exp()*(arb(half_width)/2)**17/factorial(17)
    return arb(total) + arb(0, err.upper())


def verify():
    ctx.prec = 192
    prior, shell = native["prior"], native["shell"]
    a, b = shell["a"], shell["b"]
    s = 1-arb(8741547)/12563572
    heights = prior["certified_heights"](4000)
    raw = [arb(0), arb(0)]
    mass = arb(0)
    for h in heights:
        w = 2*(h/384).sinc()**12
        x, y = (a*h).sin()**2, (b*h).sin()**2
        mass += w
        raw[0] += w*8*x*y*(1+2*(x+y))
        raw[1] -= w*32*(x*y)**2
    terminal = sum(base["nonprime"](fmpq(0))) - mass
    assert abs(terminal) < native["band"]["tail"](4000, arb(0))
    # 两钟环面的未扣常数项。
    constants = (arb(8), -arb(9)/2)
    polys = []
    for pieces in ([(1,1,8), (2,1,16), (1,2,16)], [(2,2,-32)]):
        poly = {}
        for r, k, c in pieces:
            for index, frac in native["coefficients"](r,k).items():
                poly[index] = poly.get(index,0)+frac*c
        polys.append(poly)
    linear_zero = linear_zero_frequency()
    counterterms, linear = [], []
    for const, p in zip(constants, polys):
        assert p[0, 0].numerator == int((const*p[0,0].denominator).unique_fmpz())
        arch = const*sum(base["nonprime"](fmpq(0)))
        line = const*linear_zero
        for (i, j), v in p.items():
            if (i, j) <= (0, 0):
                continue
            freq = 2*abs(i*a+j*b)
            c = arb(2*v.numerator)/v.denominator
            arch += c*native["band"]["window"]["nonprime"](freq)
            line += c*(freq/2).exp()*native["band"]["window"]["hyperbolic_window"](arb(1)/2)
        counterterms.append(arch)
        linear.append(line)
    observed = [c-z for c,z in zip(counterterms,raw)]
    arg = -observed[0]/(2*observed[1])
    assert arb("1.0e-8") < arb(1)/4-arg < arb("1.1e-8")
    slope = lambda row: row[0]+2*s*row[1]
    print("原几何处导数：正零点混合、极点与无穷位、相减", *(slope(v).str(16) for v in [raw,counterterms,observed]))
    assert raw[0] > 0 > raw[1] and slope(raw) > 0
    assert arb(".00578197") < slope(observed) < arb(".00578200")
    print("未中心化的零点测量极小平方正弦",arg.str(14))
    arg = -linear[0]/(2*linear[1])
    assert linear[1] > 0 and 0 < arg < 1
    print("完整线性项的零频读数、极小平方正弦与角度",linear_zero.str(14),arg.str(14),(arg.sqrt().asin()*180/arb.pi()).str(14))
    bound = 1/s-4/(5-4*s)
    assert bound > 2
    print("逐高度正作用的对数导数下界",bound.str(15))


if __name__ == "__main__":
    verify()
