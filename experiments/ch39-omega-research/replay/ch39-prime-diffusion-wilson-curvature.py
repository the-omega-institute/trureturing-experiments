"""单个移窗的规范作用对五个素数幂的局部保均值展宽给出正的方差下界。"""
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
axis = run_path(str(here/"ch39-wilson-axis-two-zero-centers.py"))
g, native = axis["g"], axis["native"]


def spline_jet(width, gap):
    step = width/6
    x = (width-gap)/step
    scaled = [(x-j).max(0) for j in range(7)]
    return [(-1)**k*sum((-1)**j*comb(12,j)*w**(11-k) for j,w in enumerate(scaled))
            /(step**(k+1)*factorial(11-k)) for k in range(3)]


def verify():
    ctx.prec = 192
    a,b = native["shell"]["a"], native["shell"]["b"]
    width, rad = b-a, arb(1)/1024
    shape = 1-arb(8741547)/12563572
    helpers = native["band"]["prime"]
    h = acb.zeta_zero(70).imag
    limits = {2:7400, 3:"5e-6", 5:55, 13:3500, 32:"2e-11"}
    found = {}
    for i in range(3):
        for j in range(-2,3):
            if (i,j)<=(0,0):
                continue
            v = 2*abs(i*a+j*b)
            assert width+rad < v and v+width+rad < arb(44).log()
            p = 16*g(1,i)*g(1,j)+32*(g(2,i)*g(1,j)+g(1,i)*g(2,j))
            q = -64*g(2,i)*g(2,j)
            coeff = shape*(arb(p.numerator)/p.denominator+shape*arb(q.numerator)/q.denominator)
            for n in range(2,44):
                if not helpers["prime_base"](n):
                    continue
                gap = abs(v-arb(n).log())
                if gap-rad > width:
                    continue
                assert rad < gap and gap+rad < width
                assert n in limits and n not in found
                bounds = []
                for k in range(256):
                    neighborhood = gap+((arb(k)+arb(1)/2+arb(0,arb(1)/2))/128-1)*rad
                    value, slope, curvature = spline_jet(width,neighborhood)
                    sine, cosine = (h*neighborhood).sin_cos()
                    response = coeff*((curvature-h*h*value)*cosine-2*h*slope*sine)
                    bounds.append(response.lower())
                assert min(bounds)>arb(limits[n]), (n,min(bounds))
                found[n] = arb(helpers["prime_base"](n)).log()/arb(n).sqrt()*arb(limits[n])/2
                print(n, "带符号窗函数的严格二阶导数下界",min(bounds).str(12))
    assert set(found)==set(limits)
    total = sum(found.values())
    assert total > 3000
    print("共同方差的响应系数下界",total.str(14))
    print("半宽1/4096均匀展宽的最小读数增加", (total/(3*4096**2)).str(13))


if __name__ == "__main__":
    verify()
