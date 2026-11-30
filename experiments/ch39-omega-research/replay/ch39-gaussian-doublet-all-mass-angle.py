"""第39枚、十三格五链，高斯双重态在全稳定质量轴的自由能导数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
ground = run_path(str(here / "ch39-higgs-first-ground-wave.py"))
grid = 1024
scale = 2**42


def eigenvalue_slopes():
    u, v, _, _, last = ground["words"]
    a, b = u[3], v[3]
    x, y = 1-a*a, 1-b*b
    h = x*y
    s = 1-arb(8741547)/12563572
    q = 1-2*h*s
    dot = lambda a, b: sum(t*z for t,z in zip(a[:3], b[:3]))
    uv = dot(u, v)
    assert abs(q-last[3]) < arb("1e-45") and abs(uv*uv-x*y*(1-s)) < arb("1e-45")
    assert abs(dot(u,last)+2*h*s*a) < arb("1e-45")
    assert abs(dot(v,last)-2*h*s*b) < arb("1e-45")
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    for i, j, k, l in product(range(13), repeat=4):
        m = (-i-j-k-l)%13
        su, sv, sw = trig[i][0]-trig[k][0], trig[j][0]-trig[l][0], trig[m][0]
        cu, cv, cw = trig[i][1]+trig[k][1], trig[j][1]+trig[l][1], trig[m][1]
        center = 10-2*(a*cu+b*cv+q*cw)
        slope = 4*h*cw
        if i==k and j==l and m==0:
            yield center, slope
            yield center, slope
            continue
        # 第五链虚部与前两根向量的 Gram 条目由 SU(2) 交换子恒等式给出。
        coupling = -a*su+b*sv
        square = x*su*su+y*sv*sv+(1-q*q)*sw*sw+2*uv*su*sv+4*h*s*sw*coupling
        deriv = 4*h*q*sw*sw-uv*su*sv/(1-s)+4*h*sw*coupling
        assert square > 0
        length = square.sqrt()
        yield center-2*length, slope-deriv/length
        yield center+2*length, slope+deriv/length


def verify():
    ctx.prec = 160
    buckets = [0]*(20*grid+1)
    direct = [arb(0), arb(0)]
    witness = arb(0)
    for energy, derivative in eigenvalue_slopes():
        assert 0 < energy < 20
        weight = int((derivative.lower()*scale).floor().unique_fmpz())
        edge = ((energy.upper()*grid).ceil() if weight>=0 else (energy.lower()*grid).floor())
        buckets[int(edge.unique_fmpz())] += weight
        for mass in (0,1):
            direct[mass] += derivative/(mass+energy)
        witness += derivative*(arb(161)/10-energy).max(0)**2
    assert witness < arb("-.5")
    # P(z)=sum weight*(z-edge)_+^3，z 用网格为单位。四个 Bernstein 系数逐格包底。
    value = slope = square = cubic = 0
    for weight in buckets[:-1]:
        cubic += weight
        end = value+slope+square+cubic
        assert min(3*value, 3*value+slope, 3*value+2*slope+square, 3*end) >= 0
        value, slope, square = end, slope+2*square+3*cubic, square+3*cubic
    bound = arb(value)/(scale*grid**3)
    assert bound > 1750
    normalized = [z/13**4 for z in direct]
    assert arb(".00015122718") < normalized[0] < arb(".00015122719")
    assert arb(".00004015780") < normalized[1] < arb(".00004015782")
    print("三次正部核在能量20的整数下界、二次核反例",bound.str(13),witness.str(13))
    print("质量平方0与1的单位体积自由能导数", *(v.str(15) for v in normalized))


if __name__ == "__main__":
    verify()
