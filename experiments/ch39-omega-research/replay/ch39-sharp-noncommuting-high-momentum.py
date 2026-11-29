"""非对易四次迹的锐系数及任意伴侣顶角的高能积分下界。"""
import sympy as sp
from flint import arb, ctx


def verify():
    s, x, z = sp.symbols("s x z", real=True)
    normalized = 1 - x*s**2 + z*s**4
    sharp = 1 - 6*s**2 + s**4
    endpoint_slack = 1 - x + z + 4
    assert (normalized - sharp - s**2*(endpoint_slack + (1-s**2)*(1-z))).expand() == 0
    assert sp.simplify(sharp.subs(s, sp.sqrt(2)-1)) == 0
    t = sp.symbols("t", positive=True)
    primitive = (-sp.log(1-t) - t - 8*t**3/3)/2
    assert sp.simplify(primitive.diff(t)*2*t*(1-t) - t**2*(8*t**2-8*t+1)) == 0

    ctx.prec = 160
    a, b, m = map(arb, ("2e16", "1e17", "8.19e15"))
    assert m/a < arb(2).sqrt() - 1
    def value(p):
        t = p**2/(p**2 + m**2)
        return (-(1-t).log() - t - 8*t**3/3)/2

    integral = value(b) - value(a)
    light = 9*(arb(".8659")**4 + arb(".01410")**4)
    w = arb(".63811")**2/2
    z_boson = w + 3*arb(".467453")**2/10
    boson = (72 + 6*w**2 + 3*z_boson**2)/4
    lower = (6*arb("33.0441")**4/19*integral - (light+boson)*(b/a).log())/(8*arb.pi()**2)
    assert integral > arb(".997379") and lower > arb("4755.54")
    print("锐系数的对数动量积分", integral.str(12), "三色夸克及给定玻色塔的下界", lower.lower().str(12))


if __name__ == "__main__":
    verify()
