"""仅用有限个正有理动量，在不限制质量支撑的情形排除单位非增端谱。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def log_multiplier(x):
    # 对数动量二阶导数的 Fourier 乘子；4YT ~ Beta(1,3/2)。
    return ((arb.pi()*x/(2*(arb.pi()*x).sinh())).log() + acb(0, x)*arb(4).log()
            + arb("2.5").gamma().log() + acb(1, -x).lgamma() - acb(arb("2.5"), -x).lgamma())


def verify():
    data = source["endpoints"]()
    ctx.prec = 224
    positive = data[3][0]+data[4][1]
    negative = data[3][1]+data[4][0]
    atoms = [(z.log(), sign) for sign, row in ((1, positive), (-1, negative)) for z in row]
    omega = arb(10435)
    h = (1+arb(2)**-12).log()
    power = 2**16
    d = arb(2)**-18
    radius = arb(".006")
    tail = 2*(-radius**2/(2*power*d**2)).exp()
    full = power*d
    center = log_multiplier(omega)
    amplitude = center.real.exp()
    assert amplitude > arb(2)**-47300
    derivative = [sum(sign*(acb(0, -omega*u)).exp()*acb(0, -u)**k for u, sign in atoms)
                  for k in range(4)]
    movement = sum(abs(derivative[k])*radius**k/factorial(k) for k in (1, 2, 3))
    movement += radius**4*sum(abs(u)**4 for u, _ in atoms)/24
    base = abs(derivative[0])
    assert base > arb("2.23")
    def ratio_band(half, parts):
        maximum = arb(0)
        deviation = arb(0)
        for k in range(parts):
            delta = (arb(2*k+1)/parts-1)*half + arb(0, half/parts)
            ratio = (log_multiplier(omega+delta)-center).exp()
            maximum = max(maximum, abs(ratio).upper())
            deviation = max(deviation, abs(ratio-1).upper())
        return maximum, deviation

    broad, _ = ratio_band(full, 256)
    _, near = ratio_band(radius, 256)
    primary = ((omega*h/2).sin()/(omega*h/2))**2
    # sinc(x)=积分_0^1 cos(tx)dt，所以 sinc² 的导数绝对值不超过一。
    main_change = (radius*h/2 + near)*base + (1+near)*movement
    separation = primary*base-main_change-2*(primary+radius*h/2)*(1+near)
    separation -= tail*(primary*base+broad*(len(atoms)+2))
    alias = 2*arb.pi()/h-omega-full
    alias_bound = arb.pi()*alias/(2*(arb.pi()*alias).sinh())
    cutoff = 2**32
    taper_bound = (1/(d*cutoff*h))**power
    loss = (len(atoms)+2)*(alias_bound+taper_bound/2)/amplitude
    separation -= loss
    print("中心信号、中心频带变化上界、归一化读数分离", base.str(9),
          movement.str(9), separation.str(9))
    assert separation > arb(".02")
    gap = separation*amplitude*h/(8*(cutoff+1))
    assert gap > arb(2)**-47355
    print("正有理动量个数上界、至少一处相对同一减法基准的绝对误差下界",
          2*cutoff+3, gap.log()/arb(2).log())


if __name__ == "__main__":
    verify()
