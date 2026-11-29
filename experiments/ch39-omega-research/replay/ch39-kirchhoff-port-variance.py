"""结点场值失效的频窗中，共振端口必须分辨支路的锐范数比例。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    directory = Path(__file__).parent
    shell = run_path(str(directory/"ch39-three-spoke-visible-spectrum.py"))
    mass = run_path(str(directory/"ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    wave = run_path(str(directory/"ch39-kirchhoff-circle-spectrum.py"))
    state,count = wave["circle_spectrum"]()
    pi,eps = arb.pi(),arb(".005")
    windows = {11430:(".03091874",".03091876",".83181233",".83181236"),
               11431:(".12646986",".12646989",".84839558",".84839562")}
    for n,(a,b,c,d) in windows.items():
        h = acb.zeta_zero(n).imag
        t = h-eps
        assert count(h,eps) == 0
        short,_ = state(t)
        off = sum(short[i,6].conjugate()*short[i,7] for i in range(6))/18
        cube = acb(0,2*pi/3).exp()
        sigma = [(arb(1)/3+2*(off*cube**k).real).sqrt() for k in range(3)]
        beta = pi*(t+arb(".5"))
        turns = (beta/pi).floor().unique_fmpz()
        assert turns is not None
        phi = beta-pi*turns
        cosine,sine = phi.cos(),phi.sin()
        assert sine > 0 and cosine > max(x.upper() for x in sigma)
        floor,slope = (1-cosine)/2,sine/2
        top = 1/(phi/2).tan()
        assert (1-floor-slope*top).contains(0)
        # 所有亮块的对偶剩余均为半正定秩一；零奇异值给达到直线的起点。
        for lam in [arb(0), *sigma, *[-x for x in sigma]]:
            q = -sine/(cosine-lam)
            r = (1-lam**2).sqrt()/(cosine-lam)
            left,right = -floor-slope*q,1-floor-slope*q
            assert left > 0 and right > 0
            assert (left*right-(slope*r)**2).contains(0)
            weight = left/(left+right)
            if lam == 0:
                assert weight.overlaps(floor)
        gmin = (2*(t-mass)/top).sqrt()
        ten_percent = floor+(1-floor)/(arb("1.1")**2)
        assert arb(a) < floor < arb(b) and arb(c) < ten_percent < arb(d)
        print(n,"最小强度、任意有限强度的严格支路方差下界、1.1 倍强度的锐比例",
              gmin.str(14),floor.str(14),ten_percent.str(14))


if __name__ == "__main__":
    verify()
