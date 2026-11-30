"""在两组相邻二进分点处比较个别零点偏移对高能矩形的影响。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

control = run_path(str(Path(__file__).with_name("ch39-smooth-count-gauge-control.py")))
decade,charged = control["decade"],control["charged"]


def verify():
    ctx.prec = 384
    model = charged["equal"]["shell"]()[0]
    ref = charged["spectra"](model,35,radius_text="1e-12")
    choices = {8359:(344,("-.4000315009","28.247028825")),9931:(367,("-.4499731791","28.841732963"))}
    for h,(tick,seed) in choices.items():
        g = control["smooth"](h)
        drift = acb.zeta_zero(h).imag-g
        assert abs(drift)/1024<arb(".000209")
        for i in (tick,tick+1):
            T = g+drift*i/1024
            target = charged["phase_spectra"](model,model["phases"](T),radius_text="1e-12")
            tables = [a+12*b for a,b in zip(ref,target)]
            box = None
            if i>tick:
                box = decade["branches"]["root_box"](tables,*seed,117)
                assert arb("-.45")<box[0]<arb("-.40")
                assert arb("1e15")<1000*box[1].exp()<arb("1e16")
            _,inside = decade["classify"](tables,box)
            assert bool(inside)==(i>tick)
            print(h,"实际零点偏移的二进份额",i,"/1024，高能矩形根数",int(bool(inside)),flush=True)


if __name__ == "__main__":
    verify()
