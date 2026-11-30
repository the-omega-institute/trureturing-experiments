"""用RH显式公式的复素数拍频恢复两个贝伦德壳钟，并送入规范根盒。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

gw = run_path(str(Path(__file__).with_name("ch39-smoothed-prime-unification.py")))
source = gw["returns"]["source"]
pair = source["pair"]


def residual(T, band):
    # 显式公式的完整非零频复矩分子减去极点与无穷位项，再取负。
    return sum((weight*acb(0,T*gap).exp() for gap,weight in band.values()),acb(0))


def band_table(model):
    theta = model["theta"]
    w = (theta(724)-theta(244),theta(804)-theta(244))
    table = [[gw["prime_band"](k*v) for k in range(1,10)] for v in w]
    assert [[list(b) for b in row] for row in table] == [
        [[],[],[],[],[8],[],[],[27],[41]],
        [[],[],[4],[],[],[17], [27],[41,43],[67]]]
    assert abs((-10)*(-7)-9*8) == 2 and abs(8*(-8)-(-7)*9) == 1
    return table


def reconstruct(T, table):
    a,b = table
    def single(band, n):
        assert list(band) == [n]
        return residual(T,band)/band[n][1]
    shared27 = single(a[7],27)*single(b[6],27).conjugate()
    mixed = b[7]
    delay = arb.pi()/(arb(43)/41).log()
    gap,weight = mixed[41]
    recovered = (residual(T,mixed)+acb(0,-gap*delay).exp()*residual(T+delay,mixed))/(2*weight)
    shared41 = single(a[8],41)*recovered.conjugate()
    return {724:shared27**8*shared41.conjugate()**7,804:shared27**9*shared41.conjugate()**8}


def verify():
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    table = band_table(model)
    def phases(h):
        T = acb.zeta_zero(h).imag
        values = reconstruct(T,table)
        direct = model["phases"](T)
        assert all(abs(values[k]-direct[k]) < arb("1e-29") for k in direct)
        return values
    ref = charged["phase_spectra"](model,phases(35),radius_text="1e-12")
    for h,center in ((36,("-.4309725","28.6365238")),(8359,("-.4206680640","28.51197158"))):
        cur = charged["phase_spectra"](model,phases(h),radius_text="1e-12")
        w,ell = pair["branches"]["root_box"]([a+12*b for a,b in zip(ref,cur)],*center,117,refine=True)
        assert arb("-.45") < w < arb("-.40") and arb("1e15") < 1000*ell.exp() < arb("1e16")
        print(h,"由平滑拍频复原的规范根",w.str(10),(1000*ell.exp()).str(10),flush=True)


if __name__ == "__main__":
    verify()
