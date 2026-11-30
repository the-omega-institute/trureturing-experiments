"""在分离 41、43 所用的三个等距窗心，认证单原子平滑读数的最佳仿射误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

source = run_path(str(Path(__file__).with_name("ch39-rh-prime-two-clock-inversion.py")))


def verify():
    model = source["pair"]["charged"]["equal"]["shell"]()[0]
    a, b = source["band_table"](model)
    step = arb.pi()/(arb(43)/41).log()
    center = acb.zeta_zero(10594).imag
    for band, lo, hi in ((a[7], ".00114696", ".00114698"),
                         (b[6], ".41891918", ".41891921"),
                         (a[8], ".02284128", ".02284130")):
        ((n, (gap, weight)),) = band.items()
        u, v, w = [source["residual"](center+j*step, band)/weight for j in (-1, 0, 1)]
        optimum = (gap*step/2).sin()**2
        assert arb(lo) < optimum < arb(hi)
        correction = (u-2*v+w)/4
        affine = (u-correction, v+correction, w-correction)
        assert abs(affine[0] - 2*affine[1] + affine[2]) < arb("1e-30")
        assert all(abs(abs(f-l)-optimum) < arb("1e-30") for f,l in zip((u,v,w),affine))
        print("素数幂", n, "归一复读数的最小最大仿射误差", optimum.str(12))


if __name__ == "__main__":
    verify()
