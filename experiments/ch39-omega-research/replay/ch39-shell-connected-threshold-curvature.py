"""源高度标定后，完整静态二点函数改变九层阈值双差的首个系数。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

second = run_path(str(Path(__file__).with_name("ch39-shell-covariance-second-order.py")))
model = second["model"]
options = second["prior"]["options"]


def coefficient(scale, zero, far):
    a, _ = model["density_kernel"](scale, zero, far)
    k = second["second_order"](scale, zero, far)
    vals = model["density_spectrum"](arb(0), scale, zero, far)
    assert all(1 < v < 16 for v in vals[:9]) and all(v > 100000 for v in vals[9:])
    size = a.nrows()
    eye = acb_mat([[int(i == j) for j in range(size)] for i in range(size)])
    filtered = (eye+a/1000).inv()
    for _ in range(5):
        yes = filtered*filtered
        no = eye-filtered
        filtered = yes*(yes+no*no).inv()
    trace = (filtered*a.inv()*k).trace()/2
    assert trace.imag.contains(0)
    # 五次倍增将滤波器变为 [I+(A/1000)^32]⁻¹。
    defect = max((arb(16)/1000)**32, arb(1)/100**32)
    err = defect*k.trace().real/2
    return trace.real+arb(0, err.upper())


def verify():
    values = {(scale, far, zero): coefficient(scale, zero, far)
              for scale, grids in zip((37257, 78597), options)
              for far, zero in product(grids, range(35, 44))}
    for z in range(36, 44):
        terms = [(values[78597, large, z]-values[37257, small, z])
                 -(values[78597, large, 35]-values[37257, small, 35])
                 for small, large in product(*options)]
        assert all(not v.contains(0) for v in terms)
        positive = (30, 30, 0, 24, 16, 2, 31, 32)
        assert sum(v > 0 for v in terms) == positive[z-36]
        if z == 38:
            assert all(arb("-7.54e-9") < v < arb("-1.75e-9") for v in terms)
        if z == 43:
            assert all(arb("2.67e-10") < v < arb("1.16e-8") for v in terms)
        print(z, "正值数与阈值下降量双差系数范围", sum(v > 0 for v in terms),
              min(v.lower() for v in terms).str(10), max(v.upper() for v in terms).str(10), flush=True)


if __name__ == "__main__":
    verify()
