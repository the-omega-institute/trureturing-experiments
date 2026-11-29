"""四维密度作用二阶动量系数的有限体积误差与长波极限。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

finite = run_path(str(Path(__file__).with_name("ch39-shell-momentum-all-volumes.py")))
previous = finite["previous"]


def one_step_floor(scale, zero, far):
    a, _ = previous["model"]["density_kernel"](scale, zero, far)
    assert previous["model"]["density_spectrum"](arb(0), scale, zero, far)[0] > 1
    weights = []
    for shift in (8, 12):
        b = acb_mat(a)
        for i in range(b.nrows()):
            b[i, i] += shift
        weights.append(b.inv()**2)
    insertion = finite["schur_insertion"](*weights)
    return finite["low_energy_bound"](insertion, a, arb("1e-12"))


def verify():
    options = previous["prior"]["options"]
    uniform = min(one_step_floor(scale, zero, far) for scale, grids in zip((37257, 78597), options)
                  for far, zero in product(grids, range(35, 44)))
    assert uniform > arb("3.15e-8")

    # 无限格 J 的指数四阶矩界使用普通八方向行走计数。
    beta = 2*(arb(13)/8).log()
    long_wave_error = 1/(25*beta**4)
    # 不同提升点的误差使用按坐标符号倾斜的行走计数。
    alpha = (arb(3)/2).log()
    delta = arb(2).log()-alpha

    def tilted_bound(mass, exponent):
        return 16/(mass-8*exponent.cosh())

    wrap_error = (tilted_bound(9, alpha)*tilted_bound(13, alpha+delta)*
                  tilted_bound(13, alpha)/delta**2)
    side = 2**18
    q = 2*arb.pi()/side
    error = long_wave_error*q**2+wrap_error*(-alpha*side).exp()
    assert long_wave_error < arb(".046") and wrap_error < 12000
    assert error < arb("2.6e-11") and error < uniform/1200
    print("108个核在整个低能子空间的长波二阶系数下界", uniform.str(12))
    print("动量平方误差与绕回误差的系数", long_wave_error.str(9), wrap_error.str(9))
    print("边长 2^18 最低非零动量除以连续动量平方后的误差上界", error.str(9))


if __name__ == "__main__":
    verify()
