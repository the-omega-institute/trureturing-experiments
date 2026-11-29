"""检验全塔一圈对数阈值的绝对差、相对零点响应与临界尺度。"""

from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb

finite = run_path(str(Path(__file__).with_name("ch39-refined-first-mass.py")))
model = finite["model"]


def interior_factor(scale):
    result = arb(1)
    for length in (632, 724, 804):
        ratios = finite["steps"](scale, length, False)
        density = model["rho"] * model["theta"](length)
        masses = [density*(a+b)/2 for a, b in zip(ratios, ratios[1:])]
        single = 1/(prod(ratios) * prod(masses))
        other = finite["steps"](scale, length, True)
        assert all((a-b).contains(0) for a, b in zip(ratios, reversed(other), strict=True))
        result *= single**6
    return result


def verify():
    small, large = 37257, 78597
    factors = {scale: interior_factor(scale) for scale in (small, large)}
    pivot = ((factors[small]/factors[large]).log()/12).exp()
    assert arb("845.80706238") < pivot < arb("845.80706240")
    bound = max(model["V"]).sqrt()
    assert bound > arb("1131.3661")
    lower = 6*(bound/pivot).log()
    assert lower > arb("1.74")
    for zero in (35, 36):
        clocks = model["phases"](acb.zeta_zero(zero).imag)
        base = model["matrix"](0, clocks).det()
        assert base.real > 0
        for scale in (small, large):
            stiffness, masses = finite["pencil"](scale, zero)
            observed = stiffness.det()/prod(masses)
            assert (observed/(factors[scale]*base)-1).contains(0)
    print("形式交点 Q/M", pivot.str(15), "全部开启时阈值和之差下界", lower.str(15))


if __name__ == "__main__":
    verify()
