"""由三射线夸克层级给归一希格斯场的重模份额和质量平方作区间下界。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


here = Path(__file__).resolve().parent
fit = run_path(str(here/"ch39-three-ray-arbitrary-higgs-top-bottom.py"))
pole = run_path(str(here/"ch39-pole-higgs-local-yukawa.py"))
local = fit["local"]
shell = local["shell"]
adjoint = local["adjoint"]


def bounds(height):
    up, down = fit["maps"](height)
    lap = shell["laplacian"](3, height)
    mass = local["native"]["submatrix"](lap, [i for i in range(19) if i != 14], range(19))
    # D^+ = D†(DD†)^-1，D 在十八个内部行上满秩。
    inverse = adjoint((mass*adjoint(mass)).solve(mass))
    inverse_norm = fit["norm_certificate"](inverse)
    kernel = acb_mat([[v] for v in pole["higgs_profile"](height)])
    heavy = local["identity"](19)-kernel*adjoint(kernel)
    results = []
    for vertex, ratio in ((up,arb(".00000615")/arb(".8616")), (down,arb(".0000135")/arb(".01401"))):
        values = vertex*kernel
        diagonal = [abs(values[q,0]) for q in (0,4,8)]
        separation = (min(v.lower() for v in diagonal) - ratio*max(v.upper() for v in diagonal))/(1+ratio)
        assert separation > 0
        gain = fit["norm_certificate"](vertex*inverse)
        energy = 1/(inverse_norm**2+(gain/separation)**2)
        heavy_gain = fit["norm_certificate"](vertex*heavy)
        fraction = 1/(1+(heavy_gain/separation)**2)
        results.extend([energy.lower(),fraction.lower()])
    return results


def verify():
    ctx.prec = 192
    for index in local["native"]["ZEROS"]:
        center = acb.zeta_zero(index).imag
        parts = 64
        radius = arb(1)/(200*parts)
        samples = [bounds(center+(2*j+1-parts)*radius+arb(0,radius)) for j in range(parts)]
        floor = [min(values) for values in zip(*samples)]
        assert floor[2] > arb("4.86") and floor[3] > arb(".0255")
        if index == 11431:
            assert floor[2] > arb("8.34639") and floor[3] > arb(".05547")
        print(index, *(v.str(7) for v in floor), flush=True)
    stiffness, scale, radius = shell["verify"]()
    quadratic = arb("8.34639")*(scale/radius)**2/stiffness
    electroweak = arb("246.22")/arb(2).sqrt()
    assert quadratic > arb("5.769e26") and quadratic/electroweak**2 > arb("1.903e22")
    print("11431 校准上的树级平方质量代价超过 5.769×10²⁶ GeV²。")


if __name__ == "__main__":
    verify()
