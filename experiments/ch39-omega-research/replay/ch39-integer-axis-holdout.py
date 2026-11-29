"""对预先登记的第 130 至 200 枚零点重放固定 1204 份壳场的角斜率和曲率。"""

from pathlib import Path
from runpy import run_path

from flint import acb, arb

fixed = run_path(str(Path(__file__).with_name("ch39-integer-axis-field-content.py")))
local, source = fixed["local"], fixed["source"]


def evaluate(number, masses):
    a, b, p, product, linear, torque = local["torque"](number)
    c = local["axis"]
    slope = -torque
    curvature = -2*product*(linear-72*product*(1-c*c)) - 288*product*product*c*c
    for site, x, weight in [(True, masses[0], fixed["counts"][0]), (False, masses[1], -fixed["counts"][1])]:
        matrix, dk, ddk = source["matrices"](number, site_potential=site)
        for i in range(matrix.nrows()):
            matrix[i, i] += x
        inverse = matrix.inv()
        mix = inverse*dk
        slope += weight*mix.trace().real
        curvature += weight*((inverse*ddk).trace() - (mix*mix).trace()).real
    z = a*b + p*c
    values = [arb(k)/(2*arb(259).sqrt()) for k in (32, -13, -19)]
    fractions = [v/(4 + masses[2] - 4*v*z) for v in values]
    slope += fixed["counts"][2]*8*p*sum(fractions)
    curvature += fixed["counts"][2]*32*product*sum(v*v for v in fractions)
    return slope, curvature


def verify():
    source["ctx"].prec = 192
    masses = [arb(x)+arb(0, arb(fixed["radius"])) for x in fixed["centers"]]
    shell = local["shell"]
    tested = []
    for n in range(130, 201):
        phases = shell["phases"](acb.zeta_zero(n).imag)
        u, v = phases[724], phases[804]
        margin = 2*u.real+2*v.real-3 - 2*(u.imag*v.imag)**2 - arb(1)/64
        assert not margin.contains(0)
        if margin < 0:
            continue
        slope, curvature = evaluate(n, masses)
        assert not slope.contains(0) and not curvature.contains(0)
        tested.append(n)
        print(n, slope.str(9), curvature.str(9))
    assert tested == [151, 152, 160, 161, 169, 170]
    print("适用高度", tested)


if __name__ == "__main__":
    verify()
