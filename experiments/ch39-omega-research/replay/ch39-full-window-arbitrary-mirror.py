"""实际三射线重质量的谱区间与任意原始、镜像矩阵的整窗四次积分。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def leg_bounds(p_low, p_high, masses):
    low, high = masses
    smallest_diagonal = p_low**2/(p_low**2 + high**2)
    largest_mirror = p_high**2/(p_high**2 + low**2)
    off = arb(1)/2
    if p_high < low:
        off = p_high*low/(p_high**2 + low**2)
    elif p_low > high:
        off = p_low*high/(p_low**2 + high**2)
    return smallest_diagonal, largest_mirror, off


def verify():
    model = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    stiffness, scale, radius = model["verify"]()
    ctx.prec = 160
    unit = scale/(radius*stiffness.sqrt())
    height = acb.zeta_zero(11431).imag
    boundary = model["boundary_sites"]()
    masses = {1: ("5.17", "19.17"), 4: ("235.98", "984.09"), -2: ("296.44", "982.84")}
    for q, endpoints in list(masses.items()):
        low, high = masses[q] = tuple(map(arb, endpoints))
        lap = model["laplacian"](q, height)
        spectrum = model["high_squares"](lap, boundary)
        factor = 1 if q == 1 else stiffness
        assert len(spectrum) == 16 and all(low < s.sqrt()*factor < high for s in spectrum)

    cells = 4096
    width = arb(10000).log()
    step = width/cells
    sums = {q: [arb(0) for _ in range(4)] for q in (4, -2)}
    for j in range(cells):
        low = (arb("1e13")*(step*j).exp()/unit).lower()
        high = (arb("1e13")*(step*(j+1)).exp()/unit).upper()
        a, b, g = leg_bounds(low, high, masses[1])
        for q in (4, -2):
            c, d, h = leg_bounds(low, high, masses[q])
            estimates = ((a*c)**2, 4*g*h, 2*(g**2*d + h**2*b + g**2*h**2), 4*g*h*b*d)
            for i, term in enumerate(estimates):
                sums[q][i] += term
    floors = []
    for q in (4, -2):
        pure, first, second, third = [step*x for x in sums[q]]
        original = pure - (3*first + 2*second + third)/4
        mirror = pure - (first + 2*second + 3*third)/4
        print(q, "未乘三色与角积分的两项下界", original.lower().str(10), mirror.lower().str(10))
        floors.append(original)
        pair = (".4125", ".7634") if q == 4 else (".5832", ".8908")
        assert original > arb(pair[0]) and mirror > arb(pair[1])
    light = 9*(arb(".8659")**4 + arb(".01410")**4)
    w = arb(".63811")**2/2
    z = w + 3*arb(".467453")**2/10
    boson = (72 + 6*w**2 + 3*z**2)/4
    bound = (3*sum(floors)*arb("33.0441")**4/19 - (light+boson)*width)/(8*arb.pi()**2)
    assert bound > arb("2371.51")
    print("整窗含既定玻色项的四次余量下界", bound.lower().str(12))


if __name__ == "__main__":
    verify()
