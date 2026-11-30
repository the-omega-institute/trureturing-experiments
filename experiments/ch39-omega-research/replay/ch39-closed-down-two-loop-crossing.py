"""右下型重标量全部在阈值以上时的实际零点两圈交点。"""
from pathlib import Path
from runpy import run_path

from flint import arb

flow = run_path(str(Path(__file__).with_name("ch39-affine-scale-two-loop.py")))
q, pi = flow["q"], flow["pi"]
dot, hull = flow["dot"], flow["hull"]
projectors = []
for a, b in (("-.003791", "-.008083"), ("-.42064", ".65399")):
    projectors.append((q(a), -q(a)-q(b), q(b)))


def projection(masses, w, length, axis, steps, yukawa=False):
    corr = flow["evolve"](masses, w, length, yukawa, steps, heavy_span=6, closed=(3,))
    return projected_residual(masses, w, length, projectors[axis], corr)


def projected_residual(masses, w, length, row, corr):
    shifts, log_sum = flow["mass_shifts"](w, omit_down=True), sum(masses[0])
    base = dot(row, flow["source"])-dot(row, flow["sm"]["BETA"])*length/(2*pi)
    for i, (beta, _) in enumerate(flow["species"]):
        if i != 3:
            base += dot(row, beta)*(log_sum+117*shifts[i])/(2*pi)
    return base+dot(row, corr)


def verify():
    masses = flow["actual_grids"]([36])
    bounds = [(q("-.24997"), q("-.24907")), (q("24.173"), q("24.235"))]
    wbox, lbox = [hull(a, b) for a, b in bounds]
    energy = 1000*lbox.exp()
    assert q("3.14e13") < energy < q("3.36e13")
    assert flow["mass_shifts"](wbox)[3].exp() > 335
    assert projectors[0][0]*projectors[1][2]-projectors[1][0]*projectors[0][2] < 0
    for yukawa in (False, True):
        corr = flow["evolve"](masses, wbox, lbox, yukawa, 2048, heavy_span=6, closed=(3,))
        weak = (flow["source"][1]-flow["sm"]["BETA"][1]*lbox/(2*pi)
                +q("2/3")*sum(masses[0])/(2*pi)+corr[1])
        assert q("4.59") < weak < q("4.75")
        print("轻味汤川、匹配能标及共同逆耦合范围", yukawa,
              flow["edges"](1000*lbox.exp()), flow["edges"](weak), flush=True)
        for axis, (lo, hi) in enumerate(bounds):
            a, b = bounds[1-axis]
            for sign, boundary in ((-1, lo), (1, hi)):
                vals = []
                for j in range(3):
                    interval = hull(a+(b-a)*j/3, a+(b-a)*(j+1)/3)
                    w, length = (boundary, interval) if axis == 0 else (interval, boundary)
                    v = projection(masses, w, length, axis, 4096, yukawa)
                    vals.append((sign*v).lower())
                print("参数面、方向及最小有向余量", axis, sign, flow["edges"](min(vals)), flush=True)
                assert min(vals) > 0


if __name__ == "__main__":
    verify()
