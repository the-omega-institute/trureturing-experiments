"""对任意共同凸密度势的三射线 Higgs 真空验证上下型奇异值比下界。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


energy = run_path(str(Path(__file__).with_name("ch39-three-ray-higgs-heavy-energy.py")))
fit = energy["fit"]
native = energy["local"]["native"]
shell = energy["shell"]
adjoint = energy["adjoint"]


def bounds(height):
    mass = native["submatrix"](shell["laplacian"](3,height), [j for j in range(19) if j != 14], range(19))
    inverse = adjoint((mass*adjoint(mass)).solve(mass))
    norm = fit["norm_certificate"](inverse)
    h = energy["pole"]["higgs_profile"](height)
    # 保留零模各站相位，把模长精确设为同一个数。
    assert all(abs(v) > 0 for v in h)
    flat = acb_mat([[v/(abs(v)*arb(19).sqrt())] for v in h])
    trial = sum((abs(v).abs_upper()**2 for v in (mass*flat).entries()), arb(0))
    radial_overlap = (1-trial*norm**2).sqrt()
    result = [trial.upper()]
    for vertex in fit["maps"](height):
        base = vertex*acb_mat([[v] for v in h])
        singular = [abs(base[i,0]) for i in (0,4,8)]
        b = min(v.lower() for v in singular)
        a = max(v.upper() for v in singular)
        noise = trial.sqrt()*fit["norm_certificate"](vertex*inverse)/radial_overlap
        result.append(((b-noise)/(a+noise)).lower())
    return result


def verify():
    ctx.prec = 192
    for number, top_floor, bottom_floor in ((11431, ".1448", ".1653"), (11432, ".0754", ".0780")):
        center = acb.zeta_zero(number).imag
        radius = arb(1)/(200*64)
        values = [bounds(center+(2*j+1-64)*radius + arb(0,radius)) for j in range(64)]
        kinetic, up, down = zip(*values)
        assert min(up) > arb(top_floor) and min(down) > arb(bottom_floor)
        print(number, max(kinetic).str(8), min(up).str(8), min(down).str(8))


if __name__ == "__main__":
    verify()
