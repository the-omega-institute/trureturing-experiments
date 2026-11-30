"""一个欧氏色响应读数与闭合色标量的同站交换。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
triplet = run_path(str(root / "ch39-triplet-at-selected-scale.py"))
native = triplet["cover"]["geometry"]["study"]["source"]["native"]
six = native["six"]


def inverse_entry():
    cover = triplet["cover"]
    model, block = cover["model"], cover["block"]
    phases = model["phases"](acb.zeta_zero(36).imag)
    matrix = model["matrix"](0, phases)
    light, rest = range(9), range(9, 19)
    link = block(matrix, light, rest)
    schur = block(matrix, light, light)-link*block(matrix, rest, rest).inv()*link.conjugate().transpose()
    return schur.inv()[0, 0].real


def verify():
    ctx.prec = 384
    native["refresh_geometry"]()
    inv = inverse_entry()
    grids = six["grids"](37257, (632,804))+six["grids"](78597, (632,724,804))
    spectra = [[six["spectrum"](size, h, far) for h in (35,36)] for size, far in grids]
    units = [(sum(v.log() for v in pair[0][:9])/9).exp() for pair in spectra]
    towers = [[[1024*unit/v for v in spectrum] for spectrum in pair]
              for unit, pair in zip(units, spectra)]
    rho = (-2*arb("24.235")).exp().union((-2*arb("24.173")).exp())
    def y(w):
        return ((1+4*w)/(1-w))**2
    ymin, ymax = [y(arb(w)) for w in ("-.24997","-.24907")]
    losses, gains, minimum, maximum = [], [], [], []
    target = [v for pair in towers for v in pair[1]]
    for b in range(4,12):
        for g in (0,1,2,3,b):
            r = [v/units[b] for v in towers[g][0]+target]
            m1, m2 = sum(r), sum(x*x for x in r)
            slope = (1-rho)*m1/(240*arb.pi())
            loss = (1+rho)*m2*ymax/(14*m1)
            factor = 1024*units[g]*inv/(units[b]*slope)
            losses.append(loss)
            gains.append(factor.union(factor/(1-loss)))
            minimum.append(slope*ymin*(1-loss))
            maximum.append(slope*ymax)
    for label, data in (("线性反演相对读数损失",losses), ("Q²C_v/欧氏色读数",gains),
                        ("实一次读数下界",minimum), ("实一次读数上界",maximum)):
        print(label, min(float(x.lower()) for x in data), max(float(x.upper()) for x in data))
    assert all(v > arb("4.2274e-7") for v in minimum)
    assert all(v < arb(".00040697") for v in maximum)
    assert all(arb("7.5760") < v < arb("7.5783") for v in gains)
    assert max(losses) < arb(".000284")
    # 直接以原闭式核检查两个极端一次质量倍率下的矩界。
    scalar = run_path(str(root / "ch39-finite-color-gravity-dirac.py"))["scalar"]
    sample = (-2*arb("24.2")).exp()
    sample_slope = (1-sample)*m1/(240*arb.pi())
    for end in (ymin, ymax):
        signal = sum(scalar(1, end*x)-scalar(sample, end*x) for x in r)/(12*arb.pi())
        assert sample_slope*end*(1-loss) < signal < sample_slope*end


if __name__ == "__main__":
    verify()
