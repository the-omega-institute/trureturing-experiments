"""Classify integer even multipliers on the native charge-two crossing branch."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-gauge-charge-selective-crossings.py")))
fixed, ladder, projected = (prior[k] for k in ("fixed", "ladder", "projected"))


def angular_derivative(z, kind):
    """Bound the angular average of 2t/(1+t), t=z(1-u²), on 24 cells."""
    total = arb(0)
    for j in range(24):
        a, b = arb(j)/24, arb(j+1)/24
        cubic = b**3-a**3
        weights = {"F": (3*(b-a)-cubic)/4, "V": (8*(b-a)-cubic)/14, "S": cubic/2}
        left = z.lower()*(1-b**2)
        right = z.upper()*(1-a**2)
        total += weights[kind]*(2*left/(1+left)).union(2*right/(1+right))
    return total


def certify_slopes(model, rows, low, lbox):
    beta = model["beta"]
    slope_f = -(beta[0]-beta[1])
    slope_s = -(beta[2]-beta[1]) - 5*slope_f/8
    scale_g = arb(0)
    for h, weights, kind, charge in rows:
        variable = charge in (0,4,6)
        factor = arb(64).union(arb(100)) if variable else 1
        mass2 = (factor*h)**2
        zref = low/(4*mass2)
        zmin = low*(2*lbox.lower()).exp()/(4*mass2.upper())
        zmax = low*(2*lbox.upper()).exp()/(4*mass2.lower())
        deriv = angular_derivative(zmin.union(zmax), kind)
        f = weights[0]-weights[1]
        g = weights[2]-weights[1]
        slope_f -= f*deriv
        slope_s -= (g-5*f/8)*deriv
        if variable:
            scale_g += g*(deriv-arb(0).union(zref))
    unit = 2*arb.pi()
    assert slope_f/unit > arb("2.14") and slope_s/unit > arb(".60")
    assert scale_g/unit < -arb(".09")


def predict(model, rows, low, multiplier, e, s):
    e, s = arb(e), arb(s)
    initial_f = e*(3-8*s)/5
    def gap(scale):
        return projected(model, rows, low, (1,-1,0), initial_f, scale, 1, multiplier)
    left, right = arb("30.21"), arb("30.33")
    assert gap(left) < 0 < gap(right)
    for _ in range(18):
        mid = (left+right)/2
        value = gap(mid)
        if value < 0:
            left = mid
        else:
            assert value > 0
            right = mid
    scale = left.union(right)
    offset = projected(model, rows, low, (0,-1,1), -e*s, scale, 1, multiplier)
    assert offset < 0
    return -1/offset


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    low = (model["mz"]/(arb("2.435e18")/724**2))**2
    small, large = ("127.96",".23125"), ("127.90",".23133")
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        ctx.prec = 384
        rows = prior["rows_of"](model, levels)
        certify_slopes(model, rows, low, arb("30.21").union(arb("30.33")))
        def alpha(multiplier, corner):
            return predict(model, rows, low, multiplier, *corner)
        # F increases with its input gap and the multiplier. These two corner
        # brackets cover the entire rectangle; positive initial inverses bracket it.
        alpha(100, small)
        alpha(64, large)
        assert alpha(71, large) < arb(".11894")
        assert alpha(86, small) > arb(".11703")
        lower, upper = alpha(76, small), alpha(76, large)
        assert lower > arb(".11782") and upper < arb(".11839")
        if index == 12610:
            assert alpha(70, large) > arb(".11906")
        if index == 58214:
            assert alpha(87, small) < arb(".11698")
        print(index, "multiplier 76, strong input extremes",
              lower.lower().str(10), upper.upper().str(10))


if __name__ == "__main__":
    verify()
