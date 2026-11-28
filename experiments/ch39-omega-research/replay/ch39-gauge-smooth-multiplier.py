"""Finite-momentum response of the inverse electroweak gap to even masses."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
fixed, ladder = joint["fixed"], joint["ladder"]


def subtracted(sheet, mass2, high, low, vector):
    # Evaluate shell kernels at point endpoints to avoid dependency loss.
    lo = sheet(mass2.upper(), high.lower(), vector)
    hi = sheet(mass2.lower(), high.upper(), vector)
    # log(1+t)<=t and both angular weights integrate to 1/2.
    reference = arb(0).union(low/(8*mass2))
    return lo.union(hi) - reference


def gap_response(model, rows, unit, scale):
    low = (model["mz"]/unit)**2
    high = low*(2*scale).exp()
    change = arb(0)
    for h, weight, vector in rows:
        old = subtracted(model["sheet"], (23*h)**2, high, low, vector)
        new = subtracted(model["sheet"], (32*h)**2, high, low, vector)
        change += weight*(old-new)
    return change/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    unit = arb("2.435e18")/724**2
    for n in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, n)
        ctx.prec = 384
        rows = [(h, arb(7), True) for h in levels[0]]
        for q, weyl in zip(model["charges"], model["weyl"]):
            if q % 2 == 0:
                assert levels[q][2] < 9 < levels[q][3]
                assert weyl[1] == 0 and weyl[0] > 0
                rows.extend((h, 2*weyl[0], False) for h in levels[q][3:])
        low = gap_response(model, rows, unit, arb("28.940"))
        high = gap_response(model, rows, unit, arb("29.140"))
        assert arb(".07211") < low < high < arb(".10281")
        print(n, "inverse electroweak gap change", low.lower().str(12), high.upper().str(12))


if __name__ == "__main__":
    verify()
