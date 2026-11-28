"""Enclose the derivatives along the late electroweak branch of each spectrum."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

seed = run_path(str(Path(__file__).with_name("ch39-gauge-seed-uniqueness.py")))


def verify(model, initial, read, index):
    ctx.prec = 192
    late_window = arb("29.036").union(arb("29.043"))
    bounds = [(arb(".00046"), arb(".00133")), (arb(".9625"), arb(".9707")),
              (arb(".9734"), arb(".9782"))]
    enclosures = []

    def observe(t, step, gauge, velocity, sensitivity):
        times = t.union(t + step)
        gap = 1/gauge[0] - 1/gauge[1]
        if not times.overlaps(late_window) or not gap.contains(0):
            return
        f_t = velocity[0] - velocity[1]
        assert f_t > 0
        scale = -(sensitivity[0] - sensitivity[1]) / f_t
        residual = sensitivity[2] - sensitivity[1] + (velocity[2] - velocity[1])*scale
        strong = sensitivity[2] + velocity[2]*scale
        derivatives = [scale, residual, strong]
        for (lo, hi), actual in zip(bounds, derivatives):
            assert lo < actual < hi, (index, times, actual)
        if enclosures:
            enclosures[:] = [a.union(b) for a, b in zip(enclosures, derivatives)]
        else:
            enclosures.extend(derivatives)

    seed["bound"](model, initial, read, index, wide=True, observe_terminal=observe)
    assert len(enclosures) == 3
    print(index, "scale, strong–weak gap, strong inverse coupling:",
          *(v.str(10) for v in enclosures), flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    source = seed["fixed"]["chiral"]["source"]
    model, _, _, initial, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    ladder = seed["ladder"]
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        verify(model, initial, read, index)
