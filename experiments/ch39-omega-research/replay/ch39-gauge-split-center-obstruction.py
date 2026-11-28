"""Check the high-scale separating inequality with independent even mass multipliers."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-gauge-finite-global-obstruction.py")))
joint, fixed, ladder, project = (prior[k] for k in ("joint", "fixed", "ladder", "project"))


def derivative_lower_bound(mass2, momentum2, scalar):
    """Integrate the angular weight exactly on each cell, using its lowest response."""
    total = arb(0)
    for j in range(12):
        left, right = arb(j)/12, arb(j + 1)/12
        cube_difference = right**3 - left**3
        weight = cube_difference/2 if scalar else (3*(right-left) - cube_difference)/4
        z = momentum2.lower()*(1-right**2)/(4*mass2.upper())
        total += weight*2*z/(1+z)
    return total


def high_scale_bounds(model, levels, initial, direction, low, scale):
    vacuum_slope = -project(model["beta"], direction)
    value = 2*arb.pi()*project(initial, direction) + scale*vacuum_slope
    slope = vacuum_slope
    high = low*(2*scale).exp()
    for charge, weyl in zip(model["charges"], model["weyl"]):
        if charge % 2 == 0:
            continue
        terms = [(2*project(weyl, direction), False)]
        if charge == 3:
            terms.append((project(model["higgs"], direction), True))
        for coefficient, scalar in terms:
            kernel = model["scalar"] if scalar else lambda m,p: model["sheet"](m,p,False)
            for height in levels[charge][3:]:
                mass2 = height**2
                a = kernel(mass2.upper(), high.lower())
                b = kernel(mass2.lower(), high.upper())
                value -= coefficient*(a.union(b) - arb(0).union(low/(8*mass2)))
                if coefficient > 0:
                    slope -= coefficient
                else:
                    assert coefficient < 0
                    slope -= coefficient*derivative_lower_bound(mass2, high, scalar)
    return value/(2*arb.pi()), slope/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    low = (model["mz"]/(arb("2.435e18")/724**2))**2
    initial = [*joint["inverse_inputs"](arb("127.96"), arb(".23125")), 1/arb(".119")]
    direction = (-arb(3)/4, -arb(1)/4, arb(1))
    coefficients = {q: 2*project(w, direction) for q,w in zip(model["charges"], model["weyl"])}
    ratio = arb("1.121")
    assert coefficients[2] > 0 and coefficients[4] < 0 and coefficients[6] < 0
    assert coefficients[2]*(ratio*arb("1.0115"))**2 < -coefficients[6]
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        ctx.prec = 384
        two, six = levels[2][3:], levels[6][3:]
        assert len(two) == len(six) == 16
        largest_ratio = max(b.upper()/a.lower() for a,b in zip(two,six))
        assert largest_ratio < ratio
        value, slope = high_scale_bounds(model, levels, initial, direction, low, arb("29.900"))
        assert value > arb(".4775") and slope > arb(".5985")
        print(index, "height ratio upper, K endpoint and slope lower",
              largest_ratio.upper().str(12), value.lower().str(12), slope.lower().str(12))


if __name__ == "__main__":
    verify()
