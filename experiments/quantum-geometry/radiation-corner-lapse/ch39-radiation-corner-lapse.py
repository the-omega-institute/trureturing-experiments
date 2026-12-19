"""Clock-preserving lapse on a planar viscosity trace with a corner."""

from argparse import ArgumentParser
from hashlib import sha256
from math import cos, exp, expm1, pi, sqrt
from pathlib import Path
from runpy import run_path


SOURCE_SHA = "0ba7180ee96977ea65bab1343afb7b7c1bc957f1d84ada7ef53a8b2c1070e7ea"


def lam_from_momentum(z):
    low, high = 1.0, sqrt(z)+1
    for _ in range(50):
        middle = (low+high)/2
        if middle*middle-1/middle < z:
            low = middle
        else:
            high = middle
    return (low+high)/2


def ratio(x, delta):
    y0 = sqrt(9+delta*delta)
    d = delta*(1+delta/y0)
    slope = 12*y0*d/(6*y0+sqrt(36*y0*y0+24*x*y0*d))
    kappa = x*slope/9
    return (2*y0/3)/kappa, kappa


def lapse_profile(solve, x, delta, cells):
    backwards, _, gap, _ = solve(x,delta,cells)
    w = backwards[::-1]
    step = pi/cells
    flux = 0.0
    midpoints = []
    for index in range(cells):
        slope = (w[index]-w[index+1])/step
        assert slope > 0
        lam = lam_from_momentum(x*slope*slope/36)
        k = x*slope/(9*lam)
        y = delta*cos((index+0.5)*step)-(w[index]+w[index+1])/2
        coefficient = 2*y/3
        half_decay = coefficient*step/(2*k)
        equilibrium = 2*k/coefficient
        mid_flux = flux*exp(-half_decay)-equilibrium*expm1(-half_decay)
        midpoints.append(mid_flux/k)
        flux = flux*exp(-2*half_decay)-equilibrium*expm1(-2*half_decay)
    return gap, midpoints[0], midpoints[-1], flux


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", nargs="?", type=Path,
        default=Path(__file__).resolve().parent.parent/"radiation-exact-viscosity-trace"
        /"ch39-radiation-exact-viscosity-trace.py",
    )
    source = parser.parse_args().source
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    solve = run_path(str(source))["solve"]
    for x,delta in ((10.0,sqrt(3)),(16.0,sqrt(3)),(10.0,4.5)):
        exponent, kappa = ratio(x,delta)
        print(f"X={x:g}, delta={delta:.8f}, endpoint exponent={exponent:.8f}")
        for cells in (256,512,1024,2048,4096):
            gap, corner, opposite, flux = lapse_profile(solve,x,delta,cells)
            print(f"  cells={cells:4d}: gap={gap:.8f}, lapse near corner={corner:.8f}, "
                  f"opposite={opposite:.8f}, endpoint flux={flux:.8g}")
        assert corner < 0.01
        assert flux < 0.03
        if exponent > 1+1e-8:
            print(f"  finite limit prediction {2/(kappa*(exponent-1)):.8f}")


if __name__ == "__main__":
    main()
