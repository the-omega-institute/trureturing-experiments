"""Replay of the monotone radiation contact gap at fixed momentum amplitude."""

from argparse import ArgumentParser
from hashlib import sha256
from math import sqrt
from pathlib import Path
from runpy import run_path


SOURCE_SHA = "0ba7180ee96977ea65bab1343afb7b7c1bc957f1d84ada7ef53a8b2c1070e7ea"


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
    for delta in (0.5, sqrt(3), 4.5):
        t = delta/sqrt(9+delta*delta)
        derivative_bound = max(2-t, 1+max(0, 1-(3/delta)**(2/3))**1.5)
        lower = 18/(delta*derivative_bound**2)
        upper = 1.5/(t*(1-t))
        print(f"delta={delta:.8f} contact guaranteed X<={lower:.6f}; Hessian upper {upper:.6f}")
        prior = -1.0
        for x in sorted({lower/2, lower, upper*0.9, upper, upper*1.2, 40.0, 200.0, 10000.0}):
            _, residual, gap, slope = solve(x, delta, 2048)
            assert residual < 1e-10
            assert prior <= gap+1e-10
            assert 0 <= gap+1e-10 <= 2*delta+1e-10
            prior = gap
            print(f"  X={x:11.6f} gap={gap:.9g} slope={slope:.8g}")


if __name__ == "__main__":
    main()
