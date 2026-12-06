"""Verify the forward crossing words and vertex margins at both cubic phases."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def verify_phase(registry, native, coefficients, cut, launch_sign):
    variable = native["T"]
    factor = Poly.from_list(coefficients, variable, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    scale = ((1+cut*cut)*16*(1+slope**2)).sqrt()
    shorts, longs = registry["matched_routes"](native, root)
    phase_reading = abs(1-2*slope)/(5*(1+slope**2)).sqrt()
    if cut == 3:
        assert phase_reading > arb(".10")
    else:
        assert phase_reading < arb(".04")
    counts = Counter()

    for endpoint in shorts.keys() & longs.keys():
        for label, routes in enumerate((shorts[endpoint], longs[endpoint])):
            for route in set(routes):
                signs = []
                for index, (constants, slopes) in enumerate(route):
                    numerator = constants[0]-cut*constants[1]+(slopes[0]-cut*slopes[1])*slope
                    reading = numerator/scale
                    margin = arb(".037") if index == 0 else arb(".073")
                    assert abs(reading) > margin
                    signs.append(1 if reading > 0 else -1)
                expected = (launch_sign, launch_sign, -launch_sign)
                if label:
                    expected += (launch_sign,)
                assert tuple(signs) == expected
                counts[label] += 1
    assert counts == {0: 16, 1: 8}
    return sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys())


if __name__ == "__main__":
    ctx.prec = 128
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    pairs = sum(verify_phase(registry, native, coefficients, cut, sign)
                for coefficients, cut, sign in zip(registry["PHASES"], (3, 2), (-1, 1), strict=True))
    assert pairs == 128
    print("All 128 pairs: one forward hyperplane crossing on one turn and two on two turns.")
    print("Launch clears .037 and every later vertex clears .073 in absolute spinor overlap.")
    print("The initial c=2 report determines the phase at threshold .07 with error .03.")
