"""Certify a larger height-error budget for the three-level forward pilot."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent
GROUPS = (0, 0, 1, 2, 1, 2)
COORDINATE_ROWS = frozenset((1, 4, 5))
CELLS = 8192
HEIGHT_BANDS = (
    ("-.927062", "-.925397"),
    ("-.891398", "-.889513"),
    ("-.709682", "-.708825"),
    (".922020", ".923883"),
    ("-.273087", "-.272922"),
    ("-.528751", "-.526890"),
)


def first_crossing_band(profiles):
    lower, upper = arb(".317"), arb(".319")
    report = None
    for leg, (length, height, endpoint) in enumerate(profiles):
        if leg == 0:
            assert (1-endpoint[0]-endpoint[1])/2 > upper
        for i in range(CELLS):
            fraction = (arb(i)/CELLS).union(arb(i+1)/CELLS)
            angle = 2*length*fraction
            phase = (1, angle.cos(), angle.sin())
            chord = (1-sum(a*b for a, b in zip(endpoint, phase, strict=True)))/2
            if chord < lower:
                assert report is not None
                return report
            if not chord > upper:
                value = sum(a*b for a, b in zip(height, phase, strict=True))
                report = value if report is None else report.union(value)
    raise AssertionError("No first-crossing window certified")


def phase_bands(registry, native, pilot, geometric, coefficients, trigger):
    t = native["T"]
    factor = Poly.from_list(coefficients, t, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    u = t if trigger == 3 else (1-t)/(1+t)
    reduce = registry["reduce_rational"]
    targets = [reduce(value, factor) for value in pilot["target_polynomials"](u)]
    dot, multiply, conjugate = (native[key] for key in ("dot", "multiply", "conjugate"))

    def point(vertex, value):
        return tuple(a+b*value for a, b in zip(*vertex, strict=True))

    shorts, longs = registry["matched_routes"](native, root)
    counts = Counter()
    bands = {}
    for key in shorts.keys() & longs.keys():
        terminal = point(shorts[key][0][-1], t)
        terminal_hopf = multiply(multiply(terminal, native["AXIS"]), conjugate(terminal))[1:]
        assert reduce(terminal_hopf[0], factor).is_zero
        coordinate = any(reduce(component, factor).is_zero for component in terminal_hopf[1:])
        for parity, routes in enumerate((shorts[key], longs[key])):
            for route in set(routes):
                start, finish = (point(vertex, t) for vertex in route[-2:])
                left, right = (p[0]-trigger*p[1] for p in (start, finish))
                cut = tuple(right*a-left*b for a, b in zip(start, finish, strict=True))
                relative = multiply(conjugate(finish), cut)
                chord = sum(x**2 for x in relative[2:])/dot(relative, relative)
                index = targets.index(reduce(chord, factor))
                assert parity == (GROUPS[index] == 1)
                assert coordinate == (index in COORDINATE_ROWS)
                value = first_crossing_band(geometric["profiles"](route, slope, {"point": point}, native))
                bands[index] = bands[index].union(value) if index in bands else value
                counts[index] += 1
    assert counts == {i: 4 for i in range(6)}
    return bands, sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys())


if __name__ == "__main__":
    ctx.prec = 160
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    pilot = run_path(str(ROOT / "native-seam-prime-23-hopf-pilot.py"))
    geometric = run_path(str(ROOT / "native-seam-first-hopf-overlap.py"))
    runs = [phase_bands(registry, native, pilot, geometric, phase, trigger)
            for phase, trigger in zip(registry["PHASES"], (3, 2), strict=True)]
    assert sum(count for _, count in runs) == 128
    bands = [runs[0][0][i].union(runs[1][0][i]) for i in range(6)]
    ranges = [tuple(map(arb, band)) for band in HEIGHT_BANDS]
    assert all(lo < observed < hi for observed, (lo, hi) in zip(bands, ranges, strict=True))
    for i, j in combinations(range(6), 2):
        if GROUPS[i] != GROUPS[j]:
            left_low, left_high = ranges[i]
            right_low, right_high = ranges[j]
            gap = (left_low-right_high).max(right_low-left_high)
            assert gap > arb(".179"), (i+1, j+1, gap)
            if (i in COORDINATE_ROWS) == (j in COORDINATE_ROWS):
                assert gap > arb(".215"), (i+1, j+1, gap)
    for i, band in enumerate(bands, 1):
        print(f"{i}: {band.lower().str(10)} to {band.upper().str(10)}")
    print("At pilot m=.318 and chord error .001, height error .0895 allows all 128 pairs.")
    print("Using the registered terminal direction allows height error .1075 at the same pilot.")
