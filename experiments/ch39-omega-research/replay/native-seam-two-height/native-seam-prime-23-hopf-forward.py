"""Replay the forward single-axis prime-23 cut acquisition."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ, Symbol, factorint, resultant


ROOT = Path(__file__).resolve().parent
PILOT = (".159", ".161")
HEIGHT_ERROR = ".01"
CELLS = 4096
REPORT_BANDS = (
    ("-.745156", "-.721190"),
    ("-.702419", "-.678225"),
    ("-.624275", "-.602034"),
    (".669750", ".695140"),
    ("-.257685", "-.236714"),
    ("-.372021", "-.348924"),
)


def near_finish_targets(u, reverse_targets):
    return (
        (-2594*u**2-1404*u+1735)/48631,
        (2438*u**2+1807*u+919)/97262,
        reverse_targets[2],
        (-7252*u**2+2364*u+1219)/191858,
        reverse_targets[4],
        (1176*u**2+4802*u+2395)/191858,
    )


def check_inert_places(pilot):
    # The integral generator x=2u lets us bound support using integer norms.
    x = Symbol("x")
    polynomial = Poly(x**3+x**2+4*x-4, x, domain=QQ)
    places = ((11, 3), (23, 4))
    for prime, root in places:
        assert sum(polynomial.eval(a) % prime == 0 for a in range(prime)) == 1
        assert polynomial.eval(root) % prime == 0
        assert polynomial.discriminant() % prime != 0

    reverse = pilot["target_polynomials"](x/2)
    forward = near_finish_targets(x/2, reverse)
    expected = ((1, 0), (1, 0), (0, 1), (0, 0), (0, 1), (0, 0))
    for table in (reverse, forward):
        for target, signature in zip(table, expected, strict=True):
            denominator, numerator = Poly(1-target, x, domain=QQ).clear_denoms()
            norm = int(resultant(polynomial, numerator))
            support = factorint(abs(norm*int(denominator)))
            assert {p for p in support if p % 4 == 3} <= {11, 23}
            for (prime, root), parity in zip(places, signature, strict=True):
                assert numerator.eval(root) % prime != 0
                assert denominator % prime**2 != 0
                assert (denominator % prime == 0) == bool(parity)


def certify_crossings(profiles):
    lower, upper = map(arb, PILOT)
    report = None
    crossed = False
    for leg_index, (length, height, endpoint) in enumerate(profiles):
        if leg_index == 0:
            assert (1-endpoint[0]-endpoint[1])/2 > upper
        for step in range(CELLS):
            if crossed and leg_index == len(profiles)-1:
                break
            fraction = (arb(step)/CELLS).union(arb(step+1)/CELLS)
            angle = 2*length*fraction
            phase = (1, angle.cos(), angle.sin())
            chord = (1-sum(c*x for c, x in zip(endpoint, phase)))/2
            if leg_index < len(profiles)-1:
                assert chord > arb(".031")
            if crossed:
                continue
            if chord < lower:
                crossed = True
            elif not chord > upper:
                value = sum(c*x for c, x in zip(height, phase))+arb(0, HEIGHT_ERROR)
                report = value if report is None else report.union(value)
    assert crossed and report is not None
    return report


def verify_phase(registry, native, pilot, first_cross, coefficients, trigger, lifted_root):
    t = native["T"]
    phase_polynomial = Poly.from_list(coefficients, t, domain=QQ)
    prime = pilot["PRIME"]
    assert phase_polynomial.eval(lifted_root) % prime**2 == 0
    assert phase_polynomial.diff().eval(lifted_root) % prime != 0
    factor = phase_polynomial.monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    u = t if trigger == 3 else (1-t)/(1+t)
    reduce = registry["reduce_rational"]
    assert reduce(2*u**3+u**2+2*u-1, factor).is_zero
    reverse_targets = pilot["target_polynomials"](u)
    reverse = [reduce(expr, factor) for expr in reverse_targets]
    forward = [reduce(expr, factor) for expr in near_finish_targets(u, reverse_targets)]
    shorts, longs = registry["matched_routes"](native, root)
    dot, multiply, conjugate = (native[key] for key in ("dot", "multiply", "conjugate"))

    def spinor(vertex, value):
        return tuple(a+b*value for a, b in zip(*vertex))

    def hopf(point):
        value = multiply(multiply(point, native["AXIS"]), conjugate(point))
        return tuple(coordinate/dot(point, point) for coordinate in value[1:])

    def chord(point, terminal):
        return (1-dot(hopf(point), hopf(terminal)))/2

    counts = Counter()
    bands = {}
    for endpoint in shorts.keys() & longs.keys():
        for label, routes in enumerate((shorts[endpoint], longs[endpoint])):
            for route in set(routes):
                start, finish = (spinor(vertex, t) for vertex in route[-2:])
                left, right = (p[0]-trigger*p[1] for p in (start, finish))
                reference_cut = tuple(right*a-left*b for a, b in zip(start, finish))
                index = reverse.index(reduce(chord(reference_cut, finish), factor))
                assert label == (index in (2, 4))
                cut = reference_cut if label else tuple(a+6*b for a, b in zip(start, finish))
                target = reduce(chord(cut, finish), factor)
                assert target == forward[index]
                pilot["check_target_valuation"](target, lifted_root, label)
                value = pilot["evaluate"](target, slope)
                assert arb(".00169") < value < arb(".024")
                report = certify_crossings(tuple(first_cross["profiles"](
                    route, slope, {"point": spinor}, native)))
                bands[index] = report if index not in bands else bands[index].union(report)
                counts[index] += 1
    assert counts == {index: 4 for index in range(6)}
    assert sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys()) == 64
    return bands


if __name__ == "__main__":
    ctx.prec = 160
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    pilot = run_path(str(ROOT / "native-seam-prime-23-hopf-pilot.py"))
    first_cross = run_path(str(ROOT / "native-seam-first-hopf-overlap.py"))
    check_inert_places(pilot)
    first, second = [verify_phase(registry, native, pilot, first_cross, coefficients, trigger, root)
                     for coefficients, trigger, root in zip(registry["PHASES"], (3, 2), (301, 521), strict=True)]
    bands = [first[index].union(second[index]) for index in range(6)]
    assert all(arb(lower) < report < arb(upper)
               for report, (lower, upper) in zip(bands, REPORT_BANDS, strict=True))
    ordered_bands = sorted(tuple(map(arb, pair)) for pair in REPORT_BANDS)
    assert all(a[1] < b[0] for a, b in zip(ordered_bands, ordered_bands[1:]))
    for index, value in enumerate(bands):
        print(f"{index+1}: {value.lower().str(10)} to {value.upper().str(10)}")
    print("All 128 pairs: one forward pilot identifies an exact cut with the required prime-23 parity.")
    print("Both cut tables have odd-place inert support {11, 23}, with parities fixed by profile.")
