"""Check the terminal-anchored parity cut and its noisy overlap readout."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent
PRIME = 23
PHASE_CUTS = ((3, 301), (2, 521))


def verify_phase(registry, native, coefficients, cut, lifted):
    variable = native["T"]
    factor = Poly.from_list(coefficients, variable, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    shorts, longs = registry["matched_routes"](native, root)
    multiply, conjugate, dot = (native[name] for name in ("multiply", "conjugate", "dot"))

    def hopf(point):
        numerator = multiply(multiply(point, native["AXIS"]), conjugate(point))
        return tuple(term/dot(point, point) for term in numerator[1:])

    @cache
    def observe(edge):
        start, finish = [tuple(a+b*slope for a, b in zip(*vertex)) for vertex in edge]
        total = 16*(1+slope**2)
        scale = ((1+cut*cut)*total).sqrt()
        start_reading = (start[0]-cut*start[1])/scale
        finish_reading = (finish[0]-cut*finish[1])/scale
        assert start_reading*finish_reading < 0
        assert abs(finish_reading) > arb("0.06")
        zero = start_reading/(start_reading-finish_reading)
        limit = zero + arb("0.06")/abs(start_reading-finish_reading)
        assert 0 < zero < limit < 1
        terminal = hopf(finish)

        def log_overlap(s):
            point = tuple((1-s)*a+s*b for a, b in zip(start, finish))
            kappa = (1+dot(hopf(point), terminal))/2
            assert kappa > 0
            return -kappa.log()/2

        modulus = PRIME**2
        residues = [tuple((a+b*lifted) % modulus for a, b in zip(*vertex)) for vertex in edge]
        left, right = (point[0]-cut*point[1] for point in residues)
        value = sum((right*a-left*b)**2 for a, b in zip(*residues)) % modulus
        assert value != 0
        parity = int(value % PRIME == 0)
        return parity, log_overlap(limit), log_overlap(zero), zero

    counts = Counter()
    for endpoint in shorts.keys() & longs.keys():
        for label, routes in enumerate((shorts[endpoint], longs[endpoint])):
            for path in set(routes):
                parity, lo, hi, zero = observe(path[-2:])
                assert parity == label
                if label == 0:
                    assert arb("0.096") < lo < hi < arb("0.741")
                    assert zero < arb("0.323")
                else:
                    assert 0 < lo < hi < arb("0.0042")
                    assert zero > arb("0.905")
                counts[label] += 1
    assert counts == {0: 16, 1: 8}
    pairs = sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys())
    assert pairs == 64
    # The pinned simple roots fix the chosen prime above 23.
    polynomial = Poly.from_list(coefficients, variable, domain=QQ)
    assert polynomial.eval(lifted) % PRIME**2 == 0
    assert polynomial.diff().eval(lifted) % PRIME != 0
    return pairs


if __name__ == "__main__":
    ctx.prec = 128
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    total = sum(verify_phase(registry, native, coefficients, cut, root)
                for coefficients, (cut, root) in zip(registry["PHASES"], PHASE_CUTS, strict=True))
    assert total == 128
    print("All 128 pairs: terminal-side hyperplane cut has even norm parity for one turn and odd for two.")
    print("With trigger error .03, terminal Hopf log clock lies in (.096,.741) or [0,.0042).")
    print("A single log report with absolute error .045 recovers the parity at threshold .05.")
