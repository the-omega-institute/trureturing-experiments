"""Certify a one-axis Hopf pilot for the native arithmetic cut at 23."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent
PRIME = 23
PILOT = (".00099", ".00101")
HEIGHT_ERROR = ".0005"
REPORT_BANDS = (
    ("-.062904", "-.061278"),
    ("-.058517", "-.056934"),
    ("-.056604", "-.054989"),
    ("-.048031", "-.046526"),
    ("-.026397", "-.025126"),
    ("-.023529", "-.022290"),
)


def target_polynomials(u):
    return (
        (5666*u**2+2103*u+2435)/8888,
        (1814*u**2+2209*u+3571)/8888,
        (342*u**2+349*u-179)/368,
        (534*u**2+1235*u-244)/1546,
        (-94*u**2-51*u+34)/184,
        (1014*u**2+747*u+770)/1546,
    )


def evaluate(poly, slope):
    result = arb(0)
    for coefficient in poly.all_coeffs():
        result = result*slope+arb(str(coefficient))
    return result


def check_target_valuation(target, lifted_root, parity):
    denominator, numerator = (1-target).clear_denoms()
    divisor = int(denominator)
    assert divisor % (PRIME**2) != 0
    assert numerator.eval(lifted_root) % PRIME != 0
    assert (divisor % PRIME == 0) == bool(parity)


def verify_phase(registry, native, coefficients, trigger, lifted_root):
    t = native["T"]
    factor = Poly.from_list(coefficients, t, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    u = t if trigger == 3 else (1-t)/(1+t)
    canonical = registry["reduce_rational"](2*u**3+u**2+2*u-1, factor)
    assert canonical.is_zero
    targets = tuple(registry["reduce_rational"](expr, factor) for expr in target_polynomials(u))
    shorts, longs = registry["matched_routes"](native, root)
    dot, multiply, conjugate = (native[key] for key in ("dot", "multiply", "conjugate"))

    def hopf(point):
        value = multiply(multiply(point, native["AXIS"]), conjugate(point))
        return tuple(coordinate/dot(point, point) for coordinate in value[1:])

    def spinor(vertex, value):
        return tuple(a+b*value for a, b in zip(*vertex))

    @cache
    def certify_edge(edge):
        start, finish = (spinor(vertex, t) for vertex in edge)
        left, right = (p[0]-trigger*p[1] for p in (start, finish))
        cut = tuple(right*a-left*b for a, b in zip(start, finish))
        chord = (1-dot(hopf(cut), hopf(finish)))/2
        target = registry["reduce_rational"](chord, factor)
        index = targets.index(target)
        modulus = PRIME**2
        residues = [tuple((a+b*lifted_root) % modulus for a, b in zip(*vertex)) for vertex in edge]
        left, right = (point[0]-trigger*point[1] for point in residues)
        norm_residue = sum((right*a-left*b)**2 for a, b in zip(*residues)) % modulus
        assert norm_residue != 0
        parity = int(norm_residue % PRIME == 0)
        check_target_valuation(target, lifted_root, parity)

        a, b = (spinor(vertex, slope) for vertex in edge)
        endpoint = hopf(b)
        assert registry["reduce_rational"](hopf(finish)[0], factor).is_zero
        raw_axis = multiply(b, conjugate(a))[1:]
        axis = tuple(x/dot(raw_axis, raw_axis).sqrt() for x in raw_axis)
        latitude = dot(axis, endpoint)
        radius_squared = 1-latitude**2
        # For a backward angle d, m = radius_squared * sin(d)**2.
        assert radius_squared > 0
        chord_at_start = (1-dot(hopf(a), endpoint))/2
        numerical_target = evaluate(target, slope)
        assert arb(".00169") < numerical_target < arb(".78")
        assert chord_at_start-numerical_target > arb(".01")
        pilot = arb(PILOT[0]).union(arb(PILOT[1]))/radius_squared
        assert 0 < pilot < 1
        # n x H_e has first component n_j H_{e,k} - n_k H_{e,j}.
        cross_component = axis[1]*endpoint[2]-axis[2]*endpoint[1]
        height = 2*axis[0]*latitude*pilot-2*cross_component*(pilot*(1-pilot)).sqrt()
        return index, parity, height+arb(0, HEIGHT_ERROR), numerical_target

    counts = Counter()
    bounds = {}
    target_bounds = {}
    for endpoint in shorts.keys() & longs.keys():
        for label, routes in enumerate((shorts[endpoint], longs[endpoint])):
            for route in set(routes):
                index, parity, report, numerical_target = certify_edge(route[-2:])
                assert parity == label == (index in (2, 4))
                counts[index] += 1
                bounds[index] = bounds.get(index, report).union(report)
                target_bounds[index] = target_bounds.get(index, numerical_target).union(numerical_target)
    assert counts == {index: 4 for index in range(6)}
    assert sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys()) == 64
    polynomial = Poly.from_list(coefficients, t, domain=QQ)
    assert polynomial.eval(lifted_root) % PRIME**2 == 0
    assert polynomial.diff().eval(lifted_root) % PRIME != 0
    return bounds, target_bounds


if __name__ == "__main__":
    ctx.prec = 160
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    first, second = [verify_phase(registry, native, coefficients, trigger, root)
                     for coefficients, trigger, root in zip(registry["PHASES"], (3, 2), (301, 521), strict=True)]
    combined = [first[0][index].union(second[0][index]) for index in range(6)]
    assert all(arb(low) < report < arb(high)
               for report, (low, high) in zip(combined, REPORT_BANDS, strict=True))
    assert all(a < b for a, b in zip(combined, combined[1:]))
    for index, report in enumerate(combined):
        target = first[1][index].union(second[1][index])
        print(f"{index+1}: report {report.lower().str(10)} to {report.upper().str(10)}; cut {float(target):.9f}")
    print("One pilot height selects the algebraic cut of all 128 pairs without phase registration.")
