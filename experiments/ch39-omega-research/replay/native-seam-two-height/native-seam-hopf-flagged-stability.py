"""Extend flagged recovery to perturbed seeds and reference directions."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb
from sympy import Poly, QQ, cancel


ROOT = Path(__file__).resolve().parent


if __name__ == "__main__":
    recovery = run_path(str(ROOT / "native-seam-hopf-flagged-recovery.py"), run_name="__main__")
    native, tag, roots, t = (recovery[key] for key in ("native", "tag", "roots", "t"))
    orbit = {point for point, _ in tag["reachable"](native, roots[0])}
    assert len(orbit) == 144
    assert orbit == {point for point, _ in tag["reachable"](native, roots[1])}
    assert all(native["act"](address, point) in orbit
               for point in orbit for address in native["LETTERS"])
    scale = native["SCALE"].as_expr()
    overlaps = {cancel(native["overlap"](point, native["act"](address, point)).as_expr()/scale)
                for point in orbit for address in native["LETTERS"]}
    expected = {
        (1-t*t)/(2+2*t*t), (1+2*t+t*t)/(2+2*t*t), (t*t-1)/(2+2*t*t),
        (1-2*t+t*t)/(2+2*t*t), -t/(1+t*t), 1/(1+t*t), t*t/(1+t*t), t/(1+t*t),
    }
    assert overlaps == expected
    # The formulas keep their strict-acute classification on 0 < t < 1.
    # Check both numerator and complement for any interior boundary.
    for overlap in overlaps:
        numerator, denominator = overlap.as_numer_denom()
        for expression in (numerator, denominator, denominator-numerator):
            poly = Poly(expression, t, domain=QQ)
            assert not poly.is_zero
            for (lower, upper), _ in poly.intervals():
                assert upper <= 0 or lower >= 1
    cutoff = recovery["cutoff"]
    for name in ("first_report", "second_report"):
        assert all(abs(value-cutoff)>arb(".0028") for value in recovery[name].values())

    seed_angle_error = arb(".0007")
    reference_error = arb(".0001")
    numeric_error = arb(".0001")
    geometry_error = 2*seed_angle_error+reference_error
    assert geometry_error < arb(".0028")
    assert 2*(geometry_error+numeric_error) < arb(".0033")
    print("The strict-acute graph is the same for every seed slope in (0, 1).")
    print("The nominal 144-ray labels are recovered at seed-angle error 0.0007, reference error 0.0001, and numeric error 0.0001.")

    field = recovery["field"]
    reduce = recovery["registry"]["reduce_rational"]
    cosine = Poly(2*t, t, domain=QQ)
    sine = Poly(2*t*t+t, t, domain=QQ)
    assert reduce((1-t*t)/(1+t*t), field) == cosine
    assert reduce(2*t/(1+t*t), field) == sine
    directions = list(recovery["pooled"])
    coefficient_pairs = []
    signed_coordinates = {
        Poly(0, t, domain=QQ): (0, 0, 0),
        Poly(1, t, domain=QQ): (1, 0, 0),
        Poly(-1, t, domain=QQ): (-1, 0, 0),
        cosine: (0, 1, 0), -cosine: (0, -1, 0),
        sine: (0, 0, 1), -sine: (0, 0, -1),
    }
    for direction in directions:
        coefficient_pairs.append(tuple(signed_coordinates[coordinate] for coordinate in direction))
    dot = native["dot"]
    start, finish, steps = arb(".3742"), arb(".3779"), 512
    for reference_name, report_name in (("FIRST", "first_report"), ("SECOND", "second_report")):
        reference = recovery[reference_name]
        nominal = recovery[report_name]
        norm = arb(dot(reference, reference)).sqrt()
        bands = [None]*len(directions)
        for index in range(steps):
            lower = start+(finish-start)*index/steps
            upper = start+(finish-start)*(index+1)/steps
            slope = lower.union(upper)
            circle = (1, (1-slope*slope)/(1+slope*slope), 2*slope/(1+slope*slope))
            for i, pairs in enumerate(coefficient_pairs):
                current = dot(reference, tuple(dot(pair, circle) for pair in pairs))/norm
                bands[i] = current if bands[i] is None else bands[i].union(current)
        margin = arb(".0001")
        valid = []
        for direction, band in zip(directions, bands, strict=True):
            if nominal[direction] < cutoff:
                assert band+margin < cutoff
            else:
                assert band-margin > cutoff
                valid.append(band)
        assert recovery["bootstrap"]["separates"](valid, arb(".0004"))
    print("Interval decoding works on all slopes in [0.3742, 0.3779], with reference and numeric errors each 0.0001.")

    def is_axis(direction):
        return sum(not coordinate.is_zero for coordinate in direction) == 1

    for direction, members in recovery["pooled"].items():
        if is_axis(direction):
            continue
        for address in set.intersection(*members.values()):
            images = [recovery["output"](ray, address) for ray in members]
            assert sum(is_axis(image) for image in images) == 2
    cutoff_magnitude = -cutoff
    assert 2*recovery["u"] > arb(".75") and 2*recovery["u"]**2+recovery["u"] > arb(".65")
    for largest in (1/arb(3).sqrt(), arb(1)):
        assert arb(".75")*largest+arb(".65")*((1-largest*largest)/2).sqrt() > cutoff_magnitude
    print("Every first reference can flag a planar fibre whose common gates have slope-independent outputs.")

    slope = start.union(finish)
    circle = (1, (1-slope*slope)/(1+slope*slope), 2*slope/(1+slope*slope))
    circle_derivative = (0, -4*slope/(1+slope*slope)**2, 2*(1-slope*slope)/(1+slope*slope)**2)
    directions_to_coefficients = dict(zip(directions, coefficient_pairs, strict=True))

    def signed_reading(reference, direction, basis):
        coordinates = [dot(pair, basis) for pair in directions_to_coefficients[direction]]
        return dot(reference, coordinates)/arb(dot(reference, reference)).sqrt()

    for direction, address in zip(recovery["valid"], recovery["selected"][:-1], strict=True):
        if is_axis(direction):
            for ray in recovery["pooled"][direction]:
                image = recovery["output"](ray, address)
                assert recovery["second_report"][image] > cutoff
                assert abs(signed_reading(recovery["SECOND"], image, circle_derivative)) > arb(".4")
        else:
            assert abs(signed_reading(recovery["FIRST"], direction, circle_derivative)) > arb(".045")

    auxiliary = (1, 2, 0)
    for direction in recovery["flagged"]:
        assert signed_reading(auxiliary, direction, circle) > cutoff+arb(".0001")
        if is_axis(direction):
            for ray in recovery["pooled"][direction]:
                image = recovery["output"](ray, 4)
                assert recovery["second_report"][image] > cutoff
                assert abs(signed_reading(recovery["SECOND"], image, circle_derivative)) > arb(".4")
        else:
            assert abs(signed_reading(auxiliary, direction, circle_derivative)) > arb(".5")
    print("One auxiliary pre-gate read after the first flag permits stable inversion of the slope.")

    rays = [ray for fibre in recovery["pooled"].values() for ray in fibre]
    inverse_norms = [dot(ray, ray).rem(field).invert(field) for ray in rays]
    expected_cosine = reduce((1+2*t-t*t)**2/(2*(1+t*t)**2), field)
    overlaps_squared = set()
    equality_count = 0
    for i, j in combinations(range(len(rays)), 2):
        numerator = dot(rays[i], rays[j]).rem(field)**2
        value = (numerator*inverse_norms[i]*inverse_norms[j]).rem(field)
        if value == expected_cosine:
            equality_count += 1
        overlaps_squared.add(value)
    assert equality_count == 72
    assert all(native["sign_at"](expected_cosine-value, roots[0]) == 1
               for value in overlaps_squared - {expected_cosine})
    radius = arb.pi()/8-recovery["u"].atan()
    assert arb(".03297") < radius < arb(".03298")
    print("The sharp projective-ray angular separation radius is pi/8-arctan(u).")
