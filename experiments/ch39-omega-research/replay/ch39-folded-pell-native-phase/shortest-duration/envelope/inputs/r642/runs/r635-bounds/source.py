"""Recheck the interval derivatives and explicit depth-38 constants."""

from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads((HERE / path).read_bytes())


def check_interval(epsilon, eta_cap):
    interval = runpy.run_path(str(HERE / "inputs" / "interval.py"))
    box, dual = interval["Interval"], interval["Dual"]
    eta = dual.make(box(0, eta_cap))
    coordinates = [dual.make(box(-epsilon, epsilon), i) for i in range(4)]
    ceilings = (2, 1, 1, 2)
    rows = {}
    for row in range(3):
        phi, psi = interval["scaled_row"](row, eta, *coordinates)
        bounds = (max(sum(g.magnitude() for g in v.gradients[:3]) for v in phi),
                  max(v.gradients[3].magnitude() for v in phi),
                  sum(g.magnitude() for g in psi.gradients[:3]),
                  psi.gradients[3].magnitude())
        grid = 2**16
        rows[str(row)] = [Q(-((-bound.numerator*grid)//bound.denominator), grid) for bound in bounds]
        assert all(bound <= limit for bound, limit in zip(rows[str(row)], ceilings, strict=True))
    assert {row: list(map(str, bound)) for row, bound in rows.items()} == read(
        "inputs/r634-bounds-stdout")["interval_row_bounds"]
    return rows


def main():
    jets = read("jets/stdout")
    prior = read("inputs/r634-bounds-stdout")
    p39 = tuple(map(Q, jets["P39_low_to_high"]))
    y20 = tuple(map(Q, jets["phase"]["Y20_low_to_high"]))
    epsilon, eta_cap, eta_geom, r = (Q(1, 2**power) for power in (12, 19, 29, 16))
    depth = 38
    eta_star = Q(1, 2**30 * (depth+1)**2 * 124**(depth+1))
    assert eta_star < Q(prior["eta_star"]) < eta_geom <= min(eta_cap, r/4)
    assert len(p39) == 40 and p39[:2] == (0, 0) and p39[-1] > 0
    assert y20[:3] == (0, 0, 0) and sum(abs(c)*r**i for i,c in enumerate(y20)) < epsilon/2
    rows = check_interval(epsilon, eta_cap)
    assert 3*eta_cap < epsilon and epsilon/2+depth*eta_cap < epsilon
    assert 2*depth*eta_cap <= Q(1, 2) and 2+2*depth*eta_cap <= 3
    assert Q(3, 4)/(1-(depth-1)*eta_cap) <= Q(6, 7)
    assert 13**2 < 170*Q(999, 1000)**2
    assert Q(1, 16)+2*depth*r < Q(1, 8) and r <= Q(1, 128)
    assert 2*Q(111, 128)*Q(127, 128) > 1
    assert Q(18, 128)**2+Q(17, 128)**2 < Q(1, 8)
    assert Q(3, 2)*Q(17, 128)**2 < Q(1, 8)
    assert 2*Q(17, 128)**2 < Q(1, 8)
    assert (1+Q(1, 8))/(1-r) < 2
    assert Q(1, 128)/(1-2*Q(1, 128)**2) < Q(1, 125)
    assert 2*depth*r+Q(1, 125) < Q(1, 32)
    curvature_error = 33792*epsilon**2 + 12*128**2*(eta_geom/r)**2
    assert curvature_error == Q(prior["curvature_error_bound"]) < Q(1, 8)
    assert 384*(eta_geom/r)**2 < epsilon/8
    phase_floor = epsilon**2/64
    assert sum(abs(c)*eta_geom**i for i,c in enumerate(p39)) < phase_floor
    assert phase_floor < min(Q(1, 5), Q(1, 1000))
    assert Q(516*12288**2, 31**2*2**30) < Q(1, 4)

    first_gap = Q(jets["degree39_classes"][1]["gap"])
    depth38_transfer = 9*3**depth
    k39 = depth38_transfer + (6+768**2)*int(r**-40)
    slope_factor = 768*r**-21
    assert 4*slope_factor**2*(r/2)**2 == 768**2*r**-40
    # An inclusive fixed cutoff adds one to C39 and invokes the R634 localization.
    n = p39[-1]+1
    old_error = Q(prior["localized_O_eta39_error_factor"])
    loc = min(eta_star, Q(prior["eta_loc"]), 1/n,
              Q(3, 2**76)/(2*(n+old_error)))
    square_bound = 8*(n+old_error)
    a = 1 + isqrt(square_bound.numerator // square_bound.denominator) + abs(y20[-1])
    assert (a-abs(y20[-1]))**2 > square_bound
    phase_segment = a + sum(abs(c)*r**(i-3) for i,c in enumerate(y20[3:], 3))
    segment_curvature = 12*128**2*r**-2 + 33792*phase_segment**2
    error = depth38_transfer+6*r**-40+slope_factor*a+segment_curvature*a**2/2
    print(json.dumps(dict(
        eta_star=eta_star, K39=k39,
        lower_bound_constants=["1/(2^30*39^2*124^39)", "9*3^38+(6+768^2)*2^640"],
        depth=depth, phase_box_radius=epsilon, geometry_eta_radius=eta_geom, complex_eta_radius=r,
        interval_row_bounds=rows, curvature_error_bound=curvature_error, phase_floor=phase_floor,
        matched_loss_slope_factor=slope_factor, transfer_error_factor=depth38_transfer,
        cutoff_coefficient=n, eta_loc=loc, phase_factor=a, localized_O_eta40_error_factor=error,
        first_positive_C39_gap=first_gap,
    ), default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
