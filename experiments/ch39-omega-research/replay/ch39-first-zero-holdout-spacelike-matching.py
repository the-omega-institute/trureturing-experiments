#!/usr/bin/env python3
"""Arb certificate for fixed first-zero same-flat spacelike matching."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SCORE = "ch39-first-zero-winding-holdout-score"
MATCH = "ch39-spacelike-rank-five-relative-crossing"
SOURCES = {
    SCORE + ".py": "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7",
    SCORE + ".md": "4748d11674bd01f3ed02daf31761eb534bdc3ba7b9848a09f8d1838bd90f3909",
    MATCH + ".py": "878d472c08b42bea2c32cc6ec720eece437fae840476d5c2c877da351206c72a",
    MATCH + ".md": "72166e737a843a731a110443849da4ace63302c9750a3e90c0920013fcbc5611",
}
Q0 = 1000
WINDOW = (49 * 10**12, 51 * 10**12)
SCALE_FLOOR = 8 * 10**15
FIT = (838 * 10**13, 842 * 10**13)
HEIGHT_DIGEST = "2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e"
F = Fraction
D23 = (0, 1, -1)
LINE_COPIES = (1, 2)


def phases(score, x, y, eta):
    """Return the charged centered ground masses and the untwisted reference masses."""
    centered, square = score["centered"], score["short_square"]
    d = x - y
    flat_parts = ((x, y), (3*d + eta, -3*d + eta))
    active = [
        tuple(square(centered(eps*a + q*d), centered(eps*b - q*d))
              for name, _, _, q, eps in score["FIELDS"] if name != "N")
        for a, b in flat_parts
    ]
    reference = [square(centered(a), centered(b)) for a, b in flat_parts]
    p, r = centered(x), centered(y + arb(1)/2)
    reference.append(2*(p-r/2)**2 + r**2/6)
    return active, reference


def kernel_upper(mass, q):
    """Upper-bound a subtracted Dirac layer by dropping a nonnegative series tail."""
    scale = 4*mass**2
    z = q**2/(scale + q**2)
    z0 = Q0**2/(scale + Q0**2)
    leading = ((scale + q**2)/(scale + Q0**2)).log()
    order = 24
    total, power, power0 = arb(0), z, z0
    for k in range(1, order + 1):
        total += 3*(power - power0)/(k*(2*k + 1)*(2*k + 3))
        power *= z
        power0 *= z0
    return leading - total


def absolute_bound(pi, short_poisson, poisson_integral, heat_integral, reference_gaps, color_gaps,
                   t_star, dt, q_lower, q_upper, initial):
    h, hv = arb(3).sqrt()/pi, arb(15).sqrt()/pi
    cu, cv = pi*(arb(3)/5).sqrt(), pi*arb(3).sqrt()
    long_poisson = poisson_integral(cv, 3*pi**2/8, hv)
    short_reference = sum(
        copies*(short_poisson + cu*h/6 + heat_integral(arb(1), gap, h))
        for copies, gap in zip(LINE_COPIES, reference_gaps[:2], strict=True)
    )
    long_reference = (long_poisson + cv*hv/6
                      + heat_integral(arb(1)/8, reference_gaps[2], hv))
    a, b = h/2, hv/2
    full_rank = (arb(3)/2*(1 + b/(3*a) + a/(3*b) + a*b/9)
                 + 3*((-h).exp()/h + (-hv).exp()/hv)/((1-(-h).exp())*(1-(-hv).exp())))
    integral = short_reference + long_reference + full_rank
    delta_max = (q_upper/FIT[0])**2
    leading_heat = 10*pi**2/arb(5).sqrt()
    common_error = 2/(3*pi)*(integral*delta_max/5 + leading_heat*delta_max**3/128)
    # Each original short line has total color trace 2, and L has zero color trace.
    color_integral = sum(
        copies*(2*short_poisson + heat_integral(arb(1), gap, h))
        for copies, gap in zip(LINE_COPIES, color_gaps, strict=True)
    )
    color_error = 2/(3*pi)*color_integral*delta_max/5
    center = initial[2] + 7*t_star/(2*pi)
    error = 7*dt/(2*pi) + color_error + common_error
    a_lo, a_hi = center - error, center + error
    delta_lo = (q_lower**2 - Q0**2)/FIT[1]**2
    delta_hi = (q_upper**2 - Q0**2)/FIT[0]**2
    return a_lo, a_hi, -a_hi/delta_lo, -a_lo/delta_hi, common_error


def holdouts(rows, scale_lower, weights, initial_d23, b23, unit_tail, pi, ball):
    """One-sided D23 certificate over the whole energy window and scale ray."""
    q = arb(WINDOW[1])
    weight_norm = ball(sum(map(abs, weights)))
    tail = unit_tail*sum(LINE_COPIES)*weight_norm*(q/scale_lower)**2/(15*pi)
    baseline = initial_d23 - b23*(q/Q0).log()/(2*pi)
    results = []
    for n, active in enumerate(rows, 2):
        positive_sum = sum(
            copies*ball(weight)*kernel_upper(scale_lower*mass2.sqrt(), q)
            for line, copies in zip(active, LINE_COPIES, strict=True)
            for mass2, weight in zip(line, weights, strict=True) if weight > 0
        )
        results.append((n, baseline - positive_sum/(3*pi) - tail))
    return results, tail


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    score = run_path(str(HERE/(SCORE + ".py")))
    matching = run_path(str(HERE/(MATCH + ".py")))
    matching["verify_sources"](score["SOURCE_HASHES"])
    matching["verify_sources"](matching["SOURCE_HASHES"])
    poisson_integral = matching["poisson_integral"]
    heat_integral = matching["large_time_integral"]
    ball, dot = matching["ball"], matching["dot"]
    helper = run_path(str(HERE/score["ZERO_HELPER"]))
    pi = arb.pi()
    boxes = score["zero_boxes"](helper, pi)
    assert score["WINDING"] == (905759, -726773)
    assert (score["MU_LO"], score["MU_HI"]) == WINDOW

    field_traces = tuple(
        tuple(F(3, 4)*b for b in score["coefficient"](color, weak, q))
        for name, color, weak, q, _ in score["FIELDS"] if name != "N"
    )
    assert field_traces == matching["T"]
    assert tuple(map(sum, zip(*field_traces))) == (2, 2, 2)
    b = score["B"]
    b12, b23 = b[0]-b[1], b[1]-b[2]
    j_direction = (b23, -b12-b23, b12)
    f_direction = tuple(d + F(5, 44)*j for d, j in zip(D23, j_direction, strict=True))
    projections = [tuple(dot(direction, t) for t in field_traces)
                   for direction in (j_direction, f_direction, D23)]
    j_weights, f_weights, d23_weights = projections
    weight_norms = [sum(map(abs, weights)) for weights in projections]
    assert all(sum(weights) == 0 for weights in projections)
    assert weight_norms == [F(134, 5), F(23, 22), F(2)]
    assert j_weights[3] == F(-22, 5) and f_weights[3] == 0
    assert dot(j_direction, b) == 0 and dot(f_direction, b) == b23

    heights, spectrum = [], []
    for height, record in boxes:
        heights.append(" ".join(map(str, record["height_ticks"])))
        x, y = helper["raw_clocks"](height, pi)
        eta = score["centered"](score["WINDING"][0]*x + score["WINDING"][1]*y)
        active, reference = phases(score, x, y, eta)
        assert all(value > 0 for line in active for value in line)
        assert all(value > 0 for value in reference)
        spectrum.append(active)
        if record["n"] == 1:
            first_eta, first_reference = eta, reference
    height_hash = sha256(("\n".join(heights) + "\n").encode("ascii")).hexdigest()
    assert height_hash == HEIGHT_DIGEST

    first = spectrum[0]
    ratio = (arb(10)/3).sqrt()*abs(first_eta)
    assert first[1][3].overlaps(ratio**2)
    assert all(value > ball("0.03") for line_no, line in enumerate(first)
               for r, value in enumerate(line) if (line_no, r) != (1, 3))
    reference_gaps = tuple(map(ball, ("0.008", "0.25", "0.0625")))
    assert all(mass2 > gap for mass2, gap in zip(first_reference, reference_gaps, strict=True))
    color_gaps = (reference_gaps[0], ball("0.03"))

    h = arb(3).sqrt()/pi
    short_poisson = poisson_integral(pi*(arb(3)/5).sqrt(), 3*pi**2/5, h)
    momentum_magnetic_tail = heat_integral(arb(1), arb(1), h) - (-arb(1)).exp()
    unit_tail = short_poisson + 1 + momentum_magnetic_tail/2
    assert unit_tail < ball("16.627646")
    face_tail = unit_tail*sum(LINE_COPIES)*(arb(WINDOW[1])/SCALE_FLOOR)**2/(15*pi)

    initial = tuple(4*pi/ball(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    j0, f0, d230 = (dot(tuple(map(ball, direction)), initial)
                    for direction in (j_direction, f_direction, D23))
    b23 = ball(b23)
    t_star = 2*pi*f0/b23
    q_star = Q0*t_star.exp()
    sharp_scale = q_star*(15*pi*j0/88).exp()/ratio
    assert arb("1.9361e16") < sharp_scale < arb("1.9362e16")

    # At every scale above SCALE_FLOOR the heavy centers and the full remainder
    # give a uniform bound. F then confines every possible root to this strip.
    q_max = arb(WINDOW[1])
    heavy_error = []
    for weights, norm in zip(projections[:2], weight_norms[:2], strict=True):
        centers = sum(
            copies*ball(abs(weight))*q_max**2/(5*SCALE_FLOOR**2*mass2)
            for line_no, (line, copies) in enumerate(zip(first, LINE_COPIES, strict=True))
            for r, (mass2, weight) in enumerate(zip(line, weights, strict=True))
            if (line_no, r) != (1, 3)
        )/(3*pi)
        heavy_error.append(centers + ball(norm)*face_tail)
    j_error, f_error = heavy_error
    dt = 2*pi*f_error/b23
    assert j_error < ball("0.002029") and f_error < ball("0.00007133")
    assert dt < ball("0.000116917")
    face_width = ball("0.0002")
    assert dt < face_width
    q_face_low = Q0*(t_star-face_width).exp()
    q_face_high = Q0*(t_star+face_width).exp()
    assert WINDOW[0] < q_face_low < q_face_high < WINDOW[1]
    q_root_low, q_root_high = (Q0*(t_star+sign*dt).exp() for sign in (-1, 1))
    j_unit = -2*ball(j_weights[3])/(3*pi)
    # Direct light-mass formula from the matching certificate retains the Q0 subtraction.
    j_left = j0 + j_unit*matching["exposure_interval"](FIT[0]*ratio, q_face_low)[0] - j_error
    j_right = j0 + j_unit*matching["exposure_interval"](FIT[1]*ratio, q_face_high)[1] + j_error
    f_margin = b23*face_width/(2*pi) - f_error
    assert j_left > ball("0.00223") and j_right < ball("-0.001825")
    assert f_margin > ball("0.00005068")
    assert ball("5.0012015e13") < q_root_low and q_root_high < ball("5.0023712e13")
    sharp_j_upper = j0 + j_unit*matching["exposure_interval"](
        sharp_scale*ratio, q_max,
    )[1] + j_error
    assert sharp_j_upper < ball("-1.5")

    a_lo, a_hi, critical_lo, critical_hi, common_error = absolute_bound(
        pi, short_poisson, poisson_integral, heat_integral, reference_gaps, color_gaps, t_star, dt,
        q_root_low, q_root_high, initial,
    )
    assert ball("38.66408") < a_lo < a_hi < ball("38.66828")
    assert ball("-1.097e6") < critical_lo < critical_hi < ball("-1.085e6")
    print(json.dumps({
        "type": "calibration", "zeros_certified": len(boxes),
        "height_tick_rows_sha256": height_hash,
        "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
        "eta_first": str(first_eta), "scale_GeV": FIT, "sharp_scale_GeV": str(sharp_scale),
        "first_mass_GeV_enclosure": [str(FIT[0]*ratio), str(FIT[1]*ratio)],
        "root_GeV_enclosure": [str(q_root_low), str(q_root_high)],
        "J_lower_face": str(j_left), "J_upper_face": str(j_right), "F_face_margin": str(f_margin),
        "first_J_upper_at_sharp_scale": str(sharp_j_upper),
        "heavy_error_J_F": [str(error) for error in heavy_error],
        "per_weight_integrated_tail": str(unit_tail),
        "inverse_coupling_enclosure": [str(a_lo), str(a_hi)],
        "absolute_common_error": str(common_error),
        "critical_local_coefficient_enclosure": [str(critical_lo), str(critical_hi)],
    }, sort_keys=True))

    # Every possible calibration in the tested large-scale domain lies in FIT.
    # The final ray is an additional stronger-scope check for the spread alone.
    for label, lower, spread_bound in (
        ("spacelike-fit", arb(FIT[0]), "4.28790"),
        ("sharp-scale-with-spacelike-kernel", sharp_scale.lower(), "4.44259"),
        ("scale-ray", arb(SCALE_FLOOR), "4.27858"),
    ):
        rows, tail = holdouts(spectrum[1:], lower, d23_weights, d230, b23, unit_tail, pi, ball)
        assert len(rows) == score["N"]-1
        assert all(value > ball(spread_bound) for _, value in rows)
        index, minimum = min(rows, key=lambda row: row[1].lower())
        assert index == 160 and all(value > minimum for n, value in rows if n != index)
        print(json.dumps({
            "type": "holdout", "label": label, "scale_lower_GeV": str(lower),
            "window_GeV": WINDOW, "checked": len(rows), "excluded": len(rows),
            "minimum_bound_row": index, "minimum_bound": str(minimum),
            "full_tail_D23": str(tail),
            "D23_lower_ticks_1e12": [helper["outward"](value, 10**12)[0] for _, value in rows],
        }, sort_keys=True))


if __name__ == "__main__":
    main()
