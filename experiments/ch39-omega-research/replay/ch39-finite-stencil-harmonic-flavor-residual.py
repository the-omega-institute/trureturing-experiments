#!/usr/bin/env python3
"""Rational bounds and on-demand coefficients for the 36-band torus stencil."""

import argparse
import json
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, factorial, isqrt

CENTERS = (Q(0), Q(1, 3), Q(2, 3))
METRIC_LENGTHS = (1, 1, 1, 3)
ORDER = 12
JET_STEP = Q(1, 16384)
FACTOR_JET = Q(9, 8)
FIRST = 1884
SECOND = FIRST**2
HIGH_DERIVATIVE = 6 * 18**2 * factorial(ORDER) * 128**ORDER
EXAMPLE_CUTOFF = 65536


def atan_interval(x, terms):
    partial = sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(terms))
    adjacent = partial + (-1)**terms * x**(2*terms + 1) / (2*terms + 1)
    return min(partial, adjacent), max(partial, adjacent)


@lru_cache(maxsize=4)
def pi_interval(terms):
    a, b = atan_interval(Q(1, 5), terms)
    c, d = atan_interval(Q(1, 239), terms)
    return 16*a - 4*d, 16*b - 4*c


def exp_upper(x):
    partial = sum(x**j / factorial(j) for j in range(13))
    return partial + x**13 / factorial(13) / (1 - x / 14)


def check_constants():
    pi_low, pi_high = pi_interval(8)
    assert 3 < pi_low < pi_high < Q(22, 7)
    assert exp_upper(Q(3, 2)) < Q(9, 2)
    assert exp_upper(Q(11, 4)) < 16
    assert 16 * Q(32, 29) < 18

    angle_first = Q(11, 7) * 6 * 16
    angle_second = Q(11, 7) * 6**2 * 2 * 16**2
    assert angle_first < 151 and angle_second < 29000
    assert 151**2 + 29000 < 52000
    assert 52000 + 2 * 151 * 6 + 36 < 54000
    assert 6 * (2 * 157) == FIRST
    assert 6 * (2 * 54000 + 2 * 157**2) < 944000 < SECOND
    factor_jet = 1 + (FIRST + 126) * JET_STEP + (
        Q(944000 + 2646, 2) + FIRST * 21
    ) * JET_STEP**2
    assert factor_jet < FACTOR_JET
    assert 2 + Q(8, 3) * (FACTOR_JET**2 - 1) < 3

    cycles = (1, 0, 0, 0, 0, 3)
    orthonormal_12 = Q(cycles[0], METRIC_LENGTHS[0] * METRIC_LENGTHS[1])
    orthonormal_34 = Q(cycles[5], METRIC_LENGTHS[2] * METRIC_LENGTHS[3])
    assert orthonormal_12 == orthonormal_34 == 1
    pfaffian = cycles[0]*cycles[5] - cycles[1]*cycles[4] + cycles[2]*cycles[3]
    assert 2 * pfaffian == 6
    return cycles


def factor_tail(cutoff, order):
    return sum(
        Q(2 * HIGH_DERIVATIVE * 21**q,
          6**(ORDER-p) * (ORDER-1-p) * cutoff**(ORDER-1-p))
        * JET_STEP**(p+q) / (factorial(p) * factorial(q))
        for p in range(order + 1) for q in range(order - p + 1)
    )


def residual_bounds(cutoff):
    tails = [factor_tail(cutoff, order) for order in range(3)]
    exact_norms = (1, FACTOR_JET, FACTOR_JET)
    h0, h1, h2 = (
        2 * error * (2 * exact + error) for error, exact in zip(tails, exact_norms)
    )
    if h2 > Q(1, 6):
        raise ValueError("C² contour bound requires a larger position cutoff")
    d0 = 9 * h0
    d1 = 9 * h1 / JET_STEP
    d2 = 18 * h2 / JET_STEP**2
    first_approximate = FIRST + d1
    curvature = 4 * d0 * FIRST**2 + 2 * d1 * (FIRST + first_approximate)
    derivative = 8 * d0 * FIRST * SECOND + 4 * (
        d2 * first_approximate + SECOND * d1
    )
    return {
        "H_jet0": h0,
        "H_jet1": h1,
        "H_jet2": h2,
        "gap_distance_from_2": 2*h0,
        "curvature_component": curvature,
        "curvature_form_norm": 3*curvature,
        "curvature_derivative_component": derivative,
        "stress_operator_norm": 70*curvature + 13*curvature**2,
        "d_star_F_form_norm": 6*derivative,
    }


def chart_lift(x, chart):
    center = CENTERS[chart]
    shift = (x - center + Q(1, 2)) // 1
    lift = x - shift
    return shift, lift, abs(lift - center)


@lru_cache(maxsize=4)
def finite_step_data(depth):
    widths = (Q(1, 16),) * 12 + tuple(Q(1, 2**(j+2)) for j in range(1, depth + 1))
    knots = {Q(0): 1}
    denominator = factorial(len(widths))
    for width in widths:
        denominator *= width
        shifted = knots.copy()
        for knot, sign in knots.items():
            shifted[knot + width] = shifted.get(knot + width, 0) - sign
        knots = {knot: sign for knot, sign in shifted.items() if sign}
    scale = 2**max(4, depth+2)
    ticks = tuple((int(knot * scale), sign) for knot, sign in sorted(knots.items()))
    return len(widths), denominator, scale, ticks


def finite_step(t, depth):
    tail = Q(1, 2**(depth+2))
    if t <= 0:
        return Q(0)
    if t >= 1 - tail:
        return Q(1)
    order, denominator, scale, knots = finite_step_data(depth)
    scaled = t * scale
    numerator, divisor = scaled.numerator, scaled.denominator
    value = sum(sign * (numerator - tick*divisor)**order
                for tick, sign in knots if tick*divisor < numerator)
    return Q(value, (scale * divisor)**order) / denominator


def clamp(value, lower=Q(-1), upper=Q(1)):
    return min(upper, max(lower, value))


def circle_components(turn_in_pi_units, bits):
    """Enclose each component of exp(i*pi*turn) within 2**(-bits)."""
    turn = (turn_in_pi_units + 1) % 2 - 1
    scale = 2**(bits+5)
    turn = Q(round(turn * scale), scale)
    pi_low, pi_high = pi_interval(bits + 4)
    assert pi_high - pi_low < Q(1, 2**(bits+2))
    pi_center = Q(round((pi_low + pi_high) * scale / 2), scale)
    argument = pi_center * turn
    cos_term, sin_term = Q(1), argument
    cosine, sine = cos_term, sin_term
    j = 0
    while True:
        j += 1
        cos_term *= -argument**2 / ((2*j - 1) * (2*j))
        sin_term *= -argument**2 / ((2*j) * (2*j + 1))
        if max(abs(cos_term), abs(sin_term)) <= Q(1, 2**(bits+2)) and j >= 3:
            return clamp(cosine), clamp(sine)
        cosine += cos_term
        sine += sin_term


def amplitude(x, chart, sign, depth, bits):
    shift, lift, distance = chart_lift(x, chart)
    if distance >= Q(1, 4):
        return shift + sign, Q(0)
    weight = (1 + sign * lift) / 2
    root = Q(isqrt((weight.numerator << (2*bits)) // weight.denominator), 2**bits)
    if distance <= Q(1, 12):
        return shift + sign, root
    step = finite_step(6 * (distance - Q(1, 12)), depth)
    taper, _ = circle_components(step / 2, bits)
    return shift + sign, root * clamp(taper, Q(0))


def factor_coefficient(m, n, ell, row, column, panels, depth, bits):
    """One matrix entry with a common error radius for real and imaginary parts."""
    if abs(ell) > 3*m:
        return Q(0), Q(0), Q(0)
    row_chart, row_side = divmod(row, 2)
    col_chart, col_side = divmod(column, 2)
    row_sign = 2*row_side - 1
    col_sign = 2*col_side - 1
    if row == column:
        if ell:
            return Q(0), Q(0), Q(0)
        if not n:
            return (1 + row_sign * CENTERS[row_chart]) / 6, Q(0), Q(0)

    real, imaginary = Q(0), Q(0)
    for k in range(panels):
        x = Q(2*k+1, 2*panels)
        a, u = amplitude(x, row_chart, row_sign, depth, bits)
        b, v = amplitude(x, col_chart, col_sign, depth, bits)
        if u and v and ell == -m*(a-b):
            cosine, sine = circle_components(-2*n*x, bits)
            real += u*v*cosine
            imaginary += u*v*sine
    midpoint_error = Q(158000 + 4396*abs(n) + 49*n*n, 24*panels**2)
    radius = midpoint_error + Q(16, 2**depth) + Q(5, 2**bits)
    return real / panels, imaginary / panels, radius


def strict_upper_decimal(value):
    """Print a three-significant-digit strict rational upper bound."""
    unit = Q(1)
    exponent = 0
    while value < 100 * unit:
        unit /= 10
        exponent -= 1
    while value >= 1000 * unit:
        unit *= 10
        exponent += 1
    return f"{value // unit + 1}e{exponent}"


def cover_and_connection_check():
    cases = 0
    for k in range(-36, 73):
        x = Q(k, 36)
        active = 0
        for chart in range(3):
            shift, lift, distance = chart_lift(x, chart)
            if distance >= Q(1, 4):
                continue
            active += 1
            minus, plus = (1-lift)/2, (1+lift)/2
            assert minus >= Q(1, 24) and plus >= Q(1, 24)
            assert minus + plus == 1
            assert (shift - 1)*minus + (shift + 1)*plus == x
            shifted = chart_lift(x+1, chart)
            assert shifted == (shift+1, lift, distance)
            cases += 1
        assert 1 <= active <= 2
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=EXAMPLE_CUTOFF)
    parser.add_argument("--factor-coefficient", nargs=5, type=int,
                        metavar=("M", "N", "ELL", "ROW", "COLUMN"))
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--bits", type=int, default=12)
    args = parser.parse_args()

    periods = check_constants()
    if args.factor_coefficient is not None:
        m, n, ell, row, column = args.factor_coefficient
        if (m not in (1, 3) or not 0 <= row < 6 or not 0 <= column < 6
                or min(args.panels, args.bits) < 1 or args.depth < 0):
            parser.error("require m=1 or 3, row/column in 0..5, positive panels/bits, depth >= 0")
        real, imaginary, radius = factor_coefficient(
            m, n, ell, row, column, args.panels, args.depth, args.bits
        )
        # Round the reported center and include that rounding in the radius.
        center = [real, imaginary]
        if radius:
            scale = 2**args.bits
            center = [Q(round(value * scale), scale) for value in (real, imaginary)]
            radius += max(abs(a-b) for a, b in zip(center, (real, imaginary)))
            radius = Q(ceil(radius * scale), scale)
        print(json.dumps({
            "factor_coefficient": args.factor_coefficient,
            "center_real_imag": list(map(str, center)),
            "coordinate_radius": str(radius),
        }, sort_keys=True))
        return
    if args.cutoff < 1:
        parser.error("cutoff must be positive")
    try:
        bounds = residual_bounds(args.cutoff)
    except ValueError as error:
        parser.error(str(error))
    if args.cutoff == EXAMPLE_CUTOFF:
        assert bounds["gap_distance_from_2"] < Q(1, 10**24)
        assert bounds["curvature_form_norm"] < Q(7, 10**15)
        assert bounds["stress_operator_norm"] < Q(2, 10**13)
        assert bounds["d_star_F_form_norm"] < Q(6, 10**9)

    f0 = factor_coefficient(1, 0, 0, 0, 0, 1, 0, 1)
    f1 = factor_coefficient(3, 0, 0, 0, 0, 1, 0, 1)
    assert f0 == f1 == (Q(1, 6), Q(0), Q(0))
    print(json.dumps({
        "band_dimension": 36,
        "chern_periods_12_13_14_23_24_34": periods,
        "chern_square": 6,
        "cover_barycentric_sample_checks": cover_and_connection_check(),
        "dF": "0 (closed Berry two-form)",
        "exact_onsite_diagonal_example": str(1 - 2*f0[0]*f1[0]),
        "metric_lengths": METRIC_LENGTHS,
        "range_coordinate_bounds": (args.cutoff, 3, args.cutoff, 9),
        "strict_upper_bounds": {name: strict_upper_decimal(value) for name, value in bounds.items()},
    }, sort_keys=True))


if __name__ == "__main__":
    main()
