"""Replay the SM light two-loop projection for the fixed cubic bridge."""

import json
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


# SMDR order (g', g, g3), with no Yukawas in the gauge matrix.
HYPERCHARGE = (Fraction(3, 5), Fraction(1), Fraction(1))
B_SMDR = (
    ("199/18", "9/2", "44/3"),
    ("3/2", "35/6", "12"),
    ("11/6", "9/2", "-26"),
)
D_SMDR = (
    ("17/6", "5/6", "5/2"),
    ("3/2", "3/2", "1/2"),
    ("2", "2", "0"),
)
GAUGE_INPUTS = tuple(map(Fraction, ("0.467453", "0.63811", "1.0583")))
YUKAWA_INPUTS = ("0.8616", "0.01401", "0.010101")
MATCHING_SCALES = (759000000000000, 763000000000000)
# The six actual-zero benchmarks from the pinned cubic replay.
ZERO_MATCHING_SCALES = (760578745020976, 760578745020977)
L = (115, -333, 218)
NORMALIZATION = 201
CUBIC_SOURCE_SHA256 = {
    "ch39-locking-coupling-match.py": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "ch39-locking-scalar-spectrum.py": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "ch39-shell-zero-mass-hierarchy.py": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "ch39-weighted-arc-zero-phase.py": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
}


def real(value):
    exact = Fraction(value)
    return arb(exact.numerator) / exact.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def coefficients():
    beta = tuple(Fraction(entry) * HYPERCHARGE[i]
                 for i, entry in enumerate(("41/6", "-19/6", "-7")))
    gauge = [
        tuple(HYPERCHARGE[i] * Fraction(entry) * HYPERCHARGE[j]
              for j, entry in enumerate(row))
        for i, row in enumerate(B_SMDR)
    ]
    yukawa = [
        tuple(HYPERCHARGE[i] * Fraction(entry) for entry in row)
        for i, row in enumerate(D_SMDR)
    ]
    gauge_projected = tuple(dot(L, column) for column in zip(*gauge))
    yukawa_projected = tuple(dot(L, column) for column in zip(*yukawa))

    assert beta == (Fraction(41, 10), Fraction(-19, 6), -7)
    assert sum(L) == dot(L, beta) == 0
    assert dot(L, (Fraction(4, 5), 0, Fraction(1, 2))) == NORMALIZATION
    assert dot(L, (Fraction(1, 10), Fraction(3, 2), 1)) == -270
    assert dot(L, (Fraction(3, 5), 0, 0)) == 69
    assert dot(L, (0, 2, 3)) == -12
    assert gauge_projected == (Fraction(1989, 5), -651, -8652)
    assert yukawa_projected == (132, -6, 6)
    return beta, gauge_projected, yukawa_projected


def verify():
    ctx.prec = 160
    pi = arb.pi()
    one_loop = 8 * pi**2
    projection_unit = NORMALIZATION * 32 * pi**3
    beta, gauge_projected, yukawa_projected = coefficients()
    gauge_coefficients = tuple(map(real, gauge_projected))
    yukawa_coefficients = tuple(map(real, yukawa_projected))
    gauge_initial = [real(1 / g**2) for g in GAUGE_INPUTS]
    beta_slopes = [real(b) / one_loop for b in beta]
    matching_times = [(arb(scale) / 1000).log() for scale in MATCHING_SCALES]

    def gauge_squared(time):
        return [1 / (initial - slope * time)
                for initial, slope in zip(gauge_initial, beta_slopes)]

    def gauge_change(time):
        integrals = [
            -(1 - slope * time / initial).log() / slope
            for initial, slope in zip(gauge_initial, beta_slopes)
        ]
        return -dot(gauge_coefficients, integrals) / projection_unit

    # Over 0 <= t <= 28, use pi > 3 and exact rational input comparisons.
    # g1^2 < 1/2 and g3^2 > 1/4 suffice to sign the derivative.
    assert pi > 3 and matching_times[-1] < 28 and matching_times[0] > 0
    assert 1 / GAUGE_INPUTS[0]**2 - beta[0] * Fraction(28, 72) > 2
    assert 1 / GAUGE_INPUTS[2]**2 - beta[2] * Fraction(28, 72) < 4
    assert -gauge_projected[0] / 2 - gauge_projected[2] / 4 > 0
    assert gauge_change(arb(0)) == 0
    gauge_lower, gauge_upper = (gauge_change(t) for t in matching_times)
    assert real("0.6581468") < gauge_lower < real("0.6581469")
    assert real("0.6582170") < gauge_upper < real("0.6582171")
    assert real("4.13525") < 2 * pi * gauge_lower
    assert 2 * pi * gauge_upper < real("4.13570")
    zero_gauge = [gauge_change((arb(scale) / 1000).log()) for scale in ZERO_MATCHING_SCALES]
    assert real("0.65817459") < zero_gauge[0] < zero_gauge[1] < real("0.65817460")

    # Optional third-family-only light SM Yukawa term. Propagate enclosures
    # for log(y_f^2) and integrate the signed projection on each time slice.
    yukawa_linear = ((9, 3, 2), (3, 9, 2), (6, 6, 5))
    yukawa_gauge = [
        tuple(map(real, row))
        for row in (("17/20", "9/4", 8), ("1/4", "9/4", 8), ("9/4", "9/4", 0))
    ]
    steps = 4096
    step = matching_times[-1] / steps
    pad = real("0.001")
    signed_integral = arb(0)
    state = [2 * real(y).log() for y in YUKAWA_INPUTS]
    for index in range(steps):
        time_box = (index * step).union((index + 1) * step)
        tube = [value + arb(0, pad) for value in state]
        squared = [value.exp() for value in tube]
        gauges = gauge_squared(time_box)
        slopes = [
            (dot(row, squared) / 2 - dot(gauge_row, gauges)) / one_loop
            for row, gauge_row in zip(yukawa_linear, yukawa_gauge)
        ]
        increments = [step * velocity for velocity in slopes]
        assert all(abs(increment) < pad for increment in increments)
        state = [value + increment for value, increment in zip(state, increments)]
        integrand = dot(yukawa_coefficients, squared)
        assert 0 < integrand < 100
        signed_integral += step * integrand

    # The Yukawa projection increases with scale. Bound the short interval
    # from the lower matching endpoint using the uniform projected integrand.
    tail = 100 * (matching_times[-1] - matching_times[0])
    yukawa_upper = signed_integral.upper() / projection_unit
    yukawa_lower = (signed_integral.lower() - tail) / projection_unit

    assert real("0.00689") < yukawa_lower < yukawa_upper < real("0.00692")
    assert real("4.2779") - gauge_upper > real("3.61968")
    assert real("4.2779") - gauge_upper - yukawa_upper > real("3.61276")
    return gauge_lower, gauge_upper, zero_gauge, yukawa_lower, yukawa_upper, pi


def verify_cubic_scales(root):
    from flint import acb
    from sympy import fraction

    for filename, expected in CUBIC_SOURCE_SHA256.items():
        assert sha256((root / filename).read_bytes()).hexdigest() == expected, filename

    ctx.prec = 180
    cubic = run_path(str(root / "ch39-weighted-arc-zero-phase.py"))
    model = run_path(str(root / "ch39-shell-zero-mass-hierarchy.py"))
    number, _, fit = model["parameters"]()
    numerator, denominator = fraction(cubic["response"](3))
    evaluate = cubic["evaluated"]
    scales = {}
    for index in range(11485, 11491):
        zero = acb.zeta_zero(index)
        assert zero.real == number("1/2")
        phase = 1 - 1 / (2 * (zero.imag**2 + number("1/4")))
        _, scale, _, _, _ = fit(evaluate(numerator, phase) / evaluate(denominator, phase), number(1))
        assert ZERO_MATCHING_SCALES[0] < scale < ZERO_MATCHING_SCALES[1]
        scales[index] = scale.str(21)
    return scales


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cubic-sources", type=Path, help="Directory with the four pinned cubic source files.")
    args = parser.parse_args()
    gauge_lower, gauge_upper, zero_gauge, yukawa_lower, yukawa_upper, pi = verify()
    result = {
        "pure_gauge_at_lower_matching_edge": gauge_lower.str(18),
        "pure_gauge_at_upper_matching_edge": gauge_upper.str(18),
        "pure_gauge_2pi_times_lower_edge": (2 * pi * gauge_lower).str(18),
        "pure_gauge_2pi_times_upper_edge": (2 * pi * gauge_upper).str(18),
        "pure_gauge_at_six_actual_zero_matches": zero_gauge[0].union(zero_gauge[1]).str(18),
        "third_family_yukawa_matching_lower_bound": yukawa_lower.str(14),
        "third_family_yukawa_matching_upper_bound": yukawa_upper.str(14),
    }
    if args.cubic_sources:
        result["cubic_zero_matching_scales_GeV"] = verify_cubic_scales(args.cubic_sources)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
