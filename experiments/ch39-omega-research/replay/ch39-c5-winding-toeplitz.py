#!/usr/bin/env python3
"""Replay the C5 winding inequality and the pointwise-positive relaxation."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
PRIOR = "ch39-c5-serre-curvature.py"
ROUTING = "ch39-flavor-pair-609.json"
SOURCES = {
    PRIOR: "438f805d1522e5a8289f3d78a96202aa64358ecabbefa0178cb19adcaea29f1b",
    ROUTING: "d6fc04da46dd05822917fc378a7bb9cda613b86f681d06b48b4fc3381981d884",
}
ORDINAL = 9246927185
FIELD_MOMENTS = (60, 1194, 960)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def as_arb(value):
    return arb(value.numerator) / value.denominator


def length(winding):
    """Return five times the squared winding length."""
    return 5 * sum(x*x for x in winding) - sum(winding)**2


def signed_edges(winding):
    differences = (a-b for a, b in zip(winding, winding[1:] + winding[:1], strict=True))
    return sum((-1)**(d % 2) * d*d for d in differences)


def witness():
    # q_* >= diameter**2/2, so q_* <= 2 implies the four coordinates lie in [-2, 2].
    points = [(*coords, 0) for coords in product(range(-2, 3), repeat=4)
              if length((*coords, 0)) <= 10]
    size = len(points)
    require(size == 51, "all windings through q_* = 2")
    counts = Counter(tuple(a-b for a, b in zip(u, v, strict=True))
                     for u in points for v in points if u != v)
    require(sum(counts.values()) == size*(size-1), "ordered difference counts")

    shell_coefficients = Counter()
    penalty_ratios = []
    for winding, count in sorted(counts.items()):
        signed = signed_edges(winding)
        shell_coefficients[length(winding)] += -count if signed < 0 else count
        if signed < 0:
            penalty_ratios.append(Fraction(5*count, -size*signed))
    ratio = max(penalty_ratios)
    require(ratio == Fraction(20, 17), "rational dual multiplier")
    print(f"Gram witness: {size} points, rank one, ratio {ratio}")
    print(f"signed shell counts: {sorted(shell_coefficients.items())}")
    return size, shell_coefficients, ratio


def weighted_gain(pi, size, shell_coefficients, ratio):
    # Inverse heat time s = 1/t. Each exponential decreases on a whole slab.
    weighted_integral = arb(0)
    rates = {shell: pi**2*shell/5 for shell in shell_coefficients}
    for j in range(20, 251):
        left, right = arb(j)/1000, arb(j+1)/1000
        box_upper = arb(1)
        for shell, count in shell_coefficients.items():
            endpoint = left if count > 0 else right
            box_upper += count*(-rates[shell]*endpoint).exp()/size
        if box_upper < 0:
            weighted_integral -= box_upper * (right**4-left**4)/4
    return 240*pi**2/arb(5).sqrt() * weighted_integral/as_arb(ratio)


def positive_relaxation_moment(pi):
    short = [(bits, length(bits)) for bits in product(range(2), repeat=5)
             if min(bits) == 0 and max(bits) == 1]
    require(Counter(q for _, q in short) == {4: 10, 6: 20}, "diameter-one counts")
    coefficients = Counter()
    for bits, shell in short:
        coefficient = signed_edges(bits)
        require(coefficient < 0, "diameter-one spin sign")
        coefficients[shell] -= coefficient
    require(coefficients == {4: 20, 6: 60}, "diameter-one spin moments")

    # The numerator and Z(s) both decrease. Bound each at the appropriate endpoint.
    integral = arb(0)
    rate_short, rate_long = 4*pi**2/5, 6*pi**2/5
    for j in range(12000):
        left, right = arb(j)/4000, arb(j+1)/4000
        z_left = 10*(-rate_short*left).exp() + 20*(-rate_long*left).exp()
        numerator_right = 4*(-rate_short*right).exp() + 12*(-rate_long*right).exp()
        integral += numerator_right/(1+z_left**2).sqrt() * (right**4-left**4)/4
    return pi**8*integral/6


def main():
    ctx.prec = 160
    ctx.threads = 1
    for source, digest in SOURCES.items():
        require(sha256((HERE/source).read_bytes()).hexdigest() == digest, source)

    pi = arb.pi()
    prior = run_path(str(HERE/PRIOR))
    prior["check_curvature"](pi, arb("5e-8"))
    old_lower = arb("6.45261875")
    s_lo, s_hi = arb("21.76656591669446"), arb("21.76656591669449")
    gain_lo = arb("2.9669047269784")
    drift = arb("2.46e-8")
    light, heavy, fermion = FIELD_MOMENTS
    k = 3/(2*arb(5).sqrt()*pi**6)
    scalar_lo = k*((light+heavy)*s_lo - heavy*arb("4.51e-11"))
    scalar_hi = k*(light+heavy)*s_hi
    orbit_lower = scalar_lo - k*fermion*(s_hi-gain_lo)
    require(orbit_lower > old_lower, "unrounded absolute-orbit lower bound")

    gain = weighted_gain(pi, *witness())
    require(gain > arb("0.72856846"), f"nontrivial Toeplitz gain: {gain}")
    print(f"Toeplitz gain certificate = {gain.str(14)}")
    require(old_lower + gain - drift > arb("7.18118"), "improved full short-line bound")
    print("F_A''(d), F_A'(d)/d > 7.18118 over the original short line")

    data = loads((HERE/ROUTING).read_bytes())
    row, = (row for row in data["rows"] if row["ordinal"] == ORDINAL)
    denominator = data["denominators"]["curvature"]
    required_lo, required_hi = (arb(tick)/denominator
                                for tick in row["609"]["required_stiffness_ticks"])
    chi_lo, chi_hi = (arb(tick)/denominator for tick in row["609"]["chi_A_necessary_ticks"])
    moment_lo = (scalar_lo-chi_hi)/(k*fermion)
    moment_hi = (scalar_hi-chi_lo)/(k*fermion)
    require(arb("10.08211269") < moment_lo < moment_hi < arb("10.08211271"),
            "necessary integrated fermion winding moment")
    signed_shortest = arb(625)/64
    threshold = arb("-0.107")
    fermion_cap = s_hi-gain_lo - signed_shortest*(1+threshold)
    conditional_stiffness = scalar_lo - k*fermion*fermion_cap - drift
    require(conditional_stiffness > arb("12.29419") > required_hi,
            "shortest signed winding exclusion threshold")
    print("alpha_short >= -0.107 implies average curvature > 12.29419")

    relaxation_moment = positive_relaxation_moment(pi)
    relaxation_upper = scalar_hi - k*fermion*relaxation_moment + drift
    require(relaxation_upper < arb("11.65") < required_lo, "positive Fourier relaxation")
    print(f"relaxation upper bound certificate = {relaxation_upper.str(14)}")
    print("pointwise-positive relaxation: average curvature < 11.65")


if __name__ == "__main__":
    main()
