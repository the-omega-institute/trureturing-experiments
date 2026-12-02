#!/usr/bin/env python3
"""Replay the signed fermion slope and the separate one-loop matching implication."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SHELLS = "ch39-uniform-collision-gauge-window-on-interior.py"
FIELDS = "ch39-instantonic-collision-twist-spectrum.py"
SOURCES = {
    SHELLS: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    FIELDS: "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
}
DIMENSIONS = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
CHARGES = (1, -4, 2, -3, 6)
SINE_UNITS = (0, 1, 1, 0, -1, -1)  # sin(pi*k/3) in units of sqrt(3)/2


def theta_upper(time, source, momentum):
    shell_sum = sum(count * (-time * energy).exp() for energy, count in momentum.items())
    return shell_sum + source["gaussian_cube_tail"](time)


def flat_force(diameter, coefficient, weights):
    # At d=1/6, the tower's sine has index k*(3+q) modulo six.
    residues = tuple(
        sum(weight * q * SINE_UNITS[k * (3 + q) % 6]
            for q, weight in zip(CHARGES, weights, strict=True))
        for k in range(6)
    )
    assert residues == tuple(12 * SINE_UNITS[k] if k % 2 == 0 else 0 for k in range(6))
    assert sum(weight * q**2 for q, weight in zip(CHARGES, weights, strict=True)) == 120

    shell_counts = Counter()
    signed_counts = Counter()
    for winding in product(range(-diameter, diameter + 1), repeat=4):
        width = max(0, *winding) - min(0, *winding)
        if 0 < width <= diameter:
            shell_counts[width] += 1
            k = winding[2] - winding[3]
            numerator = 5 * sum(x*x for x in winding) - sum(winding)**2
            assert 2 * numerator >= 5 * width**2
            if residues[k % 6]:
                assert abs(k) >= 2 and numerator >= 10
                signed_counts[numerator] += k * residues[k % 6]
    assert all(shell_counts[j] == 20*j**3 + 10*j for j in range(1, diameter + 1))
    weighted_sum = sum(arb(5)**4 * count / numerator**4
                       for numerator, count in sorted(signed_counts.items()))
    return -coefficient * 2 * arb.pi() * arb(3).sqrt() / 2 * weighted_sum


def check_force(source, momentum):
    certify = source["certify"]
    pi = arb.pi()
    coefficient = 3 / (arb(5).sqrt() * pi**8)
    multiplicities = tuple(color * weak for color, weak in DIMENSIONS)
    diameter = 12
    flat_center = flat_force(diameter, coefficient, multiplicities)
    certify("flat slope, diameter <= 12", flat_center, "-0.01206189128", "-0.01206189126")

    shell_tail = 16 * (arb(20)/(3*diameter**3) + arb(10)/(5*diameter**5))
    first_factor = coefficient * 2 * pi * 12
    coarse_tail = first_factor * shell_tail
    flat_tail = coarse_tail * arb(3).sqrt() / 2
    certify("flat slope tail with |sin| <= 1", coarse_tail, "0", "0.00065946")
    certify("flat slope tail with exact sine maximum", flat_tail, "0", "0.00057111")

    first_moment = 320 * arb(4).zeta() + 160 * arb(6).zeta()
    certify("first winding moment upper expression", first_moment, "0", "550")
    x = 4 * pi**2
    short_fraction = (-x).exp() * (1 + x + x**2/2 + x**3/6)
    certify("maximum short-time integral fraction", short_fraction, "0", "8e-14")
    short_error = 2 * first_factor * first_moment * short_fraction
    certify("short-time slope error", short_error, "0", "9e-13")

    max_s = arb("1e-12")
    theta_half = theta_upper(arb(1)/2, source, momentum)
    certify("Theta(1/2) upper expression", theta_half, "17", "18")
    epsilon = (20*max_s).exp() * theta_upper(arb(20), source, momentum) - 1
    certify("periodic frame epsilon upper expression", epsilon, "0", "2.1e-11")
    late_integral = arb("2.1e-11").sqrt() * 4*arb(2).sqrt()/3 + 2*max_s.sqrt()
    long_error = (12/(4*pi)) * (arb(32).sqrt()/pi) * 18 * late_integral
    certify("long-time slope error", long_error, "0", "0.00032935")

    second_moment = 320 * arb(3).zeta() + 160 * arb(5).zeta()
    certify("second winding moment upper expression", second_moment, "0", "640")
    curvature = coefficient * 4*pi**2 * 120 * arb(640)
    certify("global absolute second derivative bound", curvature, "0", "429")
    displacement = curvature * arb("1e-9")
    certify("slope variation over 1e-9 turn", displacement, "0", "5e-7")

    center_upper = flat_center + flat_tail + short_error + long_error
    certify("upper expression for F'(1/6)", center_upper, "-0.011162", "-0.01116")
    certify("upper expression throughout the 1/6 band",
            center_upper + displacement, "-0.011162", "-0.01116")
    print("Slope < -0.01116 on the closed 1/6 band and > 0.01116 on the reflected 5/6 band.")


def check_matching(source, winding, momentum, fields):
    ball = source["ball"]
    certify = source["certify"]
    pi = arb.pi()
    radius = F(1, 10**9)
    for center in (F(1, 6), F(5, 6)):
        role = (F(1, 2) + center) % 1
        assert min(role, 1 - role) - radius > F(1, 4)
        assert (F(1, 2) - 3*center).denominator == 1

    # A Q role with circle distance > 1/4 cannot have lowest s <= 0.04.
    q_gap = F(1, 25)
    frame = (4*ball(q_gap)).exp() * theta_upper(arb(4), source, momentum)
    assert (2 - frame)/16 > ball(q_gap)

    group_weights = tuple(
        (F(q*q*color*weak, 45), F(2*color, 3) if weak == 2 else F(0),
         F(2*weak, 3) if color == 3 else F(0))
        for (_, q, _), (color, weak) in zip(fields, DIMENSIONS, strict=True)
    )
    p = (5, -3, -2)
    projected_weights = tuple(sum(x*y for x, y in zip(p, weights, strict=True))
                              for weights in group_weights)
    assert projected_weights == (-8, 4, 0, 0, 4)
    beta = source["SM_BETA"]
    assert sum(x*y for x, y in zip(p, beta, strict=True)) == 44
    a0 = tuple(4*pi / ball(g**2) for g in source["G"])
    log_mu_base = (2*pi/44) * sum(x*y for x, y in zip(p, a0, strict=True))
    kk_ratio = arb(2*10**13)

    # For tau <= 3 remove the common zero winding. Above 3 retain only Q.
    short_winding, k3, _, _ = source["trace_bounds"](3, winding, momentum)
    assert short_winding < arb(1) and k3 < arb("4.2")
    long_q = arb("2.1") * (3*ball(q_gap)).exp() * (3*ball(q_gap)).expint(1)
    projected_upper = 8 * (short_winding + long_q)
    a_lower = kk_ratio**2 * (-2*(log_mu_base + projected_upper/44)).exp()
    certify("first lower expression for a", a_lower, "26000", "27000")

    # With a > 10000, use the positive Q exposure alone. The other
    # contributions only lower the right-hand side of 44 log(mu/mu0).
    w_q_upper = arb("2.1") * (-ball(q_gap)*(10000-3)).exp() / (10000*ball(q_gap))
    assert w_q_upper < arb("1e-100")
    a_lower = kk_ratio**2 * (-2*(log_mu_base + 8*w_q_upper/44)).exp()
    certify("improved lower expression for a", a_lower, "150000", "160000")

    b12, b23 = beta[0] - beta[1], beta[1] - beta[2]
    j_weights = tuple(b23*(b1-b2) - b12*(b2-b3) for b1, b2, b3 in group_weights)
    assert j_weights == (-12, F(134, 15), F(88, 15), -F(88, 15), F(46, 15))
    j0 = ball(b23)*(a0[0]-a0[1]) - ball(b12)*(a0[1]-a0[2])
    w_l_lower = (-2*pi*j0 - 12*w_q_upper) / ball(F(88, 15))
    certify("lower expression for W_L at equality", w_l_lower, "43.46", "43.47")

    g = arb("1e-14")
    assert 4*theta_upper(arb(5), source, momentum) < arb("4.1")
    w_l_if_gapped = arb("2.05") * (5*g).exp() * (150000*g).expint(1)
    certify("W_L upper expression if s_L >= 1e-14", w_l_if_gapped, "40.468", "40.469")
    shift = 3 * arb(2).sqrt() * ball(radius)
    assert shift < arb("4.25e-9")
    certify("periodic s_0 upper expression", (g.sqrt() + shift)**2, "0", "1.087e-14")
    print("Any matching point in either band at M_KK = 2e16 GeV has s_0 < 1e-12.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", choices=("force", "matching", "all"), default="all")
    args = parser.parse_args()
    if not __debug__:
        parser.error("interval assertions require running without -O")
    ctx.prec = 192
    ctx.threads = 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / SHELLS))
    fields = run_path(str(HERE / FIELDS))["source_fields"]()[:5]
    assert tuple((name, q) for name, q, _ in fields) == tuple(zip("QUDLE", CHARGES, strict=True))
    winding, momentum = source["lattice_shells"]()
    if args.mode in ("force", "all"):
        check_force(source, momentum)
    if args.mode in ("matching", "all"):
        check_matching(source, winding, momentum, fields)


if __name__ == "__main__":
    main()
