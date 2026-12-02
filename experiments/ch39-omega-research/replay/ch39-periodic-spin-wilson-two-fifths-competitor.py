#!/usr/bin/env python3
"""Certify the spin-0000 gauge screen and same-connection Wilson energy gap."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
COLLISION = "ch39-instantonic-collision-twist-spectrum"
POTENTIAL = "ch39-fixed-crossing-wilson-vacuum-energy-competitor"
SOURCES = {
    f"{GRAM}.md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    f"{GRAM}.py": "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{COLLISION}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    f"{POTENTIAL}.md": "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
}
RADIUS = F("0.016776")
SATELLITE_RADIUS = F("0.0001")
BOX_HALF_WIDTH_CAP = F("0.001")
COMPETITOR = F(2, 5)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load_source(path):
    path = Path(path)
    namespace = {"__file__": str(path), "__name__": path.stem}
    exec(compile(path.read_bytes(), str(path), "exec", optimize=0), namespace)
    return namespace


def theta(momentum, tail, time):
    t = ball(time)
    return sum(count * (-t * q).exp() for q, count in momentum.items()) + tail(t)


def certify_screen(gram, window, collision, winding, momentum):
    gram["verify_spin_masks"](collision)
    fields = collision["source_fields"]()
    charges = tuple(charge for _, charge, _ in fields[:5])
    require(charges == (1, -4, 2, -3, 6), "five tower charges")

    beta = window["SM_BETA"]
    require((beta[0] - beta[2]) / 1000 == F("0.0111"), "spread projection")
    required_j = -ball(F("0.0111"))
    positive, j0 = window["verify_sources_and_weights"]()
    split = F(15, 4)
    short, trace, _, _ = window["trace_bounds"](split, winding, momentum)
    require(short < ball("1.554608") and trace < ball("4.044284"), "gauge envelopes")

    def phi(gap):
        argument = ball(split * gap)
        return argument.exp() * argument.expint(1)

    light = F(1, 3560)
    tail = window["gaussian_cube_tail"]
    theta6 = theta(momentum, tail, 6)

    def gram_factor(gap):
        return 2 - (6 * ball(gap)).exp() * theta6

    equal_ceiling = j0 + ball(positive) * (2 * short + trace * phi(light)) / (4 * arb.pi())
    require(equal_ceiling < ball("-0.01491") < required_j, "equal-gap gauge ceiling")
    require(gram_factor(light) > 0, "Gram denominator")
    require(4 * ball(light) / gram_factor(light) < ball(F(1, 8)),
            "exclude fourteen spin masks using the one-step Gram gap")
    require(ball(light) / gram_factor(light) < ball(RADIUS**2), "light-tower radius")

    q_min, l_min = F("0.02"), F("8e-8")
    require(F(1, 3) - RADIUS / 3 > F(1, 6), "Q radius on either satellite")
    require(gram_factor(q_min) * ball(F(1, 36)) > ball(q_min), "satellite Q gap")
    asymmetric = j0 + (
        2 * ball(positive) * short
        + trace * (12 * phi(q_min) + ball(F(88, 15)) * phi(l_min))
    ) / (4 * arb.pi())
    require(asymmetric < ball("-0.20655") < required_j, "asymmetric gauge ceiling")
    l_radius = 3 * SATELLITE_RADIUS
    require(gram_factor(l_min) > 0, "satellite Gram denominator")
    require(ball(l_min) / gram_factor(l_min) < ball(l_radius**2), "satellite L radius")

    center_gap, satellite_gap = F("0.00164"), F("5.1e-7")
    root_two = arb(2).sqrt()
    require((ball(light).sqrt() + root_two * ball(RADIUS))**2 < ball(center_gap),
            "central periodic reference gap")
    require((ball(l_min).sqrt() + root_two * ball(l_radius))**2 < ball(satellite_gap),
            "satellite periodic reference gap")
    require(2 * RADIUS + 4 * SATELLITE_RADIUS == F(1061, 31250), "angular measure")
    print("Both gaps >= 1/3560: J < -0.01491; satellite gaps >= (0.02, 8e-8): J < -0.20655")
    print("Delta <= 0.001: 14 spin masks excluded; for 0000 periodic gaps < 0.00164, 5.1e-7")
    return charges, center_gap, satellite_gap


def flat_modes(charges):
    # Each winding corresponds to one five-tuple with min 0, obtained by translation.
    diameter = 12
    shells = Counter()
    for values in product(range(diameter + 1), repeat=5):
        if min(values) != 0:
            continue
        k = abs(values[2] - values[3])
        if k:
            metric_numerator = 5 * sum(x*x for x in values) - sum(values)**2
            shells[k, metric_numerator] += 1

    modes = Counter()
    for (k, numerator), count in shells.items():
        for charge, dimension in zip(charges, (6, 3, 3, 2, 1), strict=True):
            modes[abs(charge) * k, numerator] += count * dimension
    coefficient = 3 / (arb(5).sqrt() * arb.pi()**8)
    amplitudes = {}
    for (frequency, numerator), count in sorted(modes.items()):
        amplitudes[frequency] = amplitudes.get(frequency, arb(0)) + ball(
            F(count * 5**4, numerator**4)
        ) * coefficient

    # Diameter j contributes at most 30*j**3 points, with q_* >= j**2/2.
    # Each cosine difference is bounded by 2 and the five dimensions sum to 15.
    omitted = coefficient * ball(F(30 * 120, diameter**4))
    require(omitted < ball("0.000025"), "flat omitted tail")
    return amplitudes, omitted


def certify_flat(amplitudes, tail, left, right, lower):
    references = {
        k: arb.cos_pi_fmpq(fmpq(4 * k, 5)) for k in amplitudes
    }
    # The 64 closed subintervals share exact rational endpoints.
    steps = 64
    width = (right - left) / steps
    for i in range(steps):
        start = left + i * width
        interval = ball(start).union(ball(start + width))
        finite = sum(
            amplitude * ((2 * k * interval).cos_pi() - references[k])
            for k, amplitude in amplitudes.items()
        )
        require(finite - tail > ball(lower), f"flat gap on subinterval {i} at {start}")
    print(f"Flat difference > {lower} on [{left},{right}] ({steps} subintervals)")


def certify_curvature(window, winding, momentum, cut, time, gap, short_limit, long_limit):
    pi = arb.pi()
    a = ball(cut)
    # Sum the integrated all-nonzero-winding bound, leaving out no low shell.
    short = arb(0)
    for numerator, count in sorted(winding.items()):
        b = pi**2 * numerator / 5
        x = b / a
        short += count * (-x).exp() * (6 + 6*x + 3*x*x + x**3) / b**4
    tail = window["gaussian_cube_tail"]
    rate = pi**2 / (2*a)
    b_min = pi**2 * (window["CUBE"] + 1)**2 / 2
    x_min = b_min / a
    short += (6 + 6*x_min + 3*x_min*x_min + x_min**3) / b_min**4 * tail(rate)
    short *= 8*pi**2 / arb(5).sqrt()
    require(short < ball(short_limit), "short curvature integral")

    epsilon = (ball(time * gap)).exp() * theta(momentum, tail, time) - 1
    splits = [cut] + [t for t in map(F, ("1", "1.2", "1.5", "2", "3", "5", "10")) if t > cut]
    long = arb(0)
    for left, right in zip(splits, splits[1:] + [None], strict=True):
        inv_left = 1 / left
        inv_right = 1 / right if right is not None else F(0)
        weights = epsilon * ball((inv_left**2 - inv_right**2) / 2) + ball(
            gap * (inv_left - inv_right)
        )
        long += 4 * theta(momentum, tail, left) * weights
    require(long < ball(long_limit), "long curvature integral")
    print(f"Curvature integrals at a={cut}: short < {short_limit}, long < {long_limit}")
    return 30 * (short + long) / (8 * pi**2)


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"source hash: {name}")
    gram, window, collision = (load_source(HERE / f"{name}.py")
                               for name in (GRAM, WINDOW, COLLISION))
    window["run_path"] = load_source
    winding, momentum = window["lattice_shells"]()
    charges, center_gap, satellite_gap = certify_screen(gram, window, collision, winding, momentum)
    amplitudes, tail = flat_modes(charges)

    groups = (
        ("Central", F(0), RADIUS, F("0.051"), F("1.05"), F("5.1"), center_gap,
         "0.032685", "0.055436", F("0.0336")),
        ("Satellite", F(1, 3) - SATELLITE_RADIUS, F(1, 3) + SATELLITE_RADIUS,
         F("0.0084"), F("0.67"), F(10), satellite_gap, "0.0014798", "0.0001677", F("0.00063")),
    )
    lower_bounds = []
    for label, left, right, flat_lower, cut, time, gap, short_limit, long_limit, error_limit in groups:
        certify_flat(amplitudes, tail, left, right, flat_lower)
        error = certify_curvature(window, winding, momentum, cut, time, gap, short_limit, long_limit)
        require(error < ball(error_limit), f"{label} total curvature error")
        lower = flat_lower - error_limit
        lower_bounds.append(lower)
        require(lower > F("0.006"), f"{label} Wilson energy comparison")
        print(f"{label}: curvature error < {float(error_limit):.5f}; curved difference > {float(lower):.5f}")
    require(COMPETITOR - BOX_HALF_WIDTH_CAP > F(1, 3) + SATELLITE_RADIUS
            and COMPETITOR + BOX_HALF_WIDTH_CAP < F(2, 3) - SATELLITE_RADIUS,
            "Haar competitor box outside the three near-match bands")
    require(min(lower_bounds) - F("0.001") == F("0.00677"), "Haar competitor gap")
    print(f"Verified: V_F(d)-V_F({COMPETITOR}) > 0.006 M_KK^4 at fixed flavor connection")


if __name__ == "__main__":
    main()
