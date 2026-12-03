"""Recompute the finite chart hit certificate and verify the pinned gauge box."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
from urllib.request import urlopen

from flint import arb, ctx


ROOT_COMMIT = "dddd962e13793d2321c3d68979c9350863ba709d"
ROOT_PATH = "standalone/ch39-cubic-absolute-gauge-masses"
BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
ROOT_REPLAY_SHA256 = "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579"
ROOT_CERTIFICATE_SHA256 = "10394de7bdab5a10d8334c6cf0feb59eca9f57c3fa366bf495bd76560a59c031"
HEIGHT_WINDOW = Fraction(6, 10**19)
CLOCK_TICKS = 10**60


def pinned_root_file(name, digest, pins):
    path = f"{ROOT_PATH}/{name}"
    if pins is None:
        with urlopen(f"{BASE}/{ROOT_COMMIT}/{RESEARCH}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (pins / ROOT_COMMIT / path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Digest mismatch for {ROOT_COMMIT}:{path}")
    return raw


def gauge_box(pins):
    expected = json.loads(pinned_root_file("certificate.json", ROOT_CERTIFICATE_SHA256, pins))
    namespace = {"__name__": "pinned_gauge_replay"}
    raw = pinned_root_file("replay.py", ROOT_REPLAY_SHA256, pins)
    exec(compile(raw, f"{ROOT_COMMIT}:{ROOT_PATH}/replay.py", "exec"), namespace)
    load = namespace["load"]
    joint = load(namespace["JOINT"], pins)
    selector = load(namespace["SELECTOR"], pins)
    sources = {key: load(pin, pins) for key, pin in joint["PINS"].items()}
    box = namespace["certify"](joint, selector, sources)
    assert box == expected, "Recomputed gauge certificate differs from the pinned result"
    assert box["actual_fixed_unit_GeV"] == 74_360_441_291_582
    tolerance = Fraction(box["actual_tolerance_2pi_A"])
    residual_pairs = [
        *box["actual_component_residuals_2pi_A_ticks_1e-12"],
        *box["actual_L_W_residuals_2pi_A_ticks_1e-12"],
        box["actual_common_residual_2pi_A_ticks_1e-12"],
    ]
    assert tolerance == Fraction(1, 10**6)
    assert all(abs(Fraction(int(end), 10**12)) < tolerance
               for pair in residual_pairs for end in pair)
    assert min(int(pair[0]) for row in box["actual_masses_GeV"] for pair in row) > 1000
    assert max(arb(pair[1])/10**6 for row in box["actual_mass_over_v_ticks_1e-6"]
               for pair in row) < (4*arb.pi()).sqrt()
    return box


def outward_ticks(value):
    value *= CLOCK_TICKS
    return [int(value.lower().floor().unique_fmpz()),
            int(value.upper().ceil().unique_fmpz())]


def convergent(lower, upper, minimum_q):
    """Certify a common continued-fraction prefix on an exact rational interval."""
    p_previous, p = 0, 1
    q_previous, q = 1, 0
    digits = []
    while q <= minimum_q:
        digit = lower.numerator // lower.denominator
        assert upper.numerator // upper.denominator == digit, "Insufficient precision"
        assert lower > digit, "Lower endpoint does not certify an interior prefix"
        digits.append(digit)
        p_previous, p = p, digit*p + p_previous
        q_previous, q = q, digit*q + q_previous
        lower, upper = 1/(upper-digit), 1/(lower-digit)
    assert abs(p*q_previous - p_previous*q) == 1
    return p, q, digits


def certify(pins):
    ctx.prec, ctx.threads = 256, 1
    box = gauge_box(pins)
    radius = Fraction(box["actual_clock_square_half_width_radian"])
    assert radius == Fraction(4, 10**19)
    theta_244, theta_724, theta_804 = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    alpha, beta = theta_724-theta_244, theta_804-theta_244
    pi = arb.pi()
    assert arb(2)/5 < alpha < beta < arb(1)/2
    assert pi < arb(22)/7
    ratio_ticks = outward_ticks(beta/alpha)
    lower, upper = [Fraction(tick, CLOCK_TICKS) for tick in ratio_ticks]
    p, q, digits = convergent(lower, upper, 12*Fraction(22, 7)/radius)
    assert max(abs(lower-Fraction(p, q)), abs(upper-Fraction(p, q))) < Fraction(1, q*q)
    assert 3*Fraction(22, 7)/q + HEIGHT_WINDOW/2 < radius
    # An integer upper bound for the time needed by the q-point mesh.
    additive_height = 16*(q+3)
    assert 2*pi*(q+3)/alpha < additive_height
    assert HEIGHT_WINDOW < 1
    assert arb(200).exp() > box["actual_height_floor"]
    # log(2) > 0.69, so 3 log(2) - 2 > 0.07. Use exp(x) > x for x > 0.
    assert arb(2).log() > arb(69)/100
    assert Fraction(69, 100) * 2**13 * Fraction(7, 100) > 200
    tower_exponent = ceil(3/HEIGHT_WINDOW) + 13
    return {
        "precision_bits": ctx.prec,
        "gauge_box_commit": ROOT_COMMIT,
        "gauge_box_certificate_sha256": ROOT_CERTIFICATE_SHA256,
        "root_center_decimal": box["root_center_decimal"],
        "root_half_width_radian": box["root_half_width_radian"],
        "clock_square_half_width_radian": str(radius),
        "zero_window_half_width": str(HEIGHT_WINDOW),
        "clock_tick_denominator": str(CLOCK_TICKS),
        "alpha_radian_ticks": [str(tick) for tick in outward_ticks(alpha)],
        "beta_radian_ticks": [str(tick) for tick in outward_ticks(beta)],
        "beta_over_alpha_ticks": [str(tick) for tick in ratio_ticks],
        "continued_fraction_prefix": digits,
        "convergent_numerator": str(p),
        "convergent_denominator": str(q),
        "integer_height_increment_upper": str(additive_height),
        "T0_formula": "exp((200/h)*exp(2/h))",
        "T0_power_tower_upper": f"2^(2^{tower_exponent})",
        "height_floor_of_pinned_gauge_box": box["actual_height_floor"],
        "fixed_mass_unit_GeV": box["actual_fixed_unit_GeV"],
        "minimum_mass_lower_GeV": min(
            int(pair[0]) for row in box["actual_masses_GeV"] for pair in row),
        "maximum_mass_over_v_upper_ticks_1e-6": max(
            int(pair[1]) for row in box["actual_mass_over_v_ticks_1e-6"] for pair in row),
        "gauge_residual_tolerance_2pi_A": box["actual_tolerance_2pi_A"],
        "gauge_component_residual_ticks_1e-12": box["actual_component_residuals_2pi_A_ticks_1e-12"],
        "L_W_residual_ticks_1e-12": box["actual_L_W_residuals_2pi_A_ticks_1e-12"],
        "common_residual_ticks_1e-12": box["actual_common_residual_2pi_A_ticks_1e-12"],
        "complete_original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    print(json.dumps(certify(args.pins), indent=2))


if __name__ == "__main__":
    main()
