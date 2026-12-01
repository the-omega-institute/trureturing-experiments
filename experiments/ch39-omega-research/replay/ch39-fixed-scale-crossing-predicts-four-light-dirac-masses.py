#!/usr/bin/env python3
"""Certify fixed-scale charge-three mass predictions and a finite ordinal test."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
FIXED = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
MOVING = "ch39-trivial-flat-boundary-physical-gauge-intersection"
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
SOURCES = {
    f"{FIXED}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{FIXED}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    f"{MOVING}.md": "96792e126cfe8de786c5b6377d74600eada86d636a9f8ed0a20ad0f1650f344e",
    f"{MOVING}.py": "2a319e29e8f9eb836a949e5e07430d3a492f784b573cb3f40cb3f13fab418b95",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{GRAM}.md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    f"{GRAM}.py": "27337663c0f79c8432ba108128189807ec4353e1e97d672705e5029b6f574037",
    f"{SPECTRUM}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-self-dual-flat-flavor-bulk-higgs-crossing.md":
        "0dec3ec6b64e9f1ea5c05919d376db6b32512a9a28b098cc269a75c7e76796b2",
}
KK = 2 * 10**16
ODD_LOW_CEILING = "5.02e-7"
ROOT_BRACKET = (
    "14167366094059.2451014147334773238530714252769720788305",
    "14167366094059.2451014147334773238530714252769720788306",
)
MASS_BRACKET = (
    "14167366094059.24510141473347732385307142527697207",
    "14167366094059.24510141473347732385307142527697209",
)


def enclose(name, value, lower, upper):
    assert arb(lower) < value < arb(upper), (name, value)
    print(f"{name} in ({lower}, {upper})")


def upper_bound(name, value, ceiling):
    assert value < arb(ceiling), (name, value)
    print(f"{name} < {ceiling}")


def crossing_inputs(source):
    fields = source["FIELDS"]
    weights = {name: source["dirac_weights"](charge, color, weak)
               for name, charge, color, weak in fields}
    odd = tuple(a + b for a, b in zip(weights["Q"], weights["L"], strict=True))
    even = tuple(map(sum, zip(*(weights[name] for name in ("U", "D", "E")),
                              strict=True)))
    assert odd == (Fraction(8, 15), Fraction(8, 3), Fraction(4, 3))
    assert even == (Fraction(32, 15), 0, Fraction(4, 3))
    source["check_flat_spectrum"]()

    two_pi = 2 * arb.pi()
    initial = tuple(2 * two_pi / arb(g)**2 for g in source["GAUGE_INPUT"])
    dot = source["dot"]
    projector = source["UNIVERSAL_PROJECTOR"]
    scale_free = source["J_PROJECTOR"]
    assert sum(projector) == sum(scale_free) == 0
    assert dot(projector, odd) == dot(scale_free, source["SM"]) == 0
    assert dot(projector, source["SM"]) == 67
    assert dot(scale_free, odd) == -Fraction(268, 15)
    log_ratio = two_pi * dot(projector, initial) / 67
    target = -two_pi * dot(tuple(arb(str(x)) for x in scale_free), initial) / arb("268/15")
    mu = source["MU0"] * log_ratio.exp()
    a = (KK / mu)**2
    enclose("W_*", target, "14.27147027368415741", "14.27147027368415742")
    enclose("mu_* [GeV]", mu, "669943233741440.89", "669943233741440.90")
    enclose("a", a, "891.21806465", "891.21806466")
    assert (KK // source["MU0"])**2 == 4 * 10**26
    return weights, mu, a, target


def check_gram_gaps():
    gram = run_path(str(HERE / f"{GRAM}.py"))
    spectrum = run_path(str(HERE / f"{SPECTRUM}.py"))
    short = spectrum["SHORT"]
    assert spectrum["norm_squared"](short) == 2
    half_twist = gram["to_steps"](tuple(Fraction(x, 2) for x in short))
    for sign in (-1, 1):
        lift = gram["combine"](half_twist, 2, sign)
        assert sum(lift) == 0
        coordinate_lower = sum(spectrum["balanced"](x)**2 for x in lift)
        assert coordinate_lower == sum(x*x for x in lift) == 1
    print("two squared scalar Gram gaps at half twist = 1")


def heat_bounds(window, a, target):
    _, momentum = window["lattice_shells"]()

    def theta_upper(t):
        rate = arb(t)
        finite = sum(count * (-rate * q).exp() for q, count in momentum.items())
        return finite + window["gaussian_cube_tail"](rate)

    # Squared Gram gaps are both one. For s <= g, the RHS of
    # e^(3s) Theta(3) + 4s >= 2 is bounded above by the following.
    even_gap = arb("0.12")
    upper_bound("even Gram contradiction e^(3g) Theta(3) + 4g",
                (3 * even_gap).exp() * theta_upper(3) + 4 * even_gap, "1.985")
    assert even_gap.sqrt() > arb("0.3464")

    trace_ceiling = arb("4.1")
    upper_bound("rank-four heat trace at T=5", 4 * theta_upper(5), "4.1")

    def tail(gap):
        g = arb(gap)
        return trace_ceiling * (-(a - 5) * g).exp() / (2 * a * g)

    upper_bound("W_even using s > 0.04", tail("0.04"), "2.32e-17")
    upper_bound("W_even using s > 0.12", tail(even_gap), "1.3e-48")

    # Eight levels at or below s_5 would exceed the trace at T=4.
    first_gap = "0.17"
    assert 2 * (-4 * arb(first_gap)).exp() > theta_upper(4)
    print("odd s_5 = s_8 > 0.17 before using the light mass")
    assert tail(first_gap) < arb("5.1e-68") < target

    # Subtract the four light levels from the trace at T=7.
    light_ceiling = arb(ODD_LOW_CEILING)
    final_gap = "1.54"
    assert (-7 * light_ceiling).exp() + (-7 * arb(final_gap)).exp() > theta_upper(7)
    assert arb(final_gap).sqrt() > arb("1.24")
    print("odd s_5 = s_8 > 1.54 if s_1 <= 5.02e-7")
    upper_bound("W_odd,heavy using s > 1.54", tail(final_gap), "3e-596")
    return tail


def mass_bounds(source, mu, target, tail):
    def residual(mass):
        return 4 * source["proper_weight"](mu, arb(mass)) - target

    # First localize before using the improved odd gap.
    low, high = arb("1.4e13"), arb("1.417e13")
    assert residual(low) > tail("0.12")
    assert residual(high) < -tail("0.17")
    assert (high / KK)**2 < arb(ODD_LOW_CEILING)
    print("crossing mass in (1.4e13, 1.417e13) from the preliminary heat bounds")

    assert residual(ROOT_BRACKET[0]) > 0 > residual(ROOT_BRACKET[1])
    print(f"root of 4w = W_* [GeV] in {ROOT_BRACKET}")

    # Minimize the positive factor exp(-m^2/mu^2) and maximize
    # exp(-m^2/mu0^2) independently on the preliminary mass interval.
    derivative_floor = 4 * ((-(high / mu)**2).exp()
                            - (-(low / source["MU0"])**2).exp()) / high
    assert derivative_floor > arb("2.8e-13")
    assert max(tail("0.12"), tail("1.54")) / derivative_floor < arb("5e-36")
    assert arb(MASS_BRACKET[0]) < arb(ROOT_BRACKET[0]) - arb("5e-36")
    assert arb(ROOT_BRACKET[1]) + arb("5e-36") < arb(MASS_BRACKET[1])
    assert residual(MASS_BRACKET[0]) > tail("0.12")
    assert residual(MASS_BRACKET[1]) < -tail("1.54")
    print("|m-m_0| < 5e-36 GeV")
    print(f"mass of each exact crossing level [GeV] in {MASS_BRACKET}")

    squared = (arb(MASS_BRACKET[0]) / KK)**2
    squared_upper = (arb(MASS_BRACKET[1]) / KK)**2
    center = arb("5.01785655107748777295e-7")
    enclose("s_1 of an exact crossing", squared.union(squared_upper),
            "5.01785655107748777295102e-7", "5.01785655107748777295103e-7")
    assert abs(squared.union(squared_upper) - center) < arb("1e-27")

    root_mass = arb(ROOT_BRACKET[0]).union(arb(ROOT_BRACKET[1]))
    return center, root_mass


def ordinal_budget(source, weights, mu, target, tail, center, root_mass):
    # The two input tests are on the untwisted s_1 of the actual background
    # and the actual clock angle. No test on the remaining spectrum is needed.
    squared_tol = arb("1e-20")
    angle_tol = arb("1e-18")
    assert center + squared_tol < arb(ODD_LOW_CEILING)
    root_ratio = root_mass / KK
    untwisted_radius = (squared_tol + arb("1e-27")) / (
        root_ratio + (center - squared_tol).sqrt()
    )
    charges = {name: charge for name, charge, _, _ in source["FIELDS"]}
    sqrt_two = arb(2).sqrt()
    odd_caps, even_caps = {}, {}
    for name, charge in charges.items():
        shift = abs(charge) * sqrt_two * angle_tol
        if charge % 2:
            radius = untwisted_radius + shift
            upper_bound(f"{name} first four |m_k-m_0| [GeV]", KK * radius, "0.23")
            upper_bound(f"{name} first-four mass spread [GeV]", 2 * KK * shift, "0.17")
            assert arb("1.54").sqrt() - shift > arb("1.53").sqrt()
            odd_caps[name] = 4 * radius / (root_ratio - radius) + tail("1.53")
        else:
            assert arb("0.12").sqrt() - shift > arb("0.119").sqrt()
            even_caps[name] = tail("0.119")

    assert arb("1.53").sqrt() > arb("1.23")
    assert arb("0.119").sqrt() > arb("0.344")
    for i, j in combinations(range(3), 2):
        residual = sum(arb(str(abs(weights[name][i] - weights[name][j]))) * cap
                       for name, cap in (odd_caps | even_caps).items()) / (2 * arb.pi())
        upper_bound(f"|A_{i+1}-A_{j+1}| on ordinal test", residual, "2.1e-14")

    # A_i have a common reference with W_even = 0 and W_Q = W_L = W_*.
    initial = tuple(4 * arb.pi() / arb(g)**2 for g in source["GAUGE_INPUT"])
    log_ratio = (mu / source["MU0"]).log()
    two_pi = 2 * arb.pi()
    for i, a0 in enumerate(initial):
        odd_weight = weights["Q"][i] + weights["L"][i]
        reference = a0 - (arb(str(source["SM"][i])) * log_ratio
                          + arb(str(odd_weight)) * target) / two_pi
        uncertainty = sum(arb(str(weights[name][i])) * cap
                          for name, cap in (odd_caps | even_caps).items()) / two_pi
        assert arb(38) < reference - uncertainty and reference + uncertainty < arb(39)
    print("38 < A_i < 39 on ordinal test")


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / f"{MOVING}.py"))
    window = run_path(str(HERE / f"{WINDOW}.py"))
    weights, mu, a, target = crossing_inputs(source)
    check_gram_gaps()
    tail = heat_bounds(window, a, target)
    center, root_mass = mass_bounds(source, mu, target, tail)
    ordinal_budget(source, weights, mu, target, tail, center, root_mass)
    enclose("geometric Higgs probe mass [GeV]", KK / arb(2).sqrt(),
            "14142135623730950.48", "14142135623730950.49")
    print("fixed-scale spectral certificate passed")


if __name__ == "__main__":
    main()
