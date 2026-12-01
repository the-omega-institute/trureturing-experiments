#!/usr/bin/env python3
"""Certify the absolute one-loop color budgets in the 1 TeV input box."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx


SOURCES = {
    "ch39-uniform-covariant-levels-positive-hypercharge-higgs.md":
        "2be577389d457904657068c601382d9896de995eedf04e4ee9a4dfa5f6da9a2c",
    "ch39-equivariant-low-spectrum-spin-gauge-obstruction.md":
        "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-native-flat-collision-full-scalar-tower-positive-window.md":
        "ec63ff7d36a5dc5a666e3e482475b7b97a502920d5ca111dd2a4115b06762f33",
    "ch39-adjacent-fixed-scale-full-higgs-tower-crossing.md":
        "75c502b98805a0ad741e3f8da5f6686da98a9ff58fa462e01a34f6457b348df5",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-stable-kernel-light-higgs-yukawa-gap.md":
        "e420dfdc1b08329a8410b30c99d77911db3a0046f1b20803c58ea4866500d80c",
}

MU_0 = 10**3
MU_MIN = 10**13
MASS_CEILING = 2700
H_MAX = 130
KK_DIVISOR = 1704


def exposure(mass_squared):
    """W at the lower end of the high window, with E_1 evaluated by Arb."""
    start = mass_squared / MU_MIN**2
    end = mass_squared / MU_0**2
    return (start.expint(1) - end.expint(1)) / 2


def verify_angular_bounds():
    kk_min = Fraction(MU_MIN, KK_DIVISOR)
    assert (MASS_CEILING / kk_min)**2 < Fraction(1, 3560)
    angle_max = Fraction(2, 10**8)
    assert arb(H_MAX) / (arb(2).sqrt() * MU_MIN / KK_DIVISOR) < arb("2e-8")
    radius = Fraction(2097, 125000)
    assert 3 * radius < Fraction(1, 2) - angle_max
    assert 3 * radius < Fraction(1, 2)
    print("m_Q <= 2700 GeV: s_Q < 1/3560; ||3d|| < 2e-8 forces spin 0000")


def main():
    ctx.prec = 192
    ctx.threads = 1
    here = Path(__file__).resolve().parent
    for name, expected_digest in SOURCES.items():
        assert sha256((here / name).read_bytes()).hexdigest() == expected_digest, name
    print(f"Fixed replay inputs: {len(SOURCES)} SHA-256 matches")
    verify_angular_bounds()

    pi = arb.pi()
    ell_min = (arb(MU_MIN) / MU_0).log()
    a3_max = 4 * pi / (arb("1.0583") - arb("0.0030"))**2
    a1_max = 4 * pi / (arb("0.467453") - arb("0.000027"))**2
    assert a3_max < arb("11.4")
    assert a1_max < 58
    assert 4 * arb(2).sqrt() < 6
    print(f"A3 at 1 TeV, marginal-box maximum: {a3_max.str(16)}")

    offset = arb(H_MAX) / 3
    charges = (1, -4, 2)
    weak_dimensions = (2, 1, 1)
    layers = 4
    weights = [layers * arb(4) / 3 * dimension / 2 for dimension in weak_dimensions]
    weight_sum = sum(weights)
    assert weight_sum.contains(arb(32) / 3)
    assert MASS_CEILING + 5 * offset < 3000
    assert ((MASS_CEILING + offset)**2 + (4 * offset)**2).sqrt() < 3000

    # For fixed trial masses, dW/dlog(mu) = exp(-mass_squared/mu**2).
    # The slope of each upper bound stays strictly negative on the high window.
    assert 7 - weight_sum * (-(arb(3000) / MU_MIN)**2).exp() < 0

    def common_budget(mass):
        return weight_sum * exposure((mass + 5 * offset)**2)

    def ordered_budget(mass):
        return sum(weight * exposure((mass + (1 + abs(charge)) * offset)**2)
                   for weight, charge in zip(weights, charges, strict=True))

    def trace_budget(mass):
        return sum(weight * exposure((mass + offset)**2 + (charge * offset)**2)
                   for weight, charge in zip(weights, charges, strict=True))

    def upper(mass, budget, boundary):
        return boundary + (7 * ell_min - budget(mass)) / (2 * pi)

    for label, budget, boundary, low, high in (
        ("common, A3^0=11.4", common_budget, arb("11.4"), "2270.71048", "2270.71049"),
        ("common, marginal box", common_budget, a3_max, "2447.06978", "2447.06979"),
        ("ordered by charge, marginal box", ordered_budget, a3_max, "2534.25370", "2534.25371"),
        ("trace, marginal box", trace_budget, a3_max, "2618.46559", "2618.46560"),
    ):
        assert upper(arb(low), budget, boundary) < 0, label
        assert upper(arb(high), budget, boundary) > 0, label
        print(f"{label}: unique zero in ({low}, {high}) GeV")

    bounded_a3 = (
        (1000, common_budget, arb("11.4"), "-1.12"),
        (2000, common_budget, arb("11.4"), "-0.194"),
        (2270, common_budget, arb("11.4"), "-0.00048"),
        (2300, common_budget, a3_max, "-0.09629"),
        (2400, common_budget, a3_max, "-0.03023"),
        (2500, ordered_budget, a3_max, "-0.02195"),
        (2600, trace_budget, a3_max, "-0.01179"),
        (2618, trace_budget, a3_max, "-0.00029"),
    )
    for mass, budget, boundary, cap in bounded_a3:
        assert upper(arb(mass), budget, boundary) < arb(cap), mass
        print(f"m_Q <= {mass} GeV: A3 < {cap} throughout the high window")

    ratio = (1 - (arb(H_MAX) / 2618)**2).sqrt()
    assert ratio > arb("0.99876")
    print(f"Yukawa ratio lower estimate at 2618 GeV: {ratio.str(16)}")
    print("Uniform ratio > 0.99876 in both nonzero tree-level quark sectors")


if __name__ == "__main__":
    main()
