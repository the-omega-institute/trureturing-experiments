#!/usr/bin/env python3
"""Verify the rational slope, energy, and winding bounds for the outer window."""

from fractions import Fraction
from json import load, dumps
from pathlib import Path


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def winding_bounds(stiffness, force_unit, lower_angle, budget):
    comparison_angle = budget * force_unit / stiffness
    require(0 < comparison_angle < lower_angle, "comparison on the inward ray")
    slope = stiffness * (lower_angle - comparison_angle)
    gap = stiffness * (lower_angle - comparison_angle) ** 2 / 2
    return comparison_angle, slope, gap


def main():
    with (HERE / "ch39-three-height-shell-outer-gauge.json").open() as source:
        shell = load(source)
    low, high = (Fraction(str(n)) / 10**9 for n in shell["absolute_difference_clock_nanoturns"])
    require((low, high) == (Fraction("93.405e-9"), Fraction("93.423e-9")),
            "outer Wilson window")
    require(high < Fraction("93.49e-9"), "Toeplitz stiffness domain")
    require(Fraction(shell["strength_squared"]) == Fraction(1, 24), "fixed source ratio")
    density = Fraction(shell["joint_natural_lower_density"])
    require(density == Fraction("1.4112e-22"), "published family density")

    stiffness = Fraction(359059, 50000)
    mass_gev = 2 * 10**16
    coupling = Fraction(10**9, mass_gev)
    upper_force_unit = 2 * Fraction(355, 113) * coupling
    necessary_weight = stiffness * low / upper_force_unit
    require(necessary_weight > Fraction("2.13508") > 2, "two windings cannot balance")

    rows = []
    claims = (
        (1, "3.56598e-7", "8.85388e-15"),
        (2, "4.24395e-8", "1.25405e-16"),
    )
    for budget, slope_floor, gap_floor in claims:
        comparison_angle, slope, gap = winding_bounds(
            stiffness, upper_force_unit, low, budget
        )
        require(comparison_angle == budget * Fraction(71, 1622946680),
                "comparison angle")
        require(slope > Fraction(slope_floor), "outward slope")
        require(gap > Fraction(gap_floor), "downhill energy difference")
        rows.append({
            "total_winding_budget": budget,
            "comparison_radius_turns_exact": str(comparison_angle),
            "slope_floor_per_turn_exact": str(slope),
            "gap_floor_in_M0_fourth_exact": str(gap),
            "gap_floor_in_GeV_fourth_exact": str(gap * mass_gev**4),
        })
    print(dumps({
        "outer_radius_turns_exact": [str(low), str(high)],
        "source_occupations_exact": ["1/25", "24/25"],
        "certified_family_density_exact": str(density),
        "stiffness_floor_exact": str(stiffness),
        "reference_mass_GeV": mass_gev,
        "coupling_exact": str(coupling),
        "force_unit_ceiling_per_turn_exact": str(upper_force_unit),
        "stationary_total_winding_weight_floor_exact": str(necessary_weight),
        "bounds": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
