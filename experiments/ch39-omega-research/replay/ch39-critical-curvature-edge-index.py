"""Replay the critical tube budget and the elementary parts of the mesh criterion."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path
import json


HERE = Path(__file__).resolve().parent
PI_UPPER = Fraction(22, 7)
CURVATURE_CAP = 41


def upper_constants():
    """Use r=7/2 and p=4 in the explicit transverse trace bound."""
    pi_lower = 3
    omega_upper = PI_UPPER**2 / 2
    # The two transverse constants raised to the seventh power.
    assert Fraction(48, pi_lower)**2 < 3**7
    assert Fraction(5**5, 64 * pi_lower**2) < 2**7
    assert 1 < omega_upper < Fraction(3, 2)**4
    assert (2 * Fraction(1, 9))**2 < Fraction(1, 20)
    assert Fraction(3, 128)**2 * 5 < Fraction(1, 8)**2
    assert 42 < Fraction(13, 2)**2
    assert 2 * PI_UPPER * Fraction(13, 2) < CURVATURE_CAP
    return {
        "p": "4",
        "r": "7/2",
        "trace_constant_upper": 3,
        "subdivisions_per_axis_at_least": 9,
        "smallness_condition_each": "3*M_i/N <= epsilon",
        "invertibility_condition": "2*delta + 27*C_U*(M_0+M_1)/N < 1",
        "analytic_constants": "epsilon and C_U from Feehan Theorem 2.3, in the stated norms",
    }


def verify_weight_examples(corners, weight):
    examples = (
        (0, 0, 0, 0),
        ("1/2",) * 4,
        (0, 0, "1/4", "3/4"),
        ("1/7", "5/8", "1/3", "9/10"),
    )
    results = []
    for example in examples:
        position = tuple(map(Fraction, example))
        closest = tuple(x > Fraction(1, 2) for x in position)
        values = [weight(corner, position) for corner in corners]
        assert sum(values) == 1
        average_flips = sum(
            value * sum(bit != near for bit, near in zip(corner, closest))
            for value, corner in zip(values, corners)
        )
        assert average_flips == sum(min(x, 1 - x) for x in position) <= 2
        results.append({
            "position": list(map(str, position)),
            "expected_corner_path_length": str(average_flips),
        })
    return results


def tube_example(reference_links, frame, subdivisions):
    points, links = reference_links(frame, subdivisions)
    modulus = subdivisions**2
    log_cost = Fraction(0)
    for numerators in links.values():
        phases = tuple(Fraction(k, modulus) for k in numerators)
        first = tuple((phase + Fraction(1, 2)) % 1 - Fraction(1, 2) for phase in phases[:4])
        logs = (*first, -sum(first))
        assert sum(logs) == 0
        assert tuple(phase % 1 for phase in logs) == phases
        cost = sum(phase**2 for phase in logs)
        assert 0 <= cost <= 5 < Fraction(9, 4)**2
        log_cost += cost

    assert len(points) == subdivisions**4 and len(links) == 4 * len(points)
    axis_length = Fraction(1, 32 * subdivisions)
    radius = Fraction(1, 128 * subdivisions)
    tube_coefficient = 1152 * PI_UPPER**4 * log_cost / axis_length**2
    assert tube_coefficient > 0
    budgets = {}
    for denominator in (1, 10, 100):
        target = Fraction(1, denominator)
        required_log_squared = tube_coefficient / target**3
        floor_log_squared = required_log_squared.numerator // required_log_squared.denominator
        logarithmic_width = isqrt(floor_log_squared) + 1
        assert tube_coefficient / logarithmic_width**2 < target**3
        budgets[str(target)] = logarithmic_width

    return {
        "subdivisions_per_axis": subdivisions,
        "vertices": len(points),
        "positive_coordinate_links": len(links),
        "coordinate_plaquettes_checked": 6 * len(points),
        "principal_reference_cycles_checked": 4,
        "sum_squared_logarithms_in_turns": str(log_cost),
        "tube_axis_support_length": str(axis_length),
        "tube_outer_radius": str(radius),
        "K_N_in_L3_curvature_norm_cubed_upper_K_N_over_L_squared": str(tube_coefficient),
        "integer_L_for_strict_L3_norm_caps": budgets,
    }


def certificate():
    pinned = run_path(str(HERE / "ch39-curvature-cap-link-index.py"))
    model = run_path(str(HERE / "ch39-five-step-orientation-loop.py"))
    frame = model["split_frame"](model["SHORT"], model["LONG"])
    reference_metric = pinned["gram_data"](frame)
    assert reference_metric["det_G"] == "1/5"
    assert sum(reference_metric["two_form_norm_squared"]) == 42
    assert reference_metric["continuum_dirac_index"] == 3

    return {
        "scope": "marked coordinate edges of a flat four-torus, smooth Hermitian connections",
        "curvature_norm": "physical volume and Hilbert-Schmidt two-form norm in radians",
        "pinned_link_experiment": "34ce527434e039c3f82de6319c0d80cea1b4ac30",
        "reference_index": reference_metric["continuum_dirac_index"],
        "trivial_copy_index": 0,
        "common_curvature_cap_example": CURVATURE_CAP,
        "symbolic_upper_mesh": upper_constants(),
        "corner_weight_examples": verify_weight_examples(pinned["CORNERS"], pinned["weight"]),
        "critical_tube_examples": [
            tube_example(pinned["reference_links"], frame, n) for n in (2, 3, 4, 5)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
