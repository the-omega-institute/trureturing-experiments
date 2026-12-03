"""Exact finite checks for translated half-grid Wilson measurements."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


def face(left, right):
    return left, right, tuple(-x for x in left), tuple(-x for x in right)


def twice_area(word, pairs):
    position = (0, 0, 0, 0)
    area = [0] * len(pairs)
    for step in word:
        for entry, (i, j) in enumerate(pairs):
            area[entry] += position[i] * step[j] - position[j] * step[i]
        position = tuple(a + b for a, b in zip(position, step))
    assert position == (0, 0, 0, 0)
    return tuple(area)


def exp_lower(x, degree):
    term = total = Fraction(1)
    for k in range(1, degree + 1):
        term *= x / k
        total += term
    return total


def certificate():
    replay = Path(__file__).resolve().parent
    orientation = run_path(str(replay / "ch39-five-step-orientation-loop.py"))
    gap_source = run_path(str(replay / "ch39-yang-mills-flux-lift-gap.py"))
    flux = orientation["split_frame"](orientation["SHORT"], orientation["LONG"])
    steps = orientation["STEPS"]
    pairs = orientation["PAIRS"]
    dot = orientation["dot"]
    pfaffian = orientation["pfaffian"]
    quadratic = gap_source["quadratic"]
    gap = gap_source["certificate"]()

    shapes = {f"{i + 1}{j + 1}": face(steps[i], steps[j]) for i, j in pairs}
    shapes["12345"] = steps
    areas = {name: twice_area(word, pairs) for name, word in shapes.items()}
    for k, (name, area) in enumerate(areas.items()):
        expected = (1,) * 6 if name == "12345" else tuple(2 * (i == k) for i in range(6))
        assert area == expected
    targets = {name: [dot(form, area) % 8 for form in flux] for name, area in areas.items()}
    assert targets == {
        "12": [2, 0, 6, 2, 6], "13": [0, 2, 6, 0, 0], "14": [0, 6, 2, 0, 0],
        "23": [0, 2, 6, 0, 0], "24": [0, 6, 2, 0, 0], "34": [0, 6, 2, 0, 0],
        "12345": [1, 3, 4, 1, 7],
    }
    transfer = gap["witness_transfer"]
    competing = list(flux)
    competing[1] = tuple(a + 4 * g for a, g in zip(flux[1], transfer))
    competing[2] = tuple(a - 4 * g for a, g in zip(flux[2], transfer))
    assert all([dot(form, area) % 8 for form in competing] == targets[name]
               for name, area in areas.items())
    energy_cap = gap["examples"][2]["minimum_competing_energy"]
    assert sum(map(quadratic, competing)) == energy_cap == 82
    assert sum(map(pfaffian, competing)) == gap["examples"][2]["competing_index"] == -9
    assert tuple(map(sum, zip(*flux))) == tuple(map(sum, zip(*competing))) == (0,) * 6
    assert tuple(map(pfaffian, flux)) == (0, 0, 3, 0, 0)

    def norm_squared(step):
        return Fraction(orientation["metric_times_five"](step, step), 5)

    assert all(norm_squared(step) == Fraction(4, 5) for word in shapes.values() for step in word)
    assert all(len(word) <= 5 for word in shapes.values())
    perimeter_squared = 5**2 * norm_squared(steps[0]) / 2**2
    assert perimeter_squared * norm_squared(steps[0]) == 4

    # Machin's formula and alternating arctangent bounds give the lower bound on pi.
    atan_fifth_lower = sum(Fraction((-1)**k, (2*k + 1) * 5**(2*k + 1)) for k in range(4))
    pi_lower = Fraction(333, 106)
    sqrt_energy_upper = Fraction(905539, 100000)
    assert pi_lower < 16 * atan_fifth_lower - Fraction(4, 239)
    assert energy_cap < sqrt_energy_upper**2
    constant_upper = Fraction(463, 25)
    assert 1 / (2 * pi_lower) + Fraction(1, 4) + 2 * sqrt_energy_upper < constant_upper

    lattice_gap_turns = Fraction(1, 8)
    chord_deficit_floor = (lattice_gap_turns / constant_upper)**2
    average_tolerance = Fraction(1, 44000)
    assert 2 * average_tolerance < chord_deficit_floor
    assert constant_upper**2 * 2 * average_tolerance < lattice_gap_turns**2

    point_threshold = chord_deficit_floor / 4
    hit_probability_floor = (chord_deficit_floor / 2 - point_threshold) / (2 - point_threshold)
    assert hit_probability_floor == Fraction(625, 109756303)
    readings_per_draw = len(shapes) * len(flux)
    assert readings_per_draw == 35
    sample_bounds = []
    for draws, reciprocal_error in ((810000, 100), (2430000, 1000000)):
        assert exp_lower(draws * hit_probability_floor, 32) > reciprocal_error
        sample_bounds.append({"draws": draws, "scalar_readings": draws * readings_per_draw,
                              "false_acceptance_strict_upper": f"1/{reciprocal_error}"})

    # Integral energies use ordinary trace, unit Haar volume and curvature in turns.
    base_energy = sum(map(quadratic, flux))
    assert base_energy == gap["reference_energy"] == 42
    filter_order = 13**2
    native_areas = [twice_area(face(left, right), pairs) for left, right in combinations(steps, 2)]
    native_exponents = [[Fraction(dot(form, area), 2) for area in native_areas] for form in flux]
    assert all(exponent.denominator == 1 and abs(exponent) <= 3
               for row in native_exponents for exponent in row)
    zeros = [sum(exponent % filter_order == 0 for exponent in row) for row in native_exponents]
    assert zeros == [7, 3, 0, 7, 7]
    weights = [17 + count**2 for count in zeros]
    weighted_reference = sum(weight * quadratic(form) for weight, form in zip(weights, flux))
    weighted_cap = 17 * energy_cap
    assert weighted_reference == 1290 and weighted_cap == 1394

    # Add opposite cosine curvatures on two lines, with amplitude one and frequency k.
    frequency = 500
    oscillatory_energy = base_energy + quadratic(orientation["SHORT"])
    oscillatory_deficit_upper = perimeter_squared * 2 / (2 * frequency**2)
    assert oscillatory_energy == 45 < energy_cap
    assert oscillatory_deficit_upper == Fraction(1, 50000) < average_tolerance
    assert (2 * pi_lower * frequency)**2 * 6 > 7000**2

    return {
        "half_grid_subdivision": 2,
        "twice_area_in_full_step_units": areas,
        "target_phase_numerators_mod_8_by_shape_and_line": targets,
        "reference_energy": base_energy,
        "reference_index": 3,
        "strict_energy_cap": energy_cap,
        "sharp_boundary_witness": {"flux": competing, "energy": energy_cap, "index": -9},
        "flux_distance_coefficient_upper_at_energy_cap": str(constant_upper),
        "mean_square_chord_deficit_strict_floor_for_wrong_index": str(chord_deficit_floor),
        "certified_in_phase_tolerance_from_constant": str(chord_deficit_floor / 2),
        "certified_closed_in_phase_tolerance": str(average_tolerance),
        "sampling": {"pointwise_in_phase_rejection_threshold": str(point_threshold),
                     "hit_probability_lower": str(hit_probability_floor),
                     "scalar_readings_per_draw": readings_per_draw, "bounds": sample_bounds},
        "weighted_action": {"filter_order": filter_order, "uniform_weight_lower": 17,
                            "reference_line_weights": weights, "reference": weighted_reference,
                            "strict_cap": weighted_cap,
                            "relative_excess_strict_cap": str(Fraction(weighted_cap - weighted_reference,
                                                                       weighted_reference))},
        "oscillatory_example": {"frequency": frequency, "energy": oscillatory_energy,
                                "pointwise_deficit_upper": str(oscillatory_deficit_upper),
                                "combined_maxwell_residual_strict_lower": 7000},
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
