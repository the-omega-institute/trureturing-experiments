"""Exact arithmetic for the native rank-five filtered action and its index budget."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


DIRECTORY = Path(__file__).resolve().parent


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def replay():
    source = run_path(str(DIRECTORY / "ch39-five-step-orientation-loop.py"))
    gap = run_path(str(DIRECTORY / "ch39-yang-mills-flux-lift-gap.py"))
    tubes = run_path(str(DIRECTORY / "ch39-smooth-holonomy-small-energy.py"))
    fluxes = source["split_frame"](source["SHORT"], source["LONG"])
    step_pairs = tuple(combinations(source["STEPS"], 2))
    native_subdivision = 13
    root_order = native_subdivision**2
    face_powers = [
        [
            sum(
                f * (left[i] * right[j] - left[j] * right[i])
                for f, (i, j) in zip(flux, source["PAIRS"])
            )
            for left, right in step_pairs
        ]
        for flux in fluxes
    ]
    counts = [sum(power % root_order == 0 for power in row) for row in face_powers]
    weights = [17 + count**2 for count in counts]
    energies = list(map(gap["quadratic"], fluxes))
    check(counts == [7, 3, 0, 7, 7], "native Wilson face powers")
    check(weights == [66, 26, 17, 66, 66], "rank-five weights")
    check(energies == [3, 15, 18, 3, 3], "turn/Haar line energies")
    check(sum(map(source["pfaffian"], fluxes)) == 3, "reference index")

    floor, ceiling = 17, 17 + len(step_pairs)**2
    competing_energy = gap["certificate"]()["examples"][2]["minimum_competing_energy"]
    target = sum(w * e for w, e in zip(weights, energies))
    budget = floor * competing_energy
    excess = Fraction(budget - target, target)
    check((floor, ceiling, competing_energy, target, budget) == (17, 117, 82, 1290, 1394),
          "uniform bounds, plain gap or weighted values")
    check(excess == Fraction(52, 645), "strict fractional excess")

    powers = (0, 1, 2, 3, 4, -3, -2, -1)
    word_count = len(powers) * (1 + len(source["PAIRS"])) - 1
    trace_tolerance = Fraction(1, 1000)
    residual = Fraction(4337, 100000)
    pi_lower = Fraction(314159, 100000)
    # The Fourier error bound is 5*eta + 7*sqrt(106)*residual/pi < 1.
    check(word_count == 55 and sum(map(abs, powers)) == 2 * len(powers), "trace word list")
    check(106 * (7 * residual)**2 < ((1 - 5 * trace_tolerance) * pi_lower)**2,
          "combined residual bound")
    check(4 * pi_lower**2 * target > 20**2 * ceiling, "trivial-bundle residual exceeds 20")

    half_grid = tubes["certificate"]()["examples"][2]
    check(half_grid["oriented_edges"] == 80, "rational half-grid edge replay")
    tube_energy_bound = 2
    amplitudes = (3, 9)
    low, high = amplitudes
    crossing_bracket = (ceiling * (tube_energy_bound + low**2), floor * high**2)
    derivative_floor = 2 * floor * low - (tube_energy_bound + high**2)
    weight_derivative_constant = 20 * len(step_pairs) * (root_order - 1) * 8
    check(crossing_bracket[0] < target < crossing_bracket[1], "strict action bracket")
    check(derivative_floor == 19, "positive amplitude derivative margin")

    return {
        "native_subdivision": native_subdivision,
        "face_powers_per_line": face_powers,
        "zero_faces_per_line": counts,
        "line_energies": energies,
        "line_weights": weights,
        "uniform_weight_bounds": [floor, ceiling],
        "reference_plain_energy": sum(energies),
        "reference_weighted_action": target,
        "strict_plain_budget": competing_energy,
        "strict_weighted_budget": budget,
        "strict_relative_excess": str(excess),
        "trace_word_count": word_count,
        "max_normalized_trace_error": str(trace_tolerance),
        "max_combined_L2_residual": str(residual),
        "reference_index": 3,
        "trivial_bundle_index": 0,
        "rational_half_grid_edges_replayed": half_grid["oriented_edges"],
        "equal_action_witness_residual_strict_lower": 20,
        "normalized_bump_amplitude_bracket": amplitudes,
        "weighted_action_endpoint_bounds": crossing_bracket,
        "strict_amplitude_derivative_lower": derivative_floor,
        "sup_norm_for_weight_derivative_at_most_one": str(Fraction(1, weight_derivative_constant)),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
