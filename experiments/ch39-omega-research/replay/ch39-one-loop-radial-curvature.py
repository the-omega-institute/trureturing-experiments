#!/usr/bin/env python3
"""Replay the fixed-flux radial curvature identity and the rank-five threshold."""

from fractions import Fraction
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path


PIN = "23f8b99d0056b3db23062ddc73b1b7119879749e"
SOURCE_DIGESTS = {
    "ch39-rank-five-radion-scale-anomaly.md":
        "09c9978925d9f9baf136a77b949d124968e98536a5cc1f933cc768a63e9ba49d",
    "ch39-radion-rolling-bounds.md":
        "17825cde750ab7a077b78689c4d0c91f5ad6e8d87b048ac407cd651833aee91f",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
}


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def check_sources(directory):
    for name, expected in SOURCE_DIGESTS.items():
        path = directory / name
        data = path.read_bytes() if path.is_file() else __loader__.get_data(str(path))
        require(sha256(data).hexdigest() == expected, name)


def sigma_derivative(term):
    # The term is y**power * (constant + log_coefficient * log(y)).
    power, constant, log_coefficient = term
    return power, -4 * (power * constant + log_coefficient), -4 * power * log_coefficient


def annihilator(term):
    power, constant, log_coefficient = term
    _, first, first_log = sigma_derivative(term)
    _, second, second_log = sigma_derivative((power, first, first_log))
    return second + 16 * first + 48 * constant, second_log + 16 * first_log + 48 * log_coefficient


def curvature_checks():
    terms = [(1, 1, 0), (2, 1, 0), (3, 1, 0), (3, 0, 1)]
    images = [annihilator(term) for term in terms]
    require(images == [(0, 0), (-16, 0), (0, 0), (32, 0)], "annihilator")
    # At y=1, log(y)=0. The witnesses use independent formal coefficients.
    witnesses = {
        "positive_minimum": (Fraction(1, 4), 1, Fraction(-13, 12), 1, Fraction(1, 6), Fraction(1, 2)),
        "stationary_inflection": (Fraction(1, 2), 1, Fraction(-7, 6), 1, Fraction(1, 3), 0),
        "minkowski_minimum": (0, 1, -1, 1, 0, 1),
        "no_log_hilltop": (1, 1, -1, 0, 1, -4),
    }
    for name, (a, b, c, d, energy, curvature) in witnesses.items():
        require(a + 2*b + 3*c + d == 0, name + " stationarity")
        require(a + b + c == energy, name + " energy")
        require(2*b + 6*c + 5*d == curvature, name + " curvature")
        require(16*curvature + 48*energy == 32*d - 16*b, name + " invariant")
        if name == "stationary_inflection":
            require(6*c + 11*d == 4, name + " cubic derivative")
    jordan_log_from_y = Fraction(1, 2)
    direct_einstein_log_from_y = Fraction(3, 2)
    running_counterterm_log_from_y = -1
    require(direct_einstein_log_from_y + running_counterterm_log_from_y == jordan_log_from_y,
            "fixed-scale frame matching")
    return {
        "annihilator_coefficients": [constant for constant, _ in images],
        "matching_log_slopes_in_units_of_K": ["1/2", "3/2", "-1"],
        "witnesses_y_equal_one": {
            name: dict(zip(("A", "B", "C", "D", "V", "V_yy"), map(str, values)))
            for name, values in witnesses.items()
        },
    }


def half_contracted_square(entries):
    matrix = [[0] * 4 for _ in range(4)]
    for (i, j), value in entries.items():
        matrix[i][j] = value
        matrix[j][i] = -value
    # (I - J/5)^(-1) = I + J for the marked four-torus.
    return Fraction(sum(
        matrix[i][j] * matrix[k][ell] * (1 + (i == k)) * (1 + (j == ell))
        for i in range(4) for j in range(4) for k in range(4) for ell in range(4)
    ), 2)


def loop_to_flux():
    u = {(0, 1): 1}
    v = {(0, 2): 1, (0, 3): -1, (1, 2): 1, (1, 3): -1, (2, 3): 3}
    w = {pair: -value for pair, value in (u | v).items()}
    short, long, full = map(half_contracted_square, (u, v, w))
    require((short, long, full) == (3, 15, 18), "marked magnetic forms")
    weights = [66, 26, 17, 66, 66]
    magnetic_squares = [short, long, full, short, short]
    weighted_sum = sum(s * w for s, w in zip(magnetic_squares, weights))
    require(weighted_sum == 1290 and sum(magnetic_squares) == 42, "flux contractions")
    require(3*weights[0] - 5*weights[1] - 4*weights[2] == 0, "weighted shape stress")
    source_log = 15 * Fraction(29, 320)   # In units of 1/(sqrt(5)*pi**4).
    ratio = source_log / (2 * weighted_sum)
    require(ratio == Fraction(29, 55040), "weighted loop-to-flux coefficient")
    require(source_log / (2 * sum(magnetic_squares)) == Fraction(29, 1792),
            "unweighted loop-to-flux coefficient")
    threshold = pi**6 / float(ratio)
    cartan_weight = weights[0] + weights[2]
    return {
        "weighted_flux_square_sum": int(weighted_sum),
        "unweighted_flux_square_sum": int(sum(magnetic_squares)),
        "D_times_R0_to_four_approx": format(float(source_log)/(2*sqrt(5)*pi**4), ".15g"),
        "loop_to_flux_ratio_prefactor_times_pi_to_six": str(ratio),
        "radius_coupling_threshold_g8_squared_over_R_to_four_approx": format(threshold, ".12g"),
        "unit_charge_Cartan_weight": cartan_weight,
        "Cartan_tree_coupling_squared_at_threshold_approx": format(sqrt(5)*threshold/cartan_weight, ".12g"),
        "no_log_growing_mode_exponent_infimum_approx": format((sqrt(57)-3)/2, ".12g"),
    }


if __name__ == "__main__":
    import sys

    source_dir = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).parent
    check_sources(source_dir)
    output = {"source_commit": PIN, "source_sha256": SOURCE_DIGESTS}
    output.update(curvature_checks())
    output.update(loop_to_flux())
    print(json.dumps(output, indent=2, sort_keys=True))
