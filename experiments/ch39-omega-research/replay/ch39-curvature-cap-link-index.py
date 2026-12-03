"""Replay the Gram, index, interpolation constants and reference links using integers and fractions."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path


DIMENSION = 4
PAIRS = tuple(combinations(range(DIMENSION), 2))
CORNERS = tuple(product((0, 1), repeat=DIMENSION))
G = tuple(
    tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(DIMENSION))
    for i in range(DIMENSION)
)
G_INV = tuple(
    tuple(1 + int(i == j) for j in range(DIMENSION))
    for i in range(DIMENSION)
)


def wedge_gram(metric, i, j, k, l):
    return metric[i][k] * metric[j][l] - metric[i][l] * metric[j][k]


def pfaffian(form):
    a, b, c, d, e, f = form
    return a * f - b * e + c * d


def gram_data(frame):
    assert all(
        sum(G[i][k] * G_INV[k][j] for k in range(DIMENSION)) == int(i == j)
        for i, j in product(range(DIMENSION), repeat=2)
    )
    # J has eigenvalues 4, 0, 0, 0.
    det_g = 1 - Fraction(DIMENSION, 5)
    assert det_g == Fraction(1, 5)
    cotangent_wedge = [
        [wedge_gram(G_INV, i, j, k, l) for k, l in PAIRS] for i, j in PAIRS
    ]
    assert tuple(map(sum, zip(*frame))) == (0,) * len(PAIRS)
    norm_squares, pfaffians, comass_squares = [], [], []
    for form in frame:
        norm_square = sum(
            form[i] * cotangent_wedge[i][j] * form[j]
            for i, j in product(range(len(PAIRS)), repeat=2)
        )
        pf = pfaffian(form)
        product_square = pf * pf / det_g
        candidates = {x for x in range(norm_square + 1) if x * (norm_square - x) == product_square}
        assert candidates
        norm_squares.append(norm_square)
        pfaffians.append(pf)
        comass_squares.append(max(candidates))

    assert norm_squares == [3, 15, 18, 3, 3]
    assert comass_squares == [3, 15, 15, 3, 3]
    assert pfaffians == [0, 0, 3, 0, 0]
    pair_area_squares = [wedge_gram(G, i, j, i, j) for i, j in PAIRS]
    assert pair_area_squares == [Fraction(3, 5)] * len(PAIRS)
    variance_factor_sq = Fraction(DIMENSION + 1, 32) * sum(pair_area_squares)
    assert variance_factor_sq == Fraction(9, 16)
    return {
        "coordinate_order": PAIRS,
        "G": [[str(value) for value in row] for row in G],
        "det_G": str(det_g),
        "G_inverse": G_INV,
        "cotangent_wedge_gram": cotangent_wedge,
        "turn_curvatures": frame,
        "two_form_norm_squared": norm_squares,
        "two_form_comass_squared": comass_squares,
        "pfaffians": pfaffians,
        "continuum_dirac_index": sum(pfaffians),
        "coordinate_unit_plaquette_area_squared": str(pair_area_squares[0]),
        "pair_cone_rms_coefficient_squared": str(variance_factor_sq),
    }


def weight(bits, position):
    value = Fraction(1)
    for bit, coordinate in zip(bits, position):
        value *= coordinate if bit else 1 - coordinate
    return value


def check_pair_moments(position):
    """Enumerate corner pairs to cross-check the closed moment formulas."""
    weights = {bits: weight(bits, position) for bits in CORNERS}
    assert sum(weights.values()) == 1
    second_hamming, second_area_bound = Fraction(0), Fraction(0)
    for (left, left_weight), (right, right_weight) in product(weights.items(), repeat=2):
        probability = left_weight * right_weight
        if not probability:
            continue
        flips = [j for j in range(DIMENSION) if left[j] != right[j]]
        second_hamming += probability * len(flips)**2
        for j in flips:
            offset = [
                (right[k] if k < j else left[k]) - position[k] for k in range(DIMENSION)
            ]
            wedge_sq = sum(
                offset[k] * offset[l] * wedge_gram(G, j, k, j, l)
                for k, l in product(range(DIMENSION), repeat=2)
            )
            second_area_bound += probability * len(flips) * wedge_sq / 4

    s = [coordinate * (1 - coordinate) for coordinate in position]
    p = [2 * value for value in s]
    assert second_hamming == sum(p) + 2 * sum(p[j] * p[k] for j, k in PAIRS)
    assert second_area_bound == sum(
        p[j] * wedge_gram(G, j, k, j, k) * s[k]
        * (2 - 2 * s[k] + sum(p[l] for l in range(DIMENSION) if l not in (j, k))) / 4
        for j, k in product(range(DIMENSION), repeat=2) if j != k
    )
    assert second_hamming <= 5 and second_area_bound <= Fraction(9, 16)
    return {
        "cell_position": list(map(str, position)),
        "expected_hamming_squared": str(second_hamming),
        "expected_hamming_times_sum_of_squared_triangle_areas_at_h_equal_1":
            str(second_area_bound),
    }


def reference_links(frame, subdivisions):
    """Specialize the pinned covering-space and seam formula to positive coordinate edges."""
    n = subdivisions
    modulus = n * n
    points = tuple(product(range(n), repeat=DIMENSION))
    tables = tuple(dict(zip(PAIRS, form)) for form in frame)

    def step(point, axis):
        return tuple((x + int(axis == j)) % n for j, x in enumerate(point))

    def positive_link(point, axis):
        end = step(point, axis)
        wraps = int(point[axis] == n - 1)
        return tuple(
            (
                sum(form[i, axis] * point[i] for i in range(axis))
                - wraps * n * sum(form[axis, j] * end[j] for j in range(axis + 1, DIMENSION))
            ) % modulus
            for form in tables
        )

    links = {(point, axis): positive_link(point, axis) for point in points for axis in range(DIMENSION)}
    for values in links.values():
        assert sum(values) % modulus == 0
    for point in points:
        for i, j in PAIRS:
            path = links[point, i], links[step(point, i), j], links[step(point, j), i], links[point, j]
            assert tuple((a + b - c - d) % modulus for a, b, c, d in zip(*path)) == tuple(
                form[i, j] % modulus for form in tables
            )
    for axis in range(DIMENSION):
        cycle = [
            links[tuple(x if j == axis else 0 for j in range(DIMENSION)), axis]
            for x in range(n)
        ]
        assert not any(sum(values) % modulus for values in zip(*cycle))
    return points, links


def main(include_links):
    model_file = Path(__file__).with_name("ch39-five-step-orientation-loop.py")
    model = run_path(str(model_file))
    frame = model["split_frame"](model["SHORT"], model["LONG"])
    metric = gram_data(frame)
    n = 5
    delta = Fraction(1, 1000)
    # sqrt(15) < 31/8, sqrt(5) < 9/4, and 3 < pi < 22/7.
    assert 15 < Fraction(31, 8)**2 and 5 < Fraction(9, 4)**2
    cap_upper = 2 * Fraction(22, 7) * Fraction(31, 8)
    # For delta <= 1, 2 arcsin(delta/2) <= 2 delta.
    rms_angle_upper = Fraction(9, 4) * 2 * delta + Fraction(3, 4) * 2 * cap_upper / n**2
    assert rms_angle_upper < Fraction(3, 2)
    points, links = reference_links(frame, n)
    summary = {
        "pinned_experiment": "d94ab855c99fab8971faa754b5e2d63636e21bea",
        "gram_and_index": metric,
        "pair_moment_examples": [
            check_pair_moments(tuple(map(Fraction, row)))
            for row in (
                (0, 0, 0, 0),
                ("1/2",) * 4,
                (0, "1/4", "1/2", 1),
                ("1/7", "5/8", "1/3", "9/10"),
            )
        ],
        "certificate": {
            "link_operator_norm_error": str(delta),
            "exact_reference_cap_radians_per_g_area": "2*pi*sqrt(15)",
            "each_cap_strict_rational_upper": str(cap_upper),
            "rms_angle_strict_rational_upper": str(rms_angle_upper),
            "rms_angle_suffices_below_pi_over_2": True,
            "subdivisions_per_axis": n,
            "vertices": len(points),
            "positive_coordinate_links": len(links),
            "coordinate_plaquettes_checked": len(points) * len(PAIRS),
            "principal_reference_cycles_checked": DIMENSION,
            "link_phase_denominator_turns": n**2,
            "link_fixture": "zero flat twist, n lexicographic, axis 1 through 4",
        },
    }
    if include_links:
        summary["link_phase_numerators_mod_n_squared"] = [
            [links[point, axis] for axis in range(DIMENSION)] for point in points
        ]
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--links", action="store_true", help="also emit all exact reference link numerators")
    main(parser.parse_args().links)
