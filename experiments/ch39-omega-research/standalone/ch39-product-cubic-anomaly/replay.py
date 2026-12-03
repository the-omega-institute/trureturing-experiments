"""Compute perturbative cubic traces and combine them with the pinned shell census."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def fundamental_weights(rank):
    # Eliminate the last diagonal entry using tracelessness.
    basis = [tuple(int(i == j) for j in range(rank - 1)) for i in range(rank - 1)]
    return basis + [(-1,) * (rank - 1)]


def exterior_square(weights):
    return [tuple(a + b for a, b in zip(first, second))
            for first, second in combinations(weights, 2)]


def cubic_trace(weights):
    coefficients = Counter()
    for weight in weights:
        for i, j, k in product(range(len(weight)), repeat=3):
            coefficients[tuple(sorted((i, j, k)))] += weight[i] * weight[j] * weight[k]
    return {powers: value for powers, value in coefficients.items() if value}


def cubic_value(weights, coordinate):
    return sum(sum(a * b for a, b in zip(weight, coordinate))**3 for weight in weights)


def source(path, digest):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, f"source certificate mismatch: {path}")
    return json.loads(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_directory", type=Path)
    directory = parser.parse_args().source_directory
    first_zero = source(
        directory / "ch39-baryon-selects-character.json",
        "c0a6300fdf8ab9138d5e13b18fb9c14a0479e08dd4ce5e3c71fac719fac57c16",
    )
    heavy = source(
        directory / "ch39-geometric-baryon-triality.json",
        "1dea5a7289a22af8c7f009c6e0853ba543b58c8eb2b13dd914034e7fb24c2265",
    )
    blocks = first_zero["cubic"]["characters"]
    residues = [block["geometric_residue"] for block in blocks]
    require(residues == [0, 1, 2], "rotation characters")
    require(all(block["dimension"] == 6 and block["det_ticks"][1] < 0 for block in blocks),
            "full-rank character blocks")
    by_character = [block["inertia_positive_negative_zero"][0] for block in blocks]
    full_count = sum(by_character)
    require(by_character == [3, 3, 3], "positive shell ranks")
    require(first_zero["first_zero"]["ordinal"] == 1, "first positive zeta zero")

    heavy_couplings = heavy["pointwise_couplings"]
    heavy_dets = heavy_couplings["heavy_family_determinants"]
    require(heavy_dets == [-675, 81000], "rank-three mass blocks")
    heavy_matrix = heavy_couplings["heavy_X_mass_rows_T_columns_S"]
    heavy_s, heavy_t = len(heavy_matrix[0]), len(heavy_matrix)
    require((heavy_s, heavy_t) == (3, 3), "fixed heavy census")

    five, ten = fundamental_weights(5), fundamental_weights(10)
    wedge_five = exterior_square(five)
    five_cubic, ten_cubic = cubic_trace(five), cubic_trace(ten)
    require(five_cubic and ten_cubic, "independent nonzero cubic trace generators")
    require(cubic_trace(wedge_five) == five_cubic, "exterior-square index")
    for weights, polynomial in [(five, five_cubic), (ten, ten_cubic)]:
        conjugates = [tuple(-x for x in weight) for weight in weights]
        require(cubic_trace(conjugates) == {k: -v for k, v in polynomial.items()},
                "conjugate cubic index")

    # (g, exterior_square(g)) makes both fundamental cubics equal.
    hypercharge = (-2, -2, -2, 3)
    hypercharge_cubic = cubic_value(five, hypercharge)
    require(hypercharge_cubic == cubic_value(wedge_five, hypercharge) == 30,
            "nonzero cubic test inside the actual locked subgroup")

    three = by_character[1]
    rows = []
    for n_psi, n_chi in [(three, three), (full_count, full_count), (three, full_count),
                        (full_count, three)]:
        a5, a10 = heavy_s - n_psi, n_chi - heavy_t
        rows.append({
            "N_psi_N_chi": [n_psi, n_chi],
            "UV_A5_A10": [a5, a10],
            "UV_separate_factor_cubic_traces_on_diag_1_1_minus2": [-6*a5, -6*a10],
            "diagonal_cubic_coefficient": a5 + a10,
            "locked_6Y_cubic_trace": hypercharge_cubic*(a5 + a10),
        })
    for weights in (five, ten):
        coordinate = (1, 1, -2) + (0,) * (len(weights) - 4)
        require(cubic_value(weights, coordinate) == -6, "separate-factor witness")

    # Three weak quark doublets and one lepton doublet per complete family.
    uniform_weak_phase_exponents = [(-4*n) % 3 for n in (three, full_count)]
    full_shell_exponent = (-4*sum(q*n for q, n in zip(residues, by_character))) % 3
    require(uniform_weak_phase_exponents == [0, 0] and full_shell_exponent == 0,
            "weak instanton does not eliminate nine")
    print(json.dumps({
        "first_zero_character_positive_ranks": by_character,
        "fixed_left_heavy_multiplicities_S_T": [heavy_s, heavy_t],
        "heavy_mass_block_determinants": heavy_dets,
        "sole_perturbatively_cubic_anomaly_free_signed_light_counts": [heavy_s, heavy_t],
        "checks": rows,
        "weak_instanton_phase_exponents_mod_3": {
            "uniform_r1_three_and_nine": uniform_weak_phase_exponents,
            "full_nine_with_actual_character_census": full_shell_exponent,
        },
    }, indent=2))


if __name__ == "__main__":
    main()
