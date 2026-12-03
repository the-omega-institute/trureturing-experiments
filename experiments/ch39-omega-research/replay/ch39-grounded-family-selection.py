"""Exact grounded Behrend shell, family capacity, and CKM symmetry bounds."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import gcd, isqrt
from pathlib import Path
import sys


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, column)) for column in columns] for row in a]


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def polynomial(matrix, coefficients):
    size = len(matrix)
    value = [[0] * size for _ in range(size)]
    for coefficient in reversed(coefficients):
        value = multiply(matrix, value)
        for i in range(size):
            value[i][i] += coefficient
    return value


def characteristic(matrix):
    # Faddeev-LeVerrier, coefficients in ascending order.
    value = identity(len(matrix))
    coefficients = [1]
    for degree in range(1, len(matrix) + 1):
        value = multiply(matrix, value)
        coefficient, residual = divmod(-trace(value), degree)
        assert residual == 0
        coefficients.append(coefficient)
        for i in range(len(matrix)):
            value[i][i] += coefficient
    assert all(not any(row) for row in value)
    return coefficients[::-1]


def image(site, permutation):
    return tuple(site[i] for i in permutation)


def shell():
    radius = 867
    pole = (17, 17, 17)
    shells = {}
    for site in product(range(isqrt(radius) + 1), repeat=3):
        if sum(value**2 for value in site) == radius:
            shells.setdefault(tuple(sorted(site)), []).append(site)
    assert {key: len(orbit) for key, orbit in shells.items()} == {
        (1, 5, 29): 6, (7, 17, 23): 6, (13, 13, 23): 3,
        (11, 11, 25): 3, (17, 17, 17): 1,
    }
    first, second = shells[(1, 5, 29)], shells[(13, 13, 23)]
    all_sites = first + second + sorted({site for orbit in shells.values() for site in orbit} - set(first + second))
    sites = [site for site in all_sites if site != pole]
    lengths = {(x, y): sum((a - b)**2 for a, b in zip(x, y))
               for x, y in product(all_sites, repeat=2) if x != y}
    edges = {edge: length for edge, length in lengths.items() if length <= 804}
    degree = Counter(x for x, _ in edges)
    assert len(edges) == 270 and degree[pole] == 18
    reached = {sites[0]}
    for _ in sites:
        reached |= {y for x, y in edges if x in reached and y != pole}
    assert reached == set(sites)
    laplacian = [[degree[x] if x == y else -int((x, y) in edges) for y in sites] for x in sites]
    return all_sites, sites, pole, edges, laplacian


def orbits(sites, permutations_of_coordinates):
    indices = {site: i for i, site in enumerate(sites)}
    return sorted({tuple(sorted({indices[image(site, p)] for p in permutations_of_coordinates}))
                   for site in sites})


def quotient(matrix, blocks):
    def row_sums(i):
        return [sum(matrix[i][j] for j in block) for block in blocks]

    result = [row_sums(block[0]) for block in blocks]
    assert all(row_sums(i) == row for block, row in zip(blocks, result) for i in block)
    return result


def primitive_column(matrix):
    size = len(matrix)
    column = next([matrix[i][j] for i in range(size)] for j in range(size)
                  if any(matrix[i][j] for i in range(size)))
    divisor = gcd(*column)
    return [value // divisor for value in column]


def berry_transport(x, y, pole, length):
    def dot(a, b):
        return sum(i * j for i, j in zip(a, b))

    oriented = sum(pole[i] * (x[(i+1) % 3] * y[(i+2) % 3]
                              - x[(i+2) % 3] * y[(i+1) % 3]) for i in range(3))
    sign = -1 if length == 200 else 1
    return (sign * 867 * (867 + dot(pole, x) + dot(x, y) + dot(y, pole)),
            -sign * 17 * oriented)


def reflection_data(all_sites, pole, edges, mirror):
    for (x, y), length in edges.items():
        real, imaginary = berry_transport(x, y, pole, length)
        assert edges[image(x, mirror), image(y, mirror)] == length
        assert berry_transport(image(x, mirror), image(y, mirror), pole, length) == (real, -imaginary)
        if length in (724, 804):
            assert (all_sites.index(x) < all_sites.index(y)) == (
                all_sites.index(image(x, mirror)) < all_sites.index(image(y, mirror)))
        if x == pole or y == pole:
            assert imaginary == 0 and real > 0 and length not in (724, 804)

    witnesses = {}
    for length in (724, 804):
        x, y = next((x, y) for x, y in edges if edges[x, y] == length
                    and all_sites.index(x) < all_sites.index(y))
        a, b = berry_transport(x, y, pole, length)
        ratio_trace = Fraction(2 * (a*a - 3*b*b), a*a + 3*b*b)
        assert ratio_trace.denominator > 1
        witnesses[str(length)] = {
            "triangle": [pole, x, y, pole],
            "berry_ratio_trace": str(ratio_trace),
        }

    # Nontrivial distinct quadratic characters isolate the three arc phases.
    chords = (244, 724, 804)
    real_parts = [867 - d//2 for d in chords]
    radicands = [867**2 - a*a for a in real_parts]
    assert all(Fraction(2*a, 867).denominator > 1 for a in real_parts)
    assert all(isqrt(a)**2 != a for a in radicands)
    assert all(isqrt(a*b)**2 != a*b for a, b in combinations(radicands, 2))
    return {"star_degree": 18, "clock_triangle_witnesses": witnesses,
            "arc_phase_radicands": dict(zip(map(str, chords), radicands))}


def triality(capacities):
    # Locked 5-bar weak slots have A-weight 0. Locked 10 color-weak
    # slots have B-weight 1. External z inverse subtracts one from both.
    lepton = (0 - 1) % 3
    colored_quark = (1 - 1) % 3
    exponent = 3 * colored_quark + lepton
    assert exponent == 2
    admissible = {sector: [n for n in range(1, cap + 1) if exponent * n % 3 == 0]
                  for sector, cap in capacities.items()}
    return {"unit_instanton_exponent_per_family": exponent,
            "capacity": capacities, "positive_mixed_anomaly_free_counts": admissible}


def ckm_bounds(box):
    angles = [(Fraction(lo), Fraction(hi)) for lo, hi in box]

    def sin_lower(x):
        return x - x**3/6 + x**5/120 - x**7/5040

    def cos_lower(x):
        return 1 - x*x/2

    (x, x_max), (y, y_max), (z, z_max), (delta, delta_max) = angles
    assert 0 < x <= x_max < 1 and 0 < y <= y_max < 1 and 0 < z <= z_max < 1
    assert 0 < delta <= delta_max < Fraction(6, 5)
    assert all(cos_lower(hi) > 0 for _, hi in angles)
    # PDG parameterization. Every entry except V_tb has modulus below .98.
    c12_upper = 1 - x*x/2 + x**4/24
    off_diagonal_upper = max(x_max + y_max*z_max, y_max + x_max*z_max, z_max)
    assert max(c12_upper + x_max*y_max*z_max, off_diagonal_upper) < Fraction("0.98")
    assert cos_lower(y_max) * cos_lower(z_max) > Fraction("0.99")
    deficit_squared = sin_lower(y)**2 * cos_lower(z_max)**2 + sin_lower(z)**2
    j_lower = (sin_lower(x) * cos_lower(x_max) * sin_lower(y) * cos_lower(y_max)
               * sin_lower(z) * cos_lower(z_max)**2 * sin_lower(delta))
    assert deficit_squared > Fraction("0.04247")**2
    assert j_lower > Fraction("0.0000305")
    return {
        "reference_box_radians": dict(zip(("theta12", "theta23", "theta13", "delta"), box)),
        "largest_CKM_entry": "V_tb",
        "cross_block_column_norm_strict_lower_bound": "0.04247",
        "unitary_odd_Gram_norm_over_minimum_gap_strict_lower_bound": "0.021235",
        "J_strict_lower_bound": "0.0000305",
        "antiunitary_odd_Gram_norm_over_minimum_gap_strict_lower_bound": "0.000007625",
    }


PINS = {
    "ch39-grounded-free-overlap.json": (
        "c2391d0190a1906d4eb4cbf1a5e62872e6cff580",
        "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
    ),
    "ch39-grounded-triplet-cp.json": (
        "22dfb2e3a1553b338723d3cb5733745eda4dd248",
        "37069a835a1a9b6b78504c4edceb52eeb33f51303012b1f89045869e31722fa9",
    ),
    "ch39-positive-prime-ckm-box.md": (
        "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "86066654c420e376a2effb426c37803d0d12f4f71e171601f762029712b2e714",
    ),
}


def reproduce(input_directory):
    raw = {}
    for name, (_, digest) in PINS.items():
        payload = (input_directory / name).read_bytes()
        if sha256(payload).hexdigest() != digest:
            raise ValueError(f"Pinned source SHA-256 mismatch for {name}")
        raw[name] = payload
    overlap = json.loads(raw["ch39-grounded-free-overlap.json"])["shell"]
    previous_cp = json.loads(raw["ch39-grounded-triplet-cp.json"])
    box = [("0.22622", "0.22786"), ("0.04233", "0.04317"),
           ("0.00369", "0.00385"), ("1.116", "1.162")]
    for low, high in box:
        assert f"[{low}, {high}]" in raw["ch39-positive-prime-ckm-box.md"].decode()

    all_sites, sites, pole, edges, laplacian = shell()
    assert [list(site) for site in sites] == overlap["grounded_site_order"]
    assert [list(site) for site in all_sites] == previous_cp["sites"]
    cycle, inverse, mirror = (1, 2, 0), (2, 0, 1), (0, 2, 1)
    symmetric_orbits = orbits(sites, tuple(permutations(range(3))))
    cyclic_orbits = orbits(sites, ((0, 1, 2), cycle, inverse))
    assert sorted(map(len, symmetric_orbits)) == [3, 3, 6, 6]
    assert list(map(len, cyclic_orbits)) == [3] * 6
    symmetric = quotient(laplacian, symmetric_orbits)
    cyclic = quotient(laplacian, cyclic_orbits)
    assert characteristic(symmetric) == [3629, -4352, 770, -48, 1]
    assert characteristic(cyclic) == [678623, -915436, 269475, -34888, 2301, -76, 1]
    assert all(sum(row) == 1 for row in laplacian)
    full_coefficients = characteristic(laplacian)
    annihilator = previous_cp["neutral_annihilator_low_to_high"]
    assert all(not any(row) for row in polynomial(laplacian, annihilator))

    windows = overlap["retained_ground_to_target_windows"]
    assert overlap["windows"] == 36 and overlap["finite_height"] == 2**23
    assert overlap["positive_zero_count"] == 17495678
    assert set(windows) == {"11", "17", "19"}
    threshold = Fraction(overlap["absolute_threshold"], Fraction(overlap["correction_interval_endpoint_units"]))
    prime_lines = {}
    for p in sorted(map(int, windows)):
        a, b = divmod(annihilator[0], -p)
        assert b == 0
        factor = [a]
        for coefficient in annihilator[1:-1]:
            a, b = divmod(coefficient - a, -p)
            assert b == 0
            factor.append(a)
        assert factor[-1] == 1
        numerator = polynomial(laplacian, factor)
        denominator = sum(coefficient * p**i for i, coefficient in enumerate(factor))
        if denominator < 0:
            numerator, denominator = [[-x for x in row] for row in numerator], -denominator
        assert denominator != 0
        characters = [Fraction(sum(numerator[i][sites.index(image(site, perm))]
                                   for i, site in enumerate(sites)), denominator)
                      for perm in ((0, 1, 2), mirror, cycle)]
        assert characters == previous_cp["triplet_characters"][str(p)]["S3_character_id_swap_cycle"]

        projector_on_cycle = [[sum(numerator[i][sites.index(image(site, perm))]
                                   for perm in ((0, 1, 2), cycle, inverse))
                               for site in sites] for i in range(len(sites))]
        vector = primitive_column(projector_on_cycle)
        witness = windows[str(p)]
        expected = witness["fixed_line_vector"]
        assert vector in (expected, [-v for v in expected])
        assert sum(v*v for v in vector) == witness["fixed_line_vector_norm_squared"]
        assert [row[0] for row in multiply(laplacian, [[v] for v in vector])] == [p*v for v in vector]
        assert [vector[sites.index(image(site, cycle))] for site in sites] == vector
        parity = 1 if p == 19 else -1
        assert [vector[sites.index(image(site, mirror))] for site in sites] == [parity*v for v in vector]
        assert min(witness["corrected_interval"]) > threshold
        prime_lines[str(p)] = {
            "integer_vector": expected, "transposition_eigenvalue": parity,
            "norm_squared": witness["fixed_line_vector_norm_squared"],
            "corrected_source_interval_1e_minus_12": witness["corrected_interval"],
        }
    assert all(prime_lines["19"]["integer_vector"])
    assert all(len({prime_lines["19"]["integer_vector"][i] for i in orbit}) == 1
               for orbit in symmetric_orbits)
    dimensions = {
        "untwisted_S3": len(symmetric_orbits), "untwisted_S3_without_ground": len(symmetric_orbits)-1,
        "untwisted_C3": len(cyclic_orbits), "untwisted_C3_without_ground": len(cyclic_orbits)-1,
        "whole_grounded_shell": len(sites), "prime_carrier": len(prime_lines),
        "prime_carrier_S3_fixed": sum(line["transposition_eigenvalue"] == 1 for line in prime_lines.values()),
        "prime_carrier_global_sign_twist_fixed": sum(line["transposition_eigenvalue"] == -1 for line in prime_lines.values()),
    }
    prime_square_trace = sum(p*p for p in map(int, prime_lines))
    alternative_square_trace = trace(multiply(symmetric, symmetric)) - 1
    assert (prime_square_trace, alternative_square_trace) == (771, 763)
    assert sum(map(int, prime_lines)) == trace(symmetric) - 1 == 47
    return {
        "input_pins": {name: {"commit": commit, "sha256": digest} for name, (commit, digest) in PINS.items()},
        "sites": sites, "S3_orbits": symmetric_orbits, "C3_orbits": cyclic_orbits,
        "grounded_characteristic_coefficients_ascending": full_coefficients,
        "S3_orbit_matrix": symmetric, "C3_orbit_matrix": cyclic,
        "S3_characteristic_coefficients_ascending": characteristic(symmetric),
        "C3_characteristic_coefficients_ascending": characteristic(cyclic),
        "ground_line_eigenvalue": 1, "prime_lines": prime_lines,
        "triality": triality(dimensions),
        "reflection": reflection_data(all_sites, pole, edges, mirror),
        "non_ground_S3_invariant_alternative": {
            "eigenvalues": ["14-sqrt(5)", "14+sqrt(5)", "19"],
            "retained_prime_line_ranks_at_11_17_19": [0, 0, 1],
            "trace_B_both": 47,
            "trace_B_squared_prime": prime_square_trace,
            "trace_B_squared_alternative": alternative_square_trace,
        },
        "CKM": ckm_bounds(box),
    }


if __name__ == "__main__":
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit("Usage with assertions enabled: python3 ch39-grounded-family-selection.py PIN_DIRECTORY")
    print(json.dumps(reproduce(Path(sys.argv[1])), indent=2, ensure_ascii=False, allow_nan=False))
