"""Certify real Wilson-mass crossings for two imposed fluxes on the same 3^4 box."""
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, product
from pathlib import Path
import json

# The pinned replay sets the numerical libraries to one thread before import.
if not __debug__:
    raise SystemExit("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
BASELINE = "ch39-grounded-overlap-unit-flux"
BASELINE_SHA256 = "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c"
assert sha256((HERE / (BASELINE + ".py")).read_bytes()).hexdigest() == BASELINE_SHA256
baseline = import_module(BASELINE)

import numpy as np
from flint import acb, acb_mat, arb, ctx

BRACKET_RADIUS = Fraction(1, 10**8)
CROSSING_CENTERS = {
    1: ("0.64948829", "2.31697500", "2.33411482", "3.98728748", "3.99651251",
        "4.00422085", "4.00565753", "5.66220584", "5.66283244", "5.69483140",
        "7.34358726"),
    3: ("1.26794919", "1.57600792", "2.08823629", "2.81368749", "3.00000000",
        "3.30805873", "3.32591587", "4.45426170", "4.73205081", "5.05796668",
        "5.17971290"),
}


def diagonal_matrix(values):
    result = acb_mat(len(values), len(values))
    for i, value in enumerate(values):
        result[i, i] = value
    return result


def as_dyadics(matrix):
    return acb_mat(*matrix.shape, [baseline.exact_complex(z) for z in matrix.flat])


def midpoint(matrix):
    return np.array([[complex(float(z.real.mid()), float(z.imag.mid())) for z in row]
                     for row in matrix.tolist()])


def unit_flux_kernel():
    gamma5, kernels = baseline.magnetic_kernel(3)
    return gamma5, kernels[1] + gamma5


def higher_flux_kernel():
    """Build the common 36-dimensional block after Fourier transformation."""
    side, flux, order = 3, 3, 9
    for site in product(range(side), repeat=4):
        for a, b in combinations(range(4), 2):
            power = (baseline.link_power(site, a, side)
                     + baseline.link_power(baseline.step(site, a, 1, side), b, side)
                     - baseline.link_power(baseline.step(site, b, 1, side), a, side)
                     - baseline.link_power(site, b, side))
            assert flux * power % order == flux * int((a, b) in ((0, 1), (2, 3)))
        for direction in (1, 3):
            assert flux * baseline.link_power(site, direction, side) % order == 0

    gamma, gamma5 = baseline.spin_matrices()
    sites = list(product(range(side), repeat=2))
    root = acb(0, 2 * arb.pi() / side).exp()
    unit = np.eye(4)
    chirality = as_dyadics(np.kron(gamma5, np.eye(len(sites))))
    kernel = 4 * chirality
    for direction, g in enumerate(gamma):
        spin = gamma5 @ (g - unit) / 2
        for i, site in enumerate(sites):
            coordinate = direction // 2
            target = baseline.step(site, coordinate, 1, side) if direction % 2 else site
            j = sites.index(target)
            phase = acb(1) if direction % 2 else root ** ((-site[coordinate]) % side)
            for a, b in product(range(4), repeat=2):
                row, col = a * len(sites) + i, b * len(sites) + j
                hopping = baseline.exact_complex(spin[a, b]) * phase
                kernel[row, col] += hopping
                kernel[col, row] += hopping.conjugate()
    return chirality, kernel


def validate_crossing_brackets(chirality, kernel, brackets):
    """Use a certified approximate similarity to count every real Wilson root."""
    wilson = chirality * kernel
    values, vectors = np.linalg.eig(midpoint(wilson))
    x = as_dyadics(vectors)
    y = as_dyadics(np.linalg.inv(vectors))
    diag = diagonal_matrix([baseline.exact_complex(z) for z in values])
    size = len(values)
    baseline.certify_row_norm(y * x - diagonal_matrix([1] * size), baseline.ERROR)
    baseline.certify_row_norm(y * (wilson * x - x * diag), baseline.ERROR)

    # Each Gershgorin disc lies in a square of this radius about its dyadic center.
    radius = 2 * baseline.ERROR
    counts = [0] * len(brackets)
    above = below = 0
    for value in values:
        real, imag = Fraction(float(value.real)), Fraction(float(value.imag))
        if imag > 3 * radius:
            above += 1
        elif imag < -3 * radius:
            below += 1
        else:
            assert abs(imag) <= radius
            hits = [i for i, (lo, hi) in enumerate(brackets)
                    if lo < real - radius and real + radius < hi]
            assert len(hits) == 1
            counts[hits[0]] += 1
    assert above == below and all(counts)
    assert all(a[1] < b[0] for a, b in zip(brackets, brackets[1:]))
    return counts, above, below


def inertia_at(chirality, kernel, mass, lower=None, upper=None):
    # All mass inputs below are finite decimal rationals. Arb encloses them.
    exact_mass = arb(baseline.fmpq(mass.numerator, mass.denominator))
    inertia, _, _ = baseline.validated_congruence(kernel - exact_mass * chirality)
    if lower is None:
        return inertia(Fraction(0))
    return baseline.inertia_certificate(inertia, Fraction(lower), Fraction(upper))


def product_inertia(plus, minus, plus_copies, minus_copies):
    return {sign: plus_copies * plus[sign] + minus_copies * minus[sign]
            for sign in ("positive", "negative", "zero")}


def overlap_index(inertia):
    return (inertia["negative"] - inertia["positive"]) // 2


def certify_flux(flux, matrices, multiplicity, ranks, gaps):
    chirality, kernel = matrices()
    brackets = [(Fraction(center) - BRACKET_RADIUS, Fraction(center) + BRACKET_RADIUS)
                for center in CROSSING_CENTERS[flux]]
    root_counts, above, below = validate_crossing_brackets(chirality, kernel, brackets)
    samples = [brackets[0][0] - 1]
    samples += [(a[1] + b[0]) / 2 for a, b in zip(brackets, brackets[1:])]
    samples.append(brackets[-1][1] + 1)
    inertias = [inertia_at(chirality, kernel, cutoff) for cutoff in samples]
    jumps = [right["negative"] - left["negative"]
             for left, right in zip(inertias, inertias[1:])]
    # Saturation proves all near-real eigenvalues are real and all nullities
    # within a bracket contribute with the same sign to the index change.
    assert all(abs(jump) == count for jump, count in zip(jumps, root_counts))

    plus = inertia_at(chirality, kernel, Fraction(1), *gaps[0])
    minus = inertia_at(chirality, kernel, Fraction(-1), *gaps[1])
    assert minus["inertia"]["positive"] == minus["inertia"]["negative"]
    plus_full = product_inertia(plus["inertia"], minus["inertia"], multiplicity, 0)
    minus_full = product_inertia(plus["inertia"], minus["inertia"], 0, multiplicity)
    shell = product_inertia(plus_full, minus_full, ranks[1], ranks[-1])
    assert Fraction(gaps[0][1]) < Fraction(gaps[1][0])
    return {
        "flux_k12_k34": [flux, flux],
        "oriented_plaquette_angle_over_2pi": str(Fraction(flux, 9)),
        "external_c1_square_over_2": flux**2,
        "magnetic_block_dimension": chirality.nrows(),
        "magnetic_block_multiplicity": multiplicity,
        "at_fixed_arithmetic_mass": {
            "plus_one_magnetic_block": plus,
            "minus_one_magnetic_block": minus,
            "plus_one_single_charge_copy": plus_full,
            "minus_one_single_charge_copy": minus_full,
            "single_charge_copy_index_at_plus_one": overlap_index(plus_full),
            "grounded_shell_inertia": shell,
            "grounded_shell_index": overlap_index(shell),
            "grounded_shell_gap_open_interval": plus["minimum_absolute_H_eigenvalue_open_interval"],
        },
        "mass_dependence": {
            "strict_bracket_radius_about_each_center": str(BRACKET_RADIUS),
            "real_roots": [
                {"center": center, "algebraic_multiplicity_in_bracket": count,
                 "negative_inertia_jump_per_magnetic_block": jump}
                for center, count, jump in zip(CROSSING_CENTERS[flux], root_counts, jumps)
            ],
            "nonreal_roots": {"upper_half_plane": above, "lower_half_plane": below},
            "samples_in_unbounded_and_intermediate_gaps": [str(cutoff) for cutoff in samples],
            "negative_inertia_per_magnetic_block_in_gaps": [n["negative"] for n in inertias],
            "single_charge_copy_index_in_gaps": [multiplicity * overlap_index(n) for n in inertias],
            "grounded_shell_index_in_gaps_with_heavy_mass_fixed_at_minus_one": [
                ranks[1] * multiplicity * overlap_index(n) for n in inertias
            ],
        },
    }


def main():
    ctx.prec = 96
    ranks = baseline.arithmetic_mass(HERE / baseline.INPUT)
    result = {
        "grounded_arithmetic_mass_ranks": ranks,
        "inertia_order_in_prose": ["positive", "negative", "zero"],
        "chirality_and_index": "Gamma = gamma_1 gamma_2 gamma_3 gamma_4, index = (negative - positive)/2",
        "arb_precision_bits": ctx.prec,
        "strict_certificate_row_norm_bound": str(baseline.ERROR),
        "backgrounds": [
            certify_flux(1, unit_flux_kernel, 1, ranks,
                         (("0.3455097810", "0.3455097812"), ("1.6428631757", "1.6428631760"))),
            certify_flux(3, higher_flux_kernel, 9, ranks,
                         (("0.2679491923", "0.2679491926"), ("2.2679491923", "2.2679491926"))),
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
