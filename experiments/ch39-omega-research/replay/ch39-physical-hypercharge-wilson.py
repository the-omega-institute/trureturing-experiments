"""Certify the five Standard Model hypercharge indices in the fixed 3^4 fixture."""

from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
BASELINE = "ch39-grounded-overlap-unit-flux"
BASELINE_PIN = "62e30244895b3e3d5a04ec6eebbad3d065386436"
BASELINE_DIGEST = "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c"
assert sha256((HERE / (BASELINE + ".py")).read_bytes()).hexdigest() == BASELINE_DIGEST
# The pinned module limits numerical libraries to one thread before importing.
baseline = import_module(BASELINE)

import numpy as np
from flint import acb, acb_mat, arb, ctx

SIDE = 3
ORDER = SIDE**2
PLANES = ((0, 1), (2, 3))
CHARGES = (
    ("Q", "3", "2", 6, 1),
    ("u^c", "anti-3", "1", 3, -4),
    ("d^c", "anti-3", "1", 3, 2),
    ("L", "1", "2", 2, -3),
    ("e^c", "1", "1", 1, 6),
)


def check_links(charge):
    """Verify the plaquettes and central powers for the actual seam links."""
    dimension = ORDER // gcd(charge, ORDER)
    for site in product(range(SIDE), repeat=4):
        for a, b in combinations(range(4), 2):
            power = (baseline.link_power(site, a, SIDE)
                     + baseline.link_power(baseline.step(site, a, 1, SIDE), b, SIDE)
                     - baseline.link_power(baseline.step(site, b, 1, SIDE), a, SIDE)
                     - baseline.link_power(site, b, SIDE))
            assert charge * power % ORDER == charge * int((a, b) in PLANES) % ORDER

        for direction in range(4):
            winding_power = 0
            neighbor = site
            for _ in range(dimension):
                winding_power += baseline.link_power(neighbor, direction, SIDE)
                neighbor = baseline.step(neighbor, direction, 1, SIDE)
            assert neighbor == site and charge * winding_power % ORDER == 0

    origin = (0,) * 4
    for direction in range(4):
        loop_power = sum(baseline.link_power(baseline.step(origin, direction, j, SIDE),
                                            direction, SIDE) for j in range(SIDE))
        assert loop_power == 0


def clock_phases(charge):
    period = ORDER // gcd(charge, ORDER)
    return [acb(1)] + [acb(0, 2 * arb.pi() * (charge * j % ORDER) / ORDER).exp()
                       for j in range(1, period)]


def plane_bound(charge, upper):
    """Certify an upper bound on the top zero-toron Harper eigenvalue."""
    phases = clock_phases(charge)
    period = len(phases)
    matrix = acb_mat(period, period)
    for j, phase in enumerate(phases):
        matrix[j, j] = phase.real
        neighbor = (j + 1) % period
        matrix[j, neighbor] = matrix[neighbor, j] = acb(1) / 2
    inertia, _, _ = baseline.validated_congruence(matrix)
    assert inertia(upper) == {"positive": 0, "negative": period, "zero": 0}
    # The odd-dimensional determinant identity extends the bound to all torons.
    return {
        "plane_Harper_dimension": period,
        "top_plane_eigenvalue_strict_upper_bound_all_torons": str(upper),
        "Wilson_gap_strict_lower_bound_at_mass_plus_one_all_torons": str(3 - 2 * upper),
    }


def clock_kernel(charge):
    """Build one common block of the two Weyl pairs with central powers I."""
    phases = clock_phases(charge)
    period = len(phases)
    coordinates = list(product(range(period), repeat=2))
    positions = {coordinate: i for i, coordinate in enumerate(coordinates)}
    volume = len(coordinates)
    dim = 4 * volume
    gamma, gamma5 = baseline.spin_matrices()
    chirality = acb_mat(dim, dim, [baseline.exact_complex(z)
                                   for z in np.kron(gamma5, np.eye(volume)).flat])
    hopping = acb_mat(dim, dim)
    for direction, spin in enumerate(gamma):
        forward = gamma5 @ (spin - np.eye(4)) / 2
        axis = direction // 2
        for i, coordinate in enumerate(coordinates):
            if direction % 2 == 0:
                j = i
                phase = phases[coordinate[axis]]
            else:
                j = positions[baseline.step(coordinate, axis, 1, period)]
                phase = acb(1)
            for a, b in product(range(4), repeat=2):
                row, col = a * volume + j, b * volume + i
                coefficient = baseline.exact_complex(forward[a, b]) * phase
                hopping[row, col] += coefficient
                hopping[col, row] += coefficient.conjugate()
    return chirality, hopping


def gap_bracket(diagonal):
    """Propose a rational gap bracket for the interval inertia checks."""
    scale = 100_000_000
    gap = min(map(abs, diagonal))
    center = round(scale * gap)
    return Fraction(center - 1, scale), Fraction(center + 1, scale)


def scale_inertia(inertia, copies):
    return {key: copies * value for key, value in inertia.items()}


def certify_charge(charge):
    chirality, hopping = clock_kernel(charge)
    copies = SIDE**4 * 4 // chirality.nrows()
    by_mass = {}
    for mass in (1, -1):
        inertia, diagonal, vectors = baseline.validated_congruence((4 - mass) * chirality + hopping)
        certificate = baseline.inertia_certificate(inertia, *gap_bracket(diagonal))
        by_mass[mass] = {
            "block_certificate": certificate,
            "full_lattice_inertia": scale_inertia(certificate["inertia"], copies),
            "full_lattice_index": copies * certificate["index_nplus_minus_nminus"],
        }
        if charge == mass == 1:
            by_mass[mass]["overlap_nullity_certificate"] = baseline.overlap_zero_mode_bound(
                chirality, diagonal, vectors
            )
    return {
        "block_dimension": chirality.nrows(),
        "block_copies": copies,
        "at_mass": by_mass,
    }


def principal_residue(charge):
    return (charge + ORDER // 2) % ORDER - ORDER // 2


def main():
    ctx.prec = 96
    ctx.threads = 1
    ranks = baseline.arithmetic_mass(HERE / baseline.INPUT)
    assert ranks == {1: 3, -1: 15}
    residues = {abs(principal_residue(q)) for _, _, _, _, q in CHARGES}
    for charge in sorted(residues | {q for _, _, _, _, q in CHARGES}):
        check_links(charge)
    kernels = {charge: certify_charge(charge) for charge in sorted(residues)}
    assert [kernels[q]["at_mass"][1]["full_lattice_index"] for q in (1, 2, 3, 4)] == [
        -1, 0, 0, 0,
    ]
    assert all(value["at_mass"][-1]["full_lattice_index"] == 0 for value in kernels.values())
    upper_bounds = {2: Fraction(29, 20), 3: Fraction(7, 5), 4: Fraction(27, 20)}
    toron_bounds = {charge: plane_bound(charge, upper) for charge, upper in upper_bounds.items()}

    representations = []
    for name, color, weak, dim, charge in CHARGES:
        principal = principal_residue(charge)
        mass = kernels[abs(principal)]["at_mass"]
        inertia = {sign: sum(ranks[m] * mass[m]["full_lattice_inertia"][sign] for m in ranks)
                   for sign in ("positive", "negative", "zero")}
        index = sum(ranks[m] * mass[m]["full_lattice_index"] for m in ranks)
        representations.append({
            "field": name,
            "SU3_rep": color,
            "SU2_rep": weak,
            "gauge_dimension": dim,
            "integer_hypercharge": charge,
            "charge_mod_9": charge % ORDER,
            "principal_residue_and_geometric_flux_per_plane": principal,
            "continuum_chern_character_integral_per_gauge_component": charge**2,
            "continuum_index_in_Gamma_convention_per_gauge_component": -charge**2,
            "finite_index_per_gauge_component_at_mass": {
                m: mass[m]["full_lattice_index"] for m in ranks
            },
            "grounded_shell_index_per_gauge_component": index,
            "grounded_shell_index_for_whole_representation": dim * index,
            "grounded_shell_overlap_zero_modes_per_gauge_component": {
                "positive_chirality": 0, "negative_chirality": -index,
            },
            "grounded_shell_H_inertia_for_whole_representation": scale_inertia(inertia, dim),
        })
    traces = {
        "physical_sum_dim_times_q": sum(dim * q for _, _, _, dim, q in CHARGES),
        "physical_sum_dim_times_q_cubed": sum(dim * q**3 for _, _, _, dim, q in CHARGES),
        "index_weighted_hypercharge_trace_one_wilson_copy": sum(
            row["gauge_dimension"] * row["integer_hypercharge"]
            * row["finite_index_per_gauge_component_at_mass"][1] for row in representations
        ),
        "index_weighted_hypercharge_trace_grounded_shell": sum(
            row["integer_hypercharge"] * row["grounded_shell_index_for_whole_representation"]
            for row in representations
        ),
    }
    assert list(traces.values()) == [0, 0, -6, -18]
    print(json.dumps({
        "fixed_hypotheses": {
            "periodic_side": SIDE,
            "external_unit_charge_flux_k12_k34": [1, 1],
            "base_cycle_holonomies_at_origin": [1, 1, 1, 1],
            "spin_boundary": "periodic",
            "nonabelian_transports": "identity",
            "wilson_r": 1,
            "lattice_spacing": 1,
            "grounded_shell_mass_ranks": ranks,
            "charge_embedding": "q=6Y in the all-left-handed Standard Model convention",
        },
        "pinned_baseline": {
            "commit": BASELINE_PIN,
            "source_sha256": BASELINE_DIGEST,
            "grounded_shell_input_commit": baseline.PIN,
            "grounded_shell_input_sha256": baseline.INPUT_SHA256,
        },
        "arb_precision_bits": ctx.prec,
        "strict_congruence_row_norm_bound": str(baseline.ERROR),
        "chirality_and_index": "Gamma=gamma1 gamma2 gamma3 gamma4, index=(negative-positive)/2",
        "kernel_certificates_by_absolute_principal_residue": kernels,
        "all_toron_bounds_by_absolute_principal_residue": toron_bounds,
        "representations": representations,
        "charge_traces": traces,
    }, indent=2))


if __name__ == "__main__":
    main()
