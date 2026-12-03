"""Verify fixed-periodic-flux Wilson inertia using only two Weyl blocks."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
KERNEL_SOURCE = "ch39-grounded-overlap-unit-flux.py"
KERNEL_PIN = "62e30244895b3e3d5a04ec6eebbad3d065386436"
KERNEL_HASH = "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c"
REDUCTION_PIN = "c5fb1533735a99e6c6d852ad316b9996066c3cac"
FLUX = 3

if not __debug__:
    raise SystemExit("Run with assertions enabled")
kernel_source = HERE / KERNEL_SOURCE
assert sha256(kernel_source.read_bytes()).hexdigest() == KERNEL_HASH
# This source sets numerical libraries to one thread before importing them.
prior = runpy.run_path(str(kernel_source))

import numpy as np
from flint import acb, acb_mat, arb, ctx


def verify_plane(side):
    """Check the Weyl word and its powers as exact permutations with phases."""
    order = side**2 // gcd(FLUX, side**2)
    step, link_power = prior["step"], prior["link_power"]
    sites = list(product(range(side), repeat=2))
    for site in sites:
        along_a = step(site, 0, 1, side)
        along_b = step(site, 1, 1, side)
        assert step(along_a, 1, 1, side) == step(along_b, 0, 1, side)
        exponent = link_power(site, 0, side) + link_power(along_a, 1, side)
        exponent -= link_power(site, 1, side) + link_power(along_b, 0, side)
        assert (FLUX * (exponent - 1)) % side**2 == 0
        for axis in (0, 1):
            end, winding = site, 0
            for _ in range(order):
                winding += FLUX * link_power(end, axis, side)
                end = step(end, axis, 1, side)
            assert end == site and winding % side**2 == 0
    assert side**2 % order == 0
    return order, side**2 // order


def wilson_block(order):
    """Build Gamma and H_(+1) on spin times two irreducible Weyl pairs."""
    gamma, gamma5 = prior["spin_matrices"]()
    exact_complex = prior["exact_complex"]
    root = acb(0, 2 * arb.pi() / order).exp()
    roots = [root**j for j in range(order)]
    sites = list(product(range(order), repeat=2))
    site_count = len(sites)
    size = 4 * site_count
    chirality = acb_mat(size, size)
    for a, b in product(range(4), repeat=2):
        if gamma5[a, b]:
            for i in range(site_count):
                chirality[a * site_count + i, b * site_count + i] = exact_complex(gamma5[a, b])
    kernel = 3 * chirality

    for axis, g in enumerate(gamma):
        spin = gamma5 @ (g - np.eye(4)) / 2
        spin_entries = [(a, b, exact_complex(spin[a, b]))
                        for a, b in product(range(4), repeat=2) if spin[a, b]]
        coordinate, is_shift = divmod(axis, 2)
        for i, site in enumerate(sites):
            if is_shift:
                u, v = prior["step"](site, coordinate, 1, order)
                neighbor, phase = u * order + v, roots[0]
            else:
                neighbor, phase = i, roots[(-site[coordinate]) % order]
            for a, b, coefficient in spin_entries:
                row, col = a * site_count + i, b * site_count + neighbor
                hopping = coefficient * phase
                kernel[row, col] += hopping
                kernel[col, row] += hopping.conjugate()
    return chirality, kernel


def scaled_inertias(light, heavy, light_copies, heavy_copies):
    return {sign: light_copies * light[sign] + heavy_copies * heavy[sign]
            for sign in ("positive", "negative", "zero")}


def index(inertia):
    difference = inertia["negative"] - inertia["positive"]
    assert not inertia["zero"] and difference % 2 == 0
    return difference // 2


def certify(side, ranks, gap):
    order, plane_copies = verify_plane(side)
    chirality, kernel = wilson_block(order)
    block_copies = plane_copies**2
    size = kernel.nrows()
    assert size * block_copies == 4 * side**4

    inertia_at_shift, diagonal, q = prior["validated_congruence"](kernel)
    light_certificate = prior["inertia_certificate"](inertia_at_shift, *map(Fraction, gap))
    light = light_certificate["inertia"]
    # H_(-1) is homotopic through invertible Hermitian matrices to Gamma.
    heavy = {"positive": size // 2, "negative": size // 2, "zero": 0}
    one_charge = scaled_inertias(light, heavy, block_copies, 0)
    shell = scaled_inertias(light, heavy, block_copies * ranks[1], block_copies * ranks[-1])
    assert Fraction(gap[1]) < 1  # The heavy Wilson gap has analytic lower bound 1.

    if side == 3:
        # In the order-three block W >= (3 - sqrt(3)) I > I.
        assert index(light) == 0
        overlap = {"method": "positive Hermitian part of D_W - I",
                   "hermitian_part_lower_bound_exact": "2 - sqrt(3)"}
        overlap_nullity = 0
    else:
        assert Fraction(gap[0]) > Fraction(1, 4)
        overlap = prior["overlap_zero_mode_bound"](chirality, diagonal, q)
        below = overlap["negative_inertia_of_gamma5D_minus_t"]
        overlap_nullity = below["1"] - below["-1"]

    assert overlap_nullity >= abs(index(light))
    assert (overlap_nullity + index(light)) % 2 == 0
    positive = (overlap_nullity + index(light)) // 2
    negative = overlap_nullity - positive
    return {
        "periodic_side": side,
        "oriented_plaquette_angle_over_2pi": str(Fraction(FLUX, side**2)),
        "weyl_order_per_plane": order,
        "weyl_pair_central_powers": [1, 1],
        "copies_per_plane": plane_copies,
        "wilson_block_dimension": size,
        "wilson_block_copies_per_charge_and_mass": block_copies,
        "light_wilson_congruence": light_certificate,
        "heavy_wilson_inertia_per_block": heavy,
        "heavy_wilson_gap_lower_bound": 1,
        "one_charge_light_wilson_inertia": one_charge,
        "one_charge_light_overlap_index": index(one_charge),
        "one_charge_light_overlap_zero_modes": {
            "positive_chirality": positive * block_copies,
            "negative_chirality": negative * block_copies,
        },
        "shell_total_wilson_inertia": shell,
        "shell_total_overlap_index": index(shell),
        "shell_total_overlap_zero_modes": {
            "positive_chirality": positive * block_copies * ranks[1],
            "negative_chirality": negative * block_copies * ranks[1],
        },
        "shell_wilson_gap_open_decimal_interval": list(gap),
        "light_overlap_nullity_certificate_per_weyl_block": overlap,
    }


def main():
    ctx.prec = 96
    ranks = prior["arithmetic_mass"](HERE / prior["INPUT"])
    result = {
        "evidence": "CERT",
        "source_pins": {
            KERNEL_SOURCE: {"commit": KERNEL_PIN, "sha256": KERNEL_HASH},
            prior["INPUT"]: {"commit": prior["PIN"], "sha256": prior["INPUT_SHA256"]},
            "prior_Weyl_dimension_proof": REDUCTION_PIN,
        },
        "spin_boundary_conditions": ["periodic"] * 4,
        "wilson_r": 1,
        "flux_k12_k34": [FLUX, FLUX],
        "shell_mass_eigenspace_dimensions": ranks,
        "external_c1_square_over_2": FLUX**2,
        "signed_continuum_index_per_charge_one_Dirac_spinor": -FLUX**2,
        "chirality_convention": "Gamma = gamma_1 gamma_2 gamma_3 gamma_4; index = n_+ - n_-",
        "arb_precision_bits": ctx.prec,
        "strict_row_defect_bound": str(prior["ERROR"]),
        "lattices": [
            certify(3, ranks, ("0.2679491923", "0.2679491926")),
            certify(6, ranks, ("0.4984965515", "0.4984965519")),
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
