#!/usr/bin/env python3
"""Replay the split weak and flavor solution using exact rational arithmetic."""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import product
from pathlib import Path


SOURCE_COMMIT = "489e28ec4b6873a4b5be0c553da39b191c4d3c27"
SOURCE_SHA256 = "ec6d99d38f6d4bc5acfe49ce62355195111f3df109eac5afcfbe08a3681668fa"
SOURCE = Path(__file__).with_name("ch39-su3-cartan-exact-three-chiral-gravity.py")


def scaled(scale, entries):
    return tuple(scale * entry for entry in entries)


def added(left, right):
    return tuple(a + b for a, b in zip(left, right))


def magnetic_phase(form, vector, pairs):
    # Phase in turns on a closed null direction, in the triangular gauge.
    return Fraction(sum(c * vector[i] * vector[j] for c, (i, j) in zip(form, pairs)), 2)


def check_metric(source, flavor, rho, top_left):
    axes = source["AXES"]
    det = source["det"]
    blocks = source["blocks"]
    inverse2 = source["inverse2"]
    stress = source["stress"]
    cup = source["cup"]
    hodge2 = source["hodge2"]

    # t = 2 k_W / k_F for defining-trace kinetic coefficients.
    t = (top_left - 2) * (top_left + 1) / 2
    a = ((top_left, 1), (1, 2))
    b = tuple(scaled(1 / det(a), row) for row in a)
    metric = blocks(a, b)
    inverse = blocks(inverse2(a), inverse2(b))
    assert t > 0 and top_left > 0 and det(a) > 0
    assert det(metric) == 1
    identity = tuple(tuple(int(i == j) for j in axes) for i in axes)
    assert source["mul"](metric, inverse) == identity

    f_stresses = [stress(form, metric, inverse) for form in flavor]
    weak = stress(rho, metric, inverse)
    assert stress(scaled(-1, rho), metric, inverse) == weak
    assert any(entry for row in weak for entry in row)
    flavor_total = tuple(
        tuple(sum(stress_tensor[i][j] for stress_tensor in f_stresses) for j in axes)
        for i in axes
    )
    total = tuple(added(f_row, scaled(t, w_row)) for f_row, w_row in zip(flavor_total, weak))
    assert not any(entry for row in total for entry in row)

    # The independent columns are z1, z2, rho. z3 = -z1-z2 and the weak
    # defining trace contributes a factor of two to rho tensor rho.
    span_basis = (*flavor[:2], rho)
    gram = tuple(tuple(cup(left, right) for right in span_basis) for left in span_basis)
    covariance = ((2, 1, 0), (1, 2, 0), (0, 0, t))
    assert gram == ((2, -1, 1), (-1, 2, -1), (1, -1, 0))
    assert tuple(det(tuple(row[:n] for row in gram[:n])) for n in (1, 2, 3)) == (2, 3, -2)
    assert det(covariance) == 3 * t

    star_columns = []
    for form in span_basis:
        star = hodge2(form, inverse, 1)
        z2_coefficient = star[2]  # dy1 ^ dy4
        z1_coefficient = z2_coefficient - star[4]  # dy2 ^ dy4
        rho_coefficient = star[1] - z1_coefficient  # dy1 ^ dy3
        coords = (z1_coefficient, z2_coefficient, rho_coefficient)
        reconstructed = tuple(sum(c * component for c, component in zip(coords, entries))
                              for entries in zip(*span_basis))
        assert reconstructed == star
        star_columns.append(coords)
    star_on_span = source["transpose"](star_columns)
    eigenvectors = (
        ((1, 1, 0), 3, 1),
        ((1, -1, top_left - 2), top_left + 1, 1),
        ((1, -1, -top_left - 1), 2 - top_left, -1),
    )
    covariance_times_gram = source["mul"](covariance, gram)
    for vector, eigenvalue, hodge_sign in eigenvectors:
        column = tuple((entry,) for entry in vector)
        assert source["mul"](covariance_times_gram, column) == tuple((eigenvalue * x,) for x in vector)
        assert source["mul"](star_on_span, column) == tuple((hodge_sign * x,) for x in vector)

    mixed = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    for form, coefficient in zip((*flavor, rho), (1, 1, 1, t)):
        star = hodge2(form, inverse, 1)
        assert hodge2(star, inverse, 1) == form
        sd = added(form, star)
        asd = added(form, scaled(-1, star))
        for i, j in product(range(6), repeat=2):
            mixed[i][j] += coefficient * sd[i] * asd[j]
    assert all(entry == 0 for row in mixed for entry in row)

    return {
        "weak_to_flavor_trace_kinetic_ratio": t / 2,
        "metric_in_y_order": metric,
        "volume": 1,
        "wedge_gram_z1_z2_rho": gram,
        "hodge_columns_on_z1_z2_rho": star_columns,
        "flavor_stress_over_4pi_squared_and_flavor_coefficient": flavor_total,
        "weak_line_stress_over_4pi_squared": weak,
        "weighted_total_stress_over_4pi_squared_and_flavor_coefficient": total,
    }


def check_spectra(source, flavor, rho):
    pairs = source["PAIRS"]
    weights = source["SM_WEIGHTS"]
    physical_charges = {
        "Q+": (1, 1), "Q-": (1, -1), "L+": (-3, 1), "L-": (-3, -1),
        "u^c": (-4, 0), "d^c": (2, 0), "e^c": (6, 0),
    }  # (6Y, 2T3)
    assert weights == {weight: (Fraction(hypercharge - weak, 2), weak)
                       for weight, (hypercharge, weak) in physical_charges.items()}

    chars = ((Fraction(1, 4), 0, 0, 0), (Fraction(1, 4), 0, 0, 0),
             (Fraction(-1, 2), 0, 0, 0))
    signed_null_forms = (
        ((0, 0, 0, 0, -1, 0), (1, 0, 0, 0)),
        ((0, 1, 1, 1, 1, 0), (1, -1, 0, 0)),
    )
    assert tuple(map(sum, zip(*chars))) == (0, 0, 0, 0)
    spin_structures = tuple(product((0, Fraction(1, 2)), repeat=4))
    indices = {}
    null_periods = {}
    kernels = {}

    for weight, (_, weak_charge) in weights.items():
        indices[weight] = {}
        kernels[weight] = {}
        for epsilon in (1, -1):
            line_indices = []
            for i, form in enumerate(flavor):
                twisted = added(scaled(epsilon, form), scaled(weak_charge, rho))
                line_index = source["index"](twisted)
                assert line_index in (0, 1, 2)
                line_indices.append(line_index)
                if line_index > 0:
                    assert source["det"](source["skew"](twisted)) == line_index ** 2
                    continue

                null_form, period = signed_null_forms[i]
                assert twisted == scaled(epsilon, null_form)
                assert any(twisted) and source["det"](source["skew"](twisted)) == 0
                assert not any(sum(a * b for a, b in zip(row, period))
                               for row in source["skew"](twisted))
                assert magnetic_phase(twisted, period, pairs) == 0
                flat_phase = epsilon * sum(a * b for a, b in zip(chars[i], period))
                for spin in spin_structures:
                    spin_phase = sum(a * b for a, b in zip(spin, period))
                    assert (flat_phase + spin_phase) % 1 in (Fraction(1, 4), Fraction(3, 4))
                null_periods[f"z{i + 1}"] = period

            expected = [1, 1, 1] if weak_charge == 0 else [0, 1, 2]
            assert sorted(line_indices) == expected
            label = "fundamental" if epsilon == 1 else "antifundamental"
            indices[weight][label] = line_indices
            # Section 3 proves absence of negative chirality and excludes
            # both chiralities on the zero-index lines by their holonomy.
            kernels[weight][label] = (int(sum(line_indices)), 0)

    assert len(null_periods) == 2
    return {
        "flavor_flat_characters_in_turns": chars,
        "rank_two_null_periods_in_y_order": null_periods,
        "spin_structures_checked": len(spin_structures),
        "line_indices": indices,
        "kernel_dimensions_per_weight_from_analytic_proof": kernels,
    }


def check():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError(f"Use the adjacent source replay from {SOURCE_COMMIT}: {SOURCE.name}")
    source = runpy.run_path(str(SOURCE))
    order = source["ORDER"]
    assert order == (0, 3, 1, 2) and source["sign"](order) == 1
    flavor = tuple(
        tuple(source["skew"](form)[order[i]][order[j]] for i, j in source["PAIRS"])
        for form in source["Z"]
    )
    assert flavor == ((0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 1, 0), (0, -1, -1, -1, 0, 0))
    assert tuple(map(sum, zip(*flavor))) == (0,) * 6
    rho = (0, 1, 0, 0, 0, 0)
    assert source["index"](rho) == 0
    pairings = tuple(source["cup"](form, rho) for form in flavor)
    assert pairings == (1, -1, 0)
    assert tuple(source["index"](form) for form in flavor) == (1, 1, 1)

    # In the e^c row the coefficient of the integral pairing is +/-3.
    # The bounds 0 <= 1 +/- 3 k <= 3 exclude every nonzero integer k.
    assert source["SM_WEIGHTS"]["e^c"] == (3, 0)
    assert {Fraction(index - 1, 3) for index in range(4) if (index - 1) % 3 == 0} == {0}

    equal_trace = check_metric(source, flavor, rho, Fraction(3))
    unequal_trace = check_metric(source, flavor, rho, Fraction(5, 2))
    assert equal_trace["weak_to_flavor_trace_kinetic_ratio"] == 1
    assert unequal_trace["weak_to_flavor_trace_kinetic_ratio"] == Fraction(7, 16)
    return {
        "source_commit": SOURCE_COMMIT,
        "source_replay_sha256": SOURCE_SHA256,
        "rho_in_y_order": rho,
        "wedge_pairings_with_rho": pairings,
        "equal_trace_coefficients": equal_trace,
        "unequal_trace_coefficients": unequal_trace,
        **check_spectra(source, flavor, rho),
    }, source["exact_json_number"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are evaluated.")
    result, json_number = check()
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), default=json_number))
