"""Replay the T4 indices, four-dimensional Weyl traces and local QQQL tensors."""

import json
from itertools import permutations, product


# Weight lines in the fixed source order, expressed as a*lambda + b*r.
WEIGHTS = {
    "Q+": (0, 1),
    "Q-": (1, -1),
    "L+": (-2, 1),
    "L-": (-1, -1),
    "u^c": (-2, 0),
    "d^c": (1, 0),
    "e^c": (3, 0),
}
FLAVOR_CH2 = 3


def cup(left, right):
    """Integrate the cup product in coordinate order 12, 13, 14, 23, 24, 34."""
    return sum(a * b * sign for a, b, sign in zip(left, reversed(right), (1, -1, 1, 1, -1, 1)))


def shifts(gram):
    """Compute the degree-four contribution of rank two times ch(gauge line)."""
    ll, lr, rr = gram
    return [a * a * ll + 2 * a * b * lr + b * b * rr for a, b in WEIGHTS.values()]


def check_indices():
    assert shifts((1, 0, 0)) == [0, 1, 4, 1, 4, 1, 9]
    assert shifts((0, 1, 0)) == [0, -2, -4, 2, 0, 0, 0]
    assert shifts((0, 0, 1)) == [1, 1, 1, 1, 0, 0, 0]
    # I_d-3, I_Q+-3, and (I_L- - I_Q-)/4 recover the three Gram entries.
    correction = shifts((2, -3, 4))
    assert (correction[5], (correction[3] - correction[1]) // 4, correction[0]) == (2, -3, 4)

    zero = (0, 0, 0, 0, 0, 0)
    lam = (0, 2, 0, 0, 0, 0)
    independent_r = (0, 0, 1, 0, 0, 0)
    higgs_r = tuple(2 * entry for entry in lam)
    examples = (
        ("trivial_lines", zero, zero),
        ("independent_square_zero_lines", lam, independent_r),
        ("parallel_neutral_higgs", lam, higgs_r),
    )
    results = {}
    for name, a, b in examples:
        gram = (cup(a, a), cup(a, b), cup(b, b))
        indices = [FLAVOR_CH2 + shift for shift in shifts(gram)]
        assert gram == (0, 0, 0) and indices == [3] * 7
        results[name] = {"lambda": a, "r": b, "gram_ll_lr_rr": gram, "indices": indices}

    q_up, q_down, l_up, l_down, up, down, electron = indices
    complete = [3 * (q_up + q_down), l_up + l_down, 3 * up, 3 * down, electron]
    assert complete == [18, 6, 9, 9, 3]
    old_line = (1, 0, 0, 0, 0, 3)
    old_line_square = cup(old_line, old_line)
    assert old_line_square == 6 and FLAVOR_CH2 % 2 == 1
    return {
        "weight_order": list(WEIGHTS),
        "ch2": FLAVOR_CH2,
        "c2": -FLAVOR_CH2,
        "examples": results,
        "complete_Q_L_uc_dc_ec": complete,
        "old_line_ch2": old_line_square // 2,
        "old_line_plus_dual_ch2": old_line_square,
    }


# Dimensions under color and weak, q=6Y, and normalized color cubic index.
SM_FIELDS = {
    "Q": (3, 2, 1, 1),
    "L": (1, 2, -3, 0),
    "u^c": (3, 1, -4, -1),
    "d^c": (3, 1, 2, -1),
    "e^c": (1, 1, 6, 0),
}
TRACE_ORDER = ("C^3", "C^2q", "W^2q", "F^2q", "q^3", "grav^2q")


def anomaly_row(color, weak, charge, cubic):
    """Use 2T(fund)=1 for mixed terms and two UV flavor components."""
    return (
        2 * weak * cubic,
        2 * weak * abs(cubic) * charge,
        2 * color * (weak == 2) * charge,
        color * weak * charge,
        2 * color * weak * charge**3,
        2 * color * weak * charge,
    )


def check_anomalies():
    rows = {name: anomaly_row(*field) for name, field in SM_FIELDS.items()}
    total = [sum(column) for column in zip(*rows.values())]
    sterile = anomaly_row(1, 1, 0, 0)
    assert total == [0] * len(TRACE_ORDER) and sterile == (0,) * len(TRACE_ORDER)
    # Phase of the generator of the SM Z6 kernel in sixth roots of unity.
    kernel = {
        name: (2 * cubic + 3 * (weak == 2) + charge) % 6
        for name, (_, weak, charge, cubic) in SM_FIELDS.items()
    }
    assert set(kernel.values()) == {0}
    weak_per_sm_family = sum(color for color, weak, _, _ in SM_FIELDS.values() if weak == 2)
    flavor = sum(color * weak for color, weak, _, _ in SM_FIELDS.values())
    counts = [[2 * weak_per_sm_family, flavor], [2 * weak_per_sm_family, flavor + 1]]
    assert counts == [[8, 15], [8, 16]]
    effective_weak = FLAVOR_CH2 * weak_per_sm_family
    assert effective_weak == 12
    return {
        "trace_order": TRACE_ORDER,
        "field_rows": rows,
        "sterile_row": sterile,
        "sums": total,
        "sm_z6_kernel_exponents_mod_6": kernel,
        "uv_order": ["weak", "flavor"],
        "uv_15_with_and_without_sterile_order": ["without", "with"],
        "uv_doublet_counts": counts,
        "uv_witten_parities": [[count % 2 for count in row] for row in counts],
        "effective_weak_doublets_if_three_sm_families": effective_weak,
    }


def eps(a, b):
    return b - a


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])


def check_sterile_mass():
    components = tuple(product(range(2), repeat=2))
    coefficients = [
        eps(spin, other_spin) * eps(flavor, other_flavor)
        - eps(other_spin, spin) * eps(other_flavor, flavor)
        for spin, flavor in components
        for other_spin, other_flavor in components
        if (spin, flavor) < (other_spin, other_flavor)
    ]
    assert not any(coefficients)
    return {"single_doublet_nonzero_grassmann_bilinear_coefficients": 0}


MATCHINGS = (
    ((0, 1), (2, 3)),  # P
    ((0, 2), (1, 3)),  # Q
    ((0, 3), (1, 2)),  # R
)
PERMUTATIONS = tuple(permutations(range(3)))


def pairing_values(labels):
    return tuple(eps(labels[a], labels[b]) * eps(labels[c], labels[d])
                 for (a, b), (c, d) in MATCHINGS)


def check_qqql():
    """Collect Grassmann monomials in the fixed field order Q0 Q1 Q2 L."""
    binary_slots = list(product(range(2), repeat=4))
    for labels in binary_slots:
        p, q, r = pairing_values(labels)
        assert p - q + r == 0
    matchings = list(product(range(3), repeat=3))
    vectors = {matching: [] for matching in matchings}
    monomials = list(product(binary_slots, repeat=3))  # spin, weak, flavor labels by slot

    for axes in monomials:
        terms = [0] * len(matchings)
        for order in PERMUTATIONS:
            # The same permutation reorders both three colored fields and epsilon_color.
            color = permutation_sign(order)
            grassmann = permutation_sign(order)
            slot_order = (*order, 3)
            spin, weak, flavor = [
                pairing_values(tuple(labels[slot] for slot in slot_order)) for labels in axes
            ]
            for i, (s, w, f) in enumerate(matchings):
                terms[i] += color * grassmann * spin[s] * weak[w] * flavor[f]
        for matching, coefficient in zip(matchings, terms):
            vectors[matching].append(coefficient)

    witness_axes = ((0, 0, 1, 1),) * 3
    pivot = monomials.index(witness_axes)
    witness = vectors[(0, 0, 1)]
    assert witness[pivot] == -2
    assert sum(coefficient != 0 for coefficient in witness) == 216

    survivors = {}
    for matching, vector in vectors.items():
        assert all(left * witness[pivot] == right * vector[pivot]
                   for left, right in zip(vector, witness))
        assert bool(vector[pivot]) == (len(set(matching)) == 2)
        if vector[pivot]:
            survivors["".join("PQR"[index] for index in matching)] = vector[pivot] // witness[pivot]
    assert len(survivors) == 18
    assert 3 * SM_FIELDS["Q"][2] + SM_FIELDS["L"][2] == 0
    return {
        "candidate_pairing_products": len(matchings),
        "surviving_products": len(survivors),
        "physical_tensor_rank": 1,
        "relative_to_PPQ": survivors,
        "PPQ_nonzero_monomials": 216,
        "PPQ_witness_color_order": [0, 1, 2],
        "PPQ_witness_spin_weak_flavor_by_slot": list(zip(*witness_axes)),
        "PPQ_witness_coefficient": witness[pivot],
        "hypercharge_q": 0,
        "flavor_center_character": (-1) ** 4,
    }


def check_old_remnant():
    # Fixed Abelian source with X=3B+L and its neutral comparison X_C.
    old_x, neutral_x = 3 * 1 + 1, 3 * 0 + 0
    line_square = cup((1, 0, 0, 0, 0, 3), (1, 0, 0, 0, 0, 3))
    assert (old_x % 3, neutral_x % 3, 3 * 12 * line_square) == (1, 0, 216)
    return {
        "protective_X_qqql_mod_3": old_x % 3,
        "neutral_X_qqql_mod_3": neutral_x % 3,
        "protective_X_S3_S12_intersection": 3 * 12 * line_square,
        "protective_X_heavy_determinant_c1_z_coefficient": 12,
    }


def main():
    print(json.dumps({
        "indices": check_indices(),
        "anomalies": check_anomalies(),
        "sterile_mass": check_sterile_mass(),
        "qqql": check_qqql(),
        "abelian_comparison": check_old_remnant(),
    }, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
