"""Replay the S63 signed scores with exact rational arithmetic."""

import json
from fractions import Fraction
from itertools import product


E0 = (1, 0, 0, 0)
NON_AXIS = tuple(Fraction(n, 3) for n in (1, 2, 2, 0))
WITNESS_UPPER = (1,) * 24 + (-1,) * 8
WITNESS_LOWER = (-1, 1, 1, 1)
SIGNS = (1, -1)


def left_quaternion(x):
    a, b, c, d = x
    return ((a, -b, -c, -d), (b, a, -d, c),
            (c, d, a, -b), (d, -c, b, a))


def sign_law(diagonal):
    # For uniform input and an orthogonal U, E_z has diagonal (1 + z U_jj)/2.
    return tuple(
        sum(Fraction(1 + sign * entry, 2) for entry in diagonal) / len(diagonal)
        for sign in SIGNS
    )


def flagged_rows(x, upper, lower):
    # G_x* a has eight identical lower blocks for either replayed candidate.
    relative = tuple(tuple(entry * eigenvalue for entry, eigenvalue in zip(row, lower))
                     for row in zip(*left_quaternion(x)))
    for i, j in product(range(4), repeat=2):
        assert sum(a * b for a, b in zip(relative[i], relative[j])) == int(i == j)
    lower_diagonal = [row[j] for j, row in enumerate(relative)]
    rows = []
    for flag, diagonal in zip(SIGNS, (upper, lower_diagonal)):
        for sign, probability in zip(SIGNS, sign_law(diagonal)):
            hit = int(flag == 1 and sign == -1)
            rows.append((flag, sign, flag * sign, hit, probability / 2))
    assert sum(row[-1] for row in rows) == 1
    return rows


def flagged_replay(upper, lower):
    at_e0 = flagged_rows(E0, upper, lower)
    at_non_axis = flagged_rows(NON_AXIS, upper, lower)
    hazard_e0 = sum(hit * mass for _, _, _, hit, mass in at_e0)
    hazard_non_axis = sum(hit * mass for _, _, _, hit, mass in at_non_axis)
    assert hazard_e0 == hazard_non_axis
    # Try e0 first. Use the non-axis reference after Z_1=+1, e0 after Z_1=-1.
    miss = sum(
        mass1 * mass2
        for _, sign1, _, hit1, mass1 in at_e0
        for _, _, _, hit2, mass2 in (at_non_axis if sign1 == 1 else at_e0)
        if hit1 == hit2 == 0
    )
    assert miss == (1 - hazard_e0) ** 2
    return {
        "rows_at_e0": at_e0,
        "rows_after_Z1_positive": at_non_axis,
        "hit_probability_at_either_reference": hazard_e0,
        "two_trial_adaptive_miss": miss,
    }


def first_hit_deadline(old_hit, witness_hit):
    assert old_hit == 0
    n = 1
    while (1 - witness_hit) ** n > Fraction(1, 20):
        n += 1
    return {
        "trials": n,
        "size": 1 - (1 - old_hit) ** n,
        "miss": (1 - witness_hit) ** n,
        "previous_miss": (1 - witness_hit) ** (n - 1),
    }


def shared_preparation(direct_probabilities, nominal_flagged, direct_n, flagged_n):
    # For either atom, reuse its witness eigensector for all direct trials.
    rows = [(sign, int(sign == -1), mass)
            for sign, mass in zip(SIGNS, direct_probabilities)]
    direct_hit = sum(hit * mass for _, hit, mass in rows)
    direct_miss = sum(mass for _, hit, mass in rows if hit == 0)
    hit_after_positive = sum(hit * mass for sign, hit, mass in rows if sign == 1) / direct_miss
    # In the flagged version, keep flags fresh and fair. Reuse only the sign on T=+1.
    flagged_marginal = [mass / 2 for _, _, mass in rows]
    flagged_marginal += [mass for flag, _, _, _, mass in nominal_flagged if flag == -1]
    assert flagged_marginal == [row[-1] for row in nominal_flagged]
    flagged_survival = [sum(mass * (1 - Fraction(hit, 2)) ** n for _, hit, mass in rows)
                        for n in (1, 2, flagged_n)]
    miss_one, miss_two, flagged_miss = flagged_survival
    return {
        "columns": ["repeated Z", "repeated X", "probability"],
        "atoms": rows,
        "direct_each_trial_marginal_hit": direct_hit,
        "direct_hit_given_first_Z_positive": hit_after_positive,
        "direct_trials": direct_n,
        "direct_miss": direct_miss,
        "flagged_each_trial_marginal_hit": direct_hit / 2,
        "flagged_each_trial_pair_marginal_at_e0": flagged_marginal,
        "flagged_second_hit_given_first_miss": (miss_one - miss_two) / miss_one,
        "whole_flagged_trials": flagged_n,
        "whole_flagged_miss": flagged_miss,
    }


def preview_selection():
    rows = []
    for preview, coin in product((0, 1), repeat=2):
        hits = (preview * coin, (1 - preview) * coin)
        selected_hit = hits[preview]
        rows.append((preview, coin, *hits, preview, 1 - 2 * selected_hit,
                     selected_hit, Fraction(1, 4)))
    fixed_hit = [sum(row[slot + 2] * row[-1] for row in rows) for slot in (0, 1)]
    by_preview = [
        sum(row[-2] * row[-1] for row in rows if row[0] == preview)
        / sum(row[-1] for row in rows if row[0] == preview)
        for preview in (0, 1)
    ]
    assert fixed_hit[0] == fixed_hit[1] == Fraction(1, 4)
    assert by_preview == [0, 0]
    selected_mean = sum(row[-2] * row[-1] for row in rows)
    return {
        "columns": ["C", "hidden coin", "prospective X0", "prospective X1",
                    "slot chosen before sign", "observed Z", "scored X", "probability"],
        "atoms": rows,
        "fixed_slot_marginal_hits": fixed_hit,
        "selected_hit_given_C_0_or_1": by_preview,
        "selected_expected_X_minus_1_over_4": selected_mean - fixed_hit[0],
    }


def main():
    assert sum(x * x for x in NON_AXIS) == 1
    old_direct = sign_law((1,) * 32)
    witness_direct = sign_law(WITNESS_UPPER)
    assert old_direct == (1, 0)
    assert witness_direct == (Fraction(3, 4), Fraction(1, 4))

    old_flagged = flagged_replay((1,) * 32, (1,) * 4)
    witness_flagged = flagged_replay(WITNESS_UPPER, WITNESS_LOWER)
    assert old_flagged["hit_probability_at_either_reference"] == 0
    assert witness_flagged["hit_probability_at_either_reference"] == Fraction(1, 8)
    direct = first_hit_deadline(old_direct[1], witness_direct[1])
    flagged = first_hit_deadline(old_flagged["hit_probability_at_either_reference"],
                                 witness_flagged["hit_probability_at_either_reference"])
    assert (direct["trials"], flagged["trials"]) == (11, 23)

    result = {
        "direct": {
            "columns": ["Z", "X", "probability under G_e0", "probability under A"],
            "rows": [(z, int(z == -1), old, witness)
                     for z, old, witness in zip(SIGNS, old_direct, witness_direct)],
            "first_hit_deadline": direct,
        },
        "whole_flagged": {
            "columns": ["T", "Z", "T*Z", "X", "probability"],
            "first_reference": E0,
            "second_reference_if_Z1_positive": NON_AXIS,
            "second_reference_if_Z1_negative": E0,
            "G_e0": old_flagged,
            "A": witness_flagged,
            "first_hit_deadline": flagged,
        },
        "shared_preparation_A": shared_preparation(
            witness_direct, witness_flagged["rows_at_e0"], direct["trials"], flagged["trials"]
        ),
        "preview_selection_A": preview_selection(),
    }
    print(json.dumps(result, default=str, indent=2))


if __name__ == "__main__":
    main()
