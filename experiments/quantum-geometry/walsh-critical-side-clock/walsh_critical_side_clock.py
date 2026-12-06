"""Exact rational controls for the critical-rate whitening construction."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def verify(preliminary, data, eta, target_success, power, labels, rows, targets, helpers):
    binomial_pair, dot, minimum_cost_test, verify_rule = helpers
    true_mass, opposite_mass = 1 - eta / 2, eta / 2
    odds = true_mass / opposite_mass
    assert eta < target_success < 1
    assert (target_success / 2 - opposite_mass) / true_mass < power < 1

    pilot_true, pilot_opposite = binomial_pair(preliminary)
    test_true, test_opposite = binomial_pair(data)
    pilot = tuple(
        Q(1) if 2 * count > preliminary else Q(0) if 2 * count < preliminary else Q(1, 2)
        for count in range(preliminary + 1)
    )
    assert all(current + flipped == 1 for current, flipped in zip(pilot, reversed(pilot)))
    directed = minimum_cost_test(test_true, test_opposite, power)
    assert dot(test_true, directed) == power
    type_two_error = dot(test_opposite, directed)
    pilot_correct = dot(pilot_true, pilot)
    pilot_wrong = dot(pilot_opposite, pilot)
    assert pilot_correct > Q(1, 2) and pilot_correct + pilot_wrong == 1

    reject_if_agreement = (1 - target_success) / (1 - target_success / 2)
    keep_true_pilot = 1 - reject_if_agreement * pilot_correct
    keep_opposite_pilot = 1 - reject_if_agreement * pilot_wrong
    numerator = true_mass * keep_true_pilot - opposite_mass * keep_opposite_pilot
    denominator = (
        true_mass * power * (1 + keep_true_pilot)
        - opposite_mass * type_two_error * (1 + keep_opposite_pilot)
    )
    flip_scale = numerator / denominator
    assert 0 < flip_scale < 1 and 0 < reject_if_agreement < 1

    # Compute each diagonal entry of the joint effect on the two count blocks.
    flips_and_keeps = []
    true_weights, opposite_weights = [], []
    for i, j in product(range(preliminary + 1), range(data + 1)):
        flip = flip_scale * directed[j]
        keep = (1 - reject_if_agreement * pilot[i]) * (1 - flip)
        assert 0 <= flip and 0 <= keep and flip + keep <= 1
        flips_and_keeps.append((flip, keep))
        true_weights.append(pilot_true[i] * test_true[j])
        opposite_weights.append(pilot_opposite[i] * test_opposite[j])

    flip_effect, keep_effect = zip(*flips_and_keeps)
    true_flip, opposite_flip = dot(true_weights, flip_effect), dot(opposite_weights, flip_effect)
    true_keep, opposite_keep = dot(true_weights, keep_effect), dot(opposite_weights, keep_effect)
    assert true_flip == flip_scale * power and opposite_flip == flip_scale * type_two_error
    matching = true_mass * true_keep + opposite_mass * opposite_flip
    opposing = true_mass * true_flip + opposite_mass * opposite_keep
    assert matching == opposing

    success, distance = verify_rule(
        labels, rows, targets, eta, (true_keep, opposite_keep), (true_flip, opposite_flip)
    )
    leakage = 3 * (eta / 8) * (1 - 1 / odds)
    assert success == 2 * opposing < 1
    assert distance == leakage * opposite_flip / success
    return success, distance, type_two_error


def main():
    parent = Path(__file__).resolve().parent.parent
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    repeated = run_path(str(parent / "walsh-repeated-side-clock/walsh_repeated_side_clock.py"))
    previous = run_path(str(parent / "walsh-approximate-side-clock/walsh_approximate_side_clock.py"))
    helpers = (
        repeated["binomial_pair"], repeated["dot"], repeated["minimum_cost_test"],
        previous["verify_rule"],
    )

    labels = walsh["LABELS"]
    eta = Q(1, 2)
    rows = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in rows)
    print("preliminary\tdata\tsuccess\tconditional distance\ttype-II leakage")
    for preliminary, data in ((33, 151), (41, 183), (49, 207)):
        success, distance, type_two = verify(
            preliminary, data, eta, Q(2, 3), Q(1, 8), labels, rows, targets, helpers
        )
        print(preliminary, data, success, distance, type_two, sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
