"""Exact binomial replay of a fixed first side measurement."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def verify(preliminary, data, target, power, walsh, repeated, verify_rule):
    binomial_pair = repeated["binomial_pair"]
    dot = repeated["dot"]
    minimum_cost_test = repeated["minimum_cost_test"]
    eta = Fraction(1, 2)
    true_mass, opposite_mass = 1 - eta / 2, eta / 2

    pilot_true, pilot_opposite = binomial_pair(preliminary)
    data_true, data_opposite = binomial_pair(data)
    pilot = tuple(
        Fraction(1) if 2 * k > preliminary else
        Fraction(0) if 2 * k < preliminary else Fraction(1, 2)
        for k in range(preliminary + 1)
    )
    directed = minimum_cost_test(data_true, data_opposite, power)
    assert dot(data_true, directed) == power
    pilot_correct = dot(pilot_true, pilot)
    pilot_wrong = dot(pilot_opposite, pilot)
    assert pilot_correct > Fraction(1, 2) and pilot_correct + pilot_wrong == 1
    true_pass = pilot_correct * power
    opposite_pass = pilot_wrong * dot(data_opposite, directed)
    reject = (1 - target) / (1 - target / 2)
    flip = (
        true_mass * (1 - reject * pilot_correct) - opposite_mass * (1 - reject * pilot_wrong)
    ) / ((2 - reject) * (true_mass * true_pass - opposite_mass * opposite_pass))
    assert 0 <= reject <= 1 and 0 < flip < 1

    true_keep, opposite_keep, true_flip, opposite_flip = (Fraction(0),) * 4
    for k, j in product(range(preliminary + 1), range(data + 1)):
        guess_zero, test_zero, test_one = pilot[k], directed[j], directed[data - j]
        zero_pass = guess_zero * test_zero
        zero_fail = guess_zero * (1 - test_zero)
        one_pass = (1 - guess_zero) * test_one
        one_fail = (1 - guess_zero) * (1 - test_one)
        effects = (zero_pass, zero_fail, one_pass, one_fail)
        assert min(effects) >= 0 and sum(effects) == 1
        reflected_guess = pilot[preliminary - k]
        reflected_test = directed[data - j]
        assert (one_pass, one_fail) == (
            reflected_guess * reflected_test, reflected_guess * (1 - reflected_test)
        )

        # Run the decoder for measured spin zero. Reflection yields the other spin.
        flip_effect = flip * zero_pass
        keep_effect = 1 - flip_effect - reject * (zero_pass + zero_fail - flip_effect)
        assert 0 <= keep_effect and 0 <= flip_effect and keep_effect + flip_effect <= 1
        true_weight = pilot_true[k] * data_true[j]
        opposite_weight = pilot_opposite[k] * data_opposite[j]
        true_keep += true_weight * keep_effect
        opposite_keep += opposite_weight * keep_effect
        true_flip += true_weight * flip_effect
        opposite_flip += opposite_weight * flip_effect

    assert true_flip == flip * true_pass and opposite_flip == flip * opposite_pass
    assert true_keep == 1 - reject * pilot_correct - (1 - reject) * true_flip
    assert opposite_keep == 1 - reject * pilot_wrong - (1 - reject) * opposite_flip
    matching = true_mass * true_keep + opposite_mass * opposite_flip
    opposing = true_mass * true_flip + opposite_mass * opposite_keep
    assert matching == opposing

    labels = walsh["LABELS"]
    rows = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in rows)
    success, distance = verify_rule(
        labels, rows, targets, eta, (true_keep, opposite_keep), (true_flip, opposite_flip)
    )
    assert success == 2 * opposing
    leakage = 3 * (eta / 8) * (1 - opposite_mass / true_mass)
    assert 0 < distance == leakage * opposite_flip / success
    return success, distance


def main():
    parent = Path(__file__).resolve().parent.parent
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    repeated = run_path(str(parent / "walsh-repeated-side-clock/walsh_repeated_side_clock.py"))
    approximate = run_path(str(parent / "walsh-approximate-side-clock/walsh_approximate_side_clock.py"))
    verify_rule = approximate["verify_rule"]
    interior = Fraction(2, 3)
    success, distance = verify(33, 151, interior, Fraction(1, 8), walsh, repeated, verify_rule)
    assert interior < success < Fraction(7, 10)
    print(f"Nominal success {interior}: verified {float(success):.8f}, error {float(distance):.5e}")
    success, distance = verify(33, 151, Fraction(1), Fraction(1, 2), walsh, repeated, verify_rule)
    assert success == 1
    print(f"Unit-success construction: verified {success}, error {float(distance):.5e}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
