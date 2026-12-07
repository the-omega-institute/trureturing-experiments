"""Exact one-event certificate with matched forced-command readouts."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def upward_crossing(low, high, threshold):
    return low <= threshold < high


def upward_risk(low, threshold, allowance, flagged):
    return low <= threshold and (flagged or threshold-allowance < low)


def bad_pair(low, high, threshold, allowance):
    return upward_risk(low, threshold, allowance, abs(high-low) > allowance)


def check_crossing():
    points = tuple(Q(i, 4) for i in range(-4, 5))
    allowances = (Q(0), Q(1, 4), Q(1, 2), Q(1))
    for low, high, threshold, allowance in product(points, points, points, allowances):
        assert not upward_crossing(low, high, threshold) or bad_pair(
            low, high, threshold, allowance
        )
        shifted = low + allowance
        assert upward_crossing(low, shifted, threshold) == bad_pair(
            low, shifted, threshold, allowance
        )
        for flagged in (False, True):
            maximizing = max(threshold + 1, shifted) if flagged else shifted
            assert flagged or abs(maximizing - low) <= allowance
            drift = int(threshold < maximizing) - int(threshold < low)
            assert drift == upward_risk(low, threshold, allowance, flagged)

    # A point mass at the threshold crosses under an arbitrarily small positive shift.
    shift = Q(1, 10**9)
    assert upward_crossing(Q(0), shift, Q(0))
    assert bad_pair(Q(0), shift, Q(0), shift)
    # A large displacement outside the counted event can be a fault without a crossing.
    assert bad_pair(Q(-2), Q(-1), Q(0), Q(1, 4))
    assert not upward_crossing(Q(-2), Q(-1), Q(0))
    return len(points)**3 * len(allowances)


def main():
    checked = check_crossing()
    path = Path(__file__).resolve().with_name("ch39-binary-calibration-confidence.py")
    confidence = run_path(str(path))
    side_error = Q(1, 120)
    high_upper, _, margin, tails = confidence["rare_event_certificate"](side_error)
    command_error = (Q(1, 10000), Q(3, 25000))
    paired_trials = 50000
    crossing_tails = tuple(
        confidence["binomial_lower_tail"](paired_trials, 0, probability)
        for probability in command_error
    )
    assert all(tail < side_error for tail in crossing_tails)
    assert (len(tails) + len(crossing_tails)) * side_error == Q(1, 20)

    # The branch budget increases with the high click rate in this fixture.
    epsilon_zero, epsilon_one = command_error
    assert epsilon_zero < epsilon_one
    budget = (1-high_upper)*epsilon_zero + high_upper*epsilon_one
    assert budget == Q(283, 2500000)
    robust_margin = margin-budget
    assert robust_margin == Q(7511, 207500000) > 0
    print(f"{checked} exact crossing checks, including a sharp shift and a threshold atom")
    for command, tail in enumerate(crossing_tails):
        print(f"command {command}: one-sided zero-count tail {float(tail):.10f} < 1/120")
    print(f"endpoint-averaged crossing allowance {budget}")
    print(f"remaining exclusion margin {robust_margin} with at least 95% simultaneous coverage")


if __name__ == "__main__":
    main()
