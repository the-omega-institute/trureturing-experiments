"""Exact binomial replay for repeated side-register whitening."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def binomial_pair(copies):
    first = [Q(comb(copies, k) * 2**k, 3**copies) for k in range(copies + 1)]
    return first, list(reversed(first))


def verify_outputs(matching, opposite, success, labels, rows, targets):
    for (true_spin, _), row, target in zip(labels, rows, targets):
        output = tuple(
            mass * (matching if measured_spin == true_spin else opposite)
            for (measured_spin, _), mass in zip(labels, row)
        )
        assert sum(output) == success
        assert tuple(mass / success for mass in output) == target


def minimum_cost_test(gains, costs, target):
    """Minimize cost over effects with exact target gain."""
    order = sorted(range(len(gains)), key=lambda i: gains[i] / costs[i], reverse=True)
    test = [Q(0)] * len(order)
    remaining = target
    for i in order:
        assert gains[i] > 0
        test[i] = min(Q(1), remaining / gains[i])
        remaining -= test[i] * gains[i]
        if remaining == 0:
            multiplier = costs[i] / gains[i]
            break
    else:
        raise AssertionError("Target gain exceeds the positive allocation capacity")

    assert dot(gains, test) == target
    # The positive reduced costs occur only at empty counts, and negative
    # reduced costs only at full counts. At fixed gain, this certifies optimality.
    for gain, cost, acceptance in zip(gains, costs, test):
        reduced_cost = cost - multiplier * gain
        assert 0 <= acceptance <= 1
        assert reduced_cost * acceptance == min(Q(0), reduced_cost)
    return test


def verify(copies, eta, labels, rows, targets):
    odds = (2 - eta) / eta
    threshold = 1 - 1 / odds
    first, second = binomial_pair(copies)
    assert sum(first) == sum(second) == 1

    gains = [a - b / odds for a, b in zip(first, second)]
    complement = minimum_cost_test(gains, second, threshold)
    deficit = dot(second, complement)
    assert deficit > 0

    effect = [1 - entry for entry in complement]
    matching = dot(first, effect)
    opposite = dot(second, effect)
    assert matching == opposite / odds
    success = eta * opposite
    assert 0 <= success < eta and success == eta * (1 - deficit)
    ratio = max(a / b for a, b in zip(first, second)) / min(
        a / b for a, b in zip(first, second)
    )
    assert ratio == 4**copies
    assert (success > 0) == (ratio >= odds**2)

    power = (1 + threshold) / 2
    lower_test = minimum_cost_test(first, second, threshold)
    upper_test = minimum_cost_test(first, second, power)
    beta_lower = dot(second, lower_test)
    beta_upper = dot(second, upper_test)
    assert beta_lower <= deficit
    if power - beta_upper / odds >= threshold:
        scale = threshold / dot(gains, upper_test)
        assert 0 < scale <= 1 and deficit <= scale * beta_upper <= beta_upper

    if success > 0:
        verify_outputs(matching, opposite, success, labels, rows, targets)
    return success, deficit


def verify_fixed_first(preliminary, data, eta, labels, rows, targets):
    odds = (2 - eta) / eta
    target = 1 - 1 / odds
    power = (1 + target) / 2
    pilot_first, pilot_second = binomial_pair(preliminary)
    data_first, data_second = binomial_pair(data)

    majority = [
        Q(1) if 2 * k > preliminary else Q(0) if 2 * k < preliminary else Q(1, 2)
        for k in range(preliminary + 1)
    ]
    assert all(for_zero + for_one == 1 for for_zero, for_one in zip(majority, reversed(majority)))
    directed_test = minimum_cost_test(data_first, data_second, power)
    right = dot(pilot_first, majority) * dot(data_first, directed_test)
    wrong = dot(pilot_second, majority) * dot(data_second, directed_test)
    scale = target / (right - wrong / odds)
    assert 0 < scale <= 1 and right > power / 2

    # The first measurement is diagonal on the two count registers.
    for k, guess_zero in enumerate(majority):
        for j, test_zero in enumerate(directed_test):
            reject_zero = scale * guess_zero * test_zero
            reject_one = scale * majority[preliminary - k] * directed_test[data - j]
            assert reject_zero >= 0 and reject_one >= 0 and reject_zero + reject_one <= 1

    matching = 1 - scale * right
    opposite = 1 - scale * wrong
    assert matching == opposite / odds
    deficit = scale * wrong
    assert 0 < deficit <= dot(data_second, directed_test)
    success = eta * opposite
    verify_outputs(matching, opposite, success, labels, rows, targets)
    print(f"fixed first, {preliminary} preliminary and {data} test copies: success {success}")


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    eta = Q(1, 2)
    rows = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in rows)

    previous_success = Q(0)
    print("copies\toptimal success\trelative deficit")
    for copies in (1, 2, 3, 4, 8, 16, 32, 48):
        success, deficit = verify(copies, eta, labels, rows, targets)
        if copies == 2:
            assert success == Q(1, 4)
        assert success >= previous_success
        previous_success = success
        print(copies, success, deficit, sep="\t")
    verify_fixed_first(9, 55, eta, labels, rows, targets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
