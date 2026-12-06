"""Exact certificates for finite mark laws and heralded Walsh whitening."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def balance_filter(laws, odds):
    """Return an accepting probability for each measured spin and mark."""
    support = tuple({mark for mark, weight in enumerate(law) if weight} for law in laws)
    common = support[0] & support[1]
    accept = [[Q(0)] * len(laws[0]) for _ in (0, 1)]

    if support[0] == support[1]:
        ratios = {mark: laws[0][mark] / laws[1][mark] for mark in sorted(common)}
        low = min(ratios, key=ratios.get)
        high = max(ratios, key=ratios.get)
        desired = odds**2 * ratios[low]
        if desired > ratios[high]:
            return None
        high_share = (desired - ratios[low]) / (ratios[high] - ratios[low])
        accept[0][low] = 1 / laws[1][low]
        accept[1][low] = (1 - high_share) / (odds * laws[1][low])
        accept[1][high] = high_share / (odds * laws[1][high])
    elif common:
        spin = 0 if support[0] - support[1] else 1
        exclusive = min(support[spin] - support[1 - spin])
        shared = min(common)
        accept[spin][shared] = odds
        accept[1 - spin][shared] = Q(1)
        accept[1 - spin][exclusive] = (
            (odds**2 - 1) * laws[spin][shared] / laws[spin][exclusive]
        )
    else:
        for spin in (0, 1):
            exclusive = min(support[spin])
            accept[spin][exclusive] = 1 / odds
            accept[1 - spin][exclusive] = Q(1)

    scale = max(Q(1), *(max(row) for row in accept))
    return tuple(tuple(weight / scale for weight in row) for row in accept)


def verify(laws, eta, labels, original, targets, expected):
    assert len(laws[0]) == len(laws[1])
    assert all(sum(law) == 1 and min(law) >= 0 for law in laws)
    odds = (2 - eta) / eta
    accept = balance_filter(laws, odds)
    assert (accept is not None) == expected
    if accept is None:
        ratios = [p / q for p, q in zip(*laws) if q > 0]
        assert min(ratios) > 0 and max(ratios) < odds**2 * min(ratios)
        return None

    assert all(0 <= choice <= 1 for row in accept for choice in row)
    successes = [None, None]
    for (spin, _), row, target in zip(labels, original, targets):
        output = tuple(
            mass * sum(mark_weight * accept[measured_spin][mark]
                       for mark, mark_weight in enumerate(laws[spin]))
            for (measured_spin, _), mass in zip(labels, row)
        )
        success = sum(output)
        assert 0 < success <= 1
        assert tuple(mass / success for mass in output) == target
        assert successes[spin] in (None, success)
        successes[spin] = success
    return tuple(successes)


def same_specimen_control(eta, labels, original, targets):
    # An internal mark from measuring the specimen has the same marginal law as
    # an external mark of accuracy 1-eta/2, but is correlated with the basis result.
    accuracy = 1 - eta / 2
    laws = ((accuracy, 1 - accuracy), (1 - accuracy, accuracy))
    accept = balance_filter(laws, (2 - eta) / eta)
    assert accept[0][0] == accept[1][1] == 0
    for (spin, _), row, target in zip(labels, original, targets):
        assert sum(mass for (measured_spin, _), mass in zip(labels, row)
                   if measured_spin == spin) == accuracy
        assert sum(mass * accept[measured_spin][measured_spin]
                   for (measured_spin, _), mass in zip(labels, row)) == 0

        # If every outcome is accepted, prepare that measured basis state.
        # This internally marked branch succeeds with trace one and outputs rho.
        distance = sum(abs(actual - expected) for actual, expected in zip(row, target)) / 2
        assert distance == (1 - eta) / 2


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    law1 = (Q(1, 2), Q(1, 3), Q(1, 6))
    cases = (
        ("asymmetric below", Q(1, 2), ((Q(1, 6), Q(1, 2), Q(1, 3)), law1), False),
        ("asymmetric threshold", Q(1, 2), ((Q(1, 8), Q(1, 2), Q(3, 8)), law1), True),
        ("asymmetric above", Q(1, 2), ((Q(1, 10), Q(1, 2), Q(2, 5)), law1), True),
        ("one exclusive mark", Q(1, 2), ((Q(1, 3), Q(2, 3)), (Q(0), Q(1))), True),
        ("reversed exclusive mark", Q(1, 2), ((Q(0), Q(1)), (Q(1, 3), Q(2, 3))), True),
        ("one exclusive mark with small mass", Q(1, 100),
         ((Q(1, 100), Q(99, 100)), (Q(0), Q(1))), True),
        ("disjoint supports", Q(1, 2), ((Q(1), Q(0)), (Q(0), Q(1))), True),
        ("same support with unused marks", Q(1, 2), ((Q(1), Q(0)), (Q(1), Q(0))), False),
    )
    for accuracy in (Q(2, 3), Q(5, 7), Q(3, 4)):
        cases += (("binary", Q(4, 7), ((accuracy, 1 - accuracy), (1 - accuracy, accuracy)),
                   accuracy >= Q(5, 7)),)
    for name, eta, laws, expected in cases:
        original = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
        targets = tuple(walsh["whiten"](row) for row in original)
        successes = verify(laws, eta, labels, original, targets, expected)
        result = "impossible" if successes is None else ", ".join(map(str, successes))
        print(f"{name}, eta={eta}, laws={laws}: {result}")

    eta = Q(4, 7)
    original = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in original)
    same_specimen_control(eta, labels, original, targets)
    print("Same-specimen mark: the external threshold filter has zero acceptance.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
