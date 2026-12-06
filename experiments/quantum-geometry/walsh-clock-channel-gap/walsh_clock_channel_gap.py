"""Exact rate of the best fixed channel approximation to Walsh clock whitening."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check(eta, labels, pinched_walsh_row, whiten):
    original = tuple(pinched_walsh_row(label, eta) for label in labels)
    targets = tuple(whiten(row) for row in original)
    noise_floor = eta / len(labels)
    expected_error = 3 * eta * (1 - eta) / (8 * (2 - eta))
    bad_sets = tuple(
        tuple(j for j, (spin, spectator) in enumerate(labels)
              if spin == source_spin and spectator != source_spectator)
        for source_spin, source_spectator in labels
    )
    assert all(sum(j in subset for subset in bad_sets) == 3 for j in range(len(labels)))
    assert all(sum(column) == 1 for column in zip(*original))
    assert all(min(row) == noise_floor for row in original)

    shifts = {(0, 0): Q(1, 2)}
    shifts.update({(1, spectator): Q(1, 8) for spectator in range(4)})
    assert sum(shifts.values()) == 1
    channel_outputs = tuple(
        tuple(sum(weight * row[labels.index((spin ^ flip_spin, spectator ^ flip_spec))]
                  for (flip_spin, flip_spec), weight in shifts.items())
              for spin, spectator in labels)
        for row in original
    )
    for target, output, bad in zip(targets, channel_outputs, bad_sets):
        assert sum(output) == 1
        assert all(output[j] == noise_floor for j in bad)
        projective_gap = sum(output[j] - target[j] for j in bad)
        trace_distance = sum(abs(x - y) for x, y in zip(output, target)) / 2
        assert trace_distance == projective_gap == expected_error

    # A fixed diagonal success Kraus operator with unequal squared moduli.
    efficiencies = tuple(Q(j + 1, len(labels)) for j in range(len(labels)))
    successful = tuple(tuple(weight * mass for weight, mass in zip(efficiencies, row))
                       for row in original)
    success_weights = tuple(sum(row) for row in successful)
    assert all(weight > 0 for weight in success_weights)
    assert (len(set(success_weights)) > 1) == (eta < 1)
    assert sum(success_weights) == sum(efficiencies)
    bad_weight = sum(sum(row[j] for j in bad) for row, bad in zip(successful, bad_sets))
    assert bad_weight >= 3 * noise_floor * sum(success_weights)
    conditional = tuple(tuple(mass / weight for mass in row)
                        for row, weight in zip(successful, success_weights))
    errors = tuple(sum(abs(x - y) for x, y in zip(row, target)) / 2
                   for row, target in zip(conditional, targets))
    assert max(errors) >= sum(weight * error for weight, error in zip(success_weights, errors)) / (
        sum(success_weights)
    ) >= expected_error
    return expected_error


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    for eta in (Q(1, 100), Q(1, 4), Q(1, 2), Q(4, 7), Q(9, 10), Q(1)):
        gap = check(eta, labels, walsh["pinched_walsh_row"], walsh["whiten"])
        print(f"eta={eta}: exact minimax trace distance {gap}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
