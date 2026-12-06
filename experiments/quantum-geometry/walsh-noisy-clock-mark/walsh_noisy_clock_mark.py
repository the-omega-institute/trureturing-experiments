"""Replay the exact minimax gap for a binary noisy Walsh clock mark."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def apply_marked_channel(row, spin, accuracy, labels, spin_stay, spectator_stay):
    output = [Q(0)] * len(labels)
    for mark in (0, 1):
        mark_weight = accuracy if mark == spin else 1 - accuracy
        for (measured_spin, measured_spectator), mass in zip(labels, row):
            stay = spin_stay[measured_spin ^ mark]
            for index, (out_spin, out_spectator) in enumerate(labels):
                spin_matches = out_spin == measured_spin
                spin_weight = stay if spin_matches else 1 - stay
                keep = spectator_stay[measured_spin ^ mark][int(not spin_matches)]
                spectator_weight = keep if out_spectator == measured_spectator else (1 - keep) / 3
                output[index] += mark_weight * mass * spin_weight * spectator_weight
    assert sum(output) == 1 and all(mass >= 0 for mass in output)
    return output


def verify(eta, accuracy, labels, original, targets):
    coherence = 1 - eta
    reliability = 2 * accuracy - 1
    if eta == 1:
        assert all(row == target == (Q(1, 8),) * 8 for row, target in zip(original, targets))
        return Q(0)

    noise = eta / 8
    gap = 3 * noise * coherence**2 * (1 - reliability) / (
        (1 + coherence) * (coherence + reliability)
    )
    dual_weight = 6 * noise * reliability / (coherence + reliability)
    stay_if_mark_matches = reliability / (coherence + reliability)
    assert 0 <= dual_weight <= 1 and 0 <= stay_if_mark_matches <= 1
    if accuracy == Q(1, 2):
        assert gap == 3 * eta * (1 - eta) / (8 * (2 - eta))
    assert (gap == 0) == (accuracy == 1)

    for label, row, target in zip(labels, original, targets):
        spin, spectator = label
        wrong = [
            i for i, (out_spin, out_spectator) in enumerate(labels)
            if out_spin == spin and out_spectator != spectator
        ]
        opposite = [i for i, (out_spin, _) in enumerate(labels) if out_spin != spin]

        def test_gap(output):
            wrong_gap = sum(output[i] - target[i] for i in wrong)
            opposite_gap = sum(output[i] - target[i] for i in opposite)
            return wrong_gap + dual_weight * opposite_gap

        # Preserve the spectator when the measured spin is retained, and draw
        # the spectator uniformly whenever the channel flips the measured spin.
        output = apply_marked_channel(
            row, spin, accuracy, labels, (stay_if_mark_matches, Q(1)),
            ((Q(1), Q(1, 4)), (Q(1), Q(1, 4))),
        )
        distance = sum(abs(actual - expected) for actual, expected in zip(output, target)) / 2
        assert test_gap(output) == distance == gap
        assert all(output[i] == Q(1, 8) for i in opposite)

        # The two relative input spins each have four symmetry-reduced
        # choices: retain or flip spin, then keep the spectator or use a
        # uniformly wrong spectator. Test the same dual effect at all vertices.
        for choices in product(product((0, 1), repeat=2), repeat=2):
            spin_stay = tuple(Q(stay) for stay, _ in choices)
            spectator_stay = tuple((Q(keep), Q(keep)) for _, keep in choices)
            vertex = apply_marked_channel(
                row, spin, accuracy, labels, spin_stay, spectator_stay
            )
            assert test_gap(vertex) >= gap
    return gap


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    print("eta\tmark accuracy\tminimax trace distance")
    for eta in (Q(1, 100), Q(1, 4), Q(4, 7), Q(9, 10), Q(1)):
        original = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
        targets = tuple(walsh["whiten"](row) for row in original)
        for accuracy in (Q(1, 2), Q(5, 8), Q(3, 4), Q(9, 10), Q(1)):
            print(eta, accuracy, verify(eta, accuracy, labels, original, targets), sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
