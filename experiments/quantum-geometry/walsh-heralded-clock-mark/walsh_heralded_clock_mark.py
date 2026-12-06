"""Replay the sharp conditional error and success for a noisy Walsh clock mark."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def successful_output(row, spin, accuracy, labels, choices):
    """A choice for each measured-spin relation to the mark, as (keep, flip)."""
    output = [Q(0)] * len(labels)
    label_index = {label: index for index, label in enumerate(labels)}
    for mark in (0, 1):
        mark_weight = accuracy if mark == spin else 1 - accuracy
        for index, ((measured_spin, spectator), mass) in enumerate(zip(labels, row)):
            keep, flip = choices[measured_spin ^ mark]
            assert keep >= 0 and flip >= 0 and keep + flip <= 1
            mass *= mark_weight
            output[index] += mass * keep
            for out_spectator in range(4):
                out_index = label_index[1 - measured_spin, out_spectator]
                output[out_index] += mass * flip / 4
    return output


def verify(eta, accuracy, labels, original, targets):
    coherence = 1 - eta
    reliability = 2 * accuracy - 1
    if eta == 1:
        assert all(row == target == (Q(1, 8),) * 8 for row, target in zip(original, targets))
        return Q(0), Q(1)

    noise = eta / 8
    target_miss = noise / (1 + coherence)
    gap = 3 * target_miss * max(coherence - reliability, 0) / (1 + reliability)
    slope = 6 * noise * reliability / (1 + reliability)
    assert 0 <= slope < 1

    accept_agreement = abs(coherence - reliability) / (coherence + reliability)
    if reliability < coherence:
        choices = ((0, accept_agreement), (1, 0))
        success = coherence * (1 - reliability**2) / (coherence + reliability)
    elif reliability < 1:
        choices = ((accept_agreement, 0), (1, 0))
        success = reliability * (1 - coherence**2) / (coherence + reliability)
    else:
        # At a perfect mark the deterministic construction also attains exact whitening.
        stay = 1 / (1 + coherence)
        choices = ((stay, 1 - stay), (1, 0))
        success = Q(1)

    assert 0 < success <= 1
    assert (gap == 0) == (reliability >= coherence)
    if accuracy == Q(1, 2):
        assert success == 1 and gap == 3 * eta * (1 - eta) / (8 * (2 - eta))
    if accuracy == 1:
        assert success == 1 and gap == 0

    transitions = (
        ((1, 0), (0, 0)),
        ((0, 1), (0, 0)),
        ((0, 0), (1, 0)),
        ((0, 0), (0, 1)),
    )
    for (spin, spectator), row, target in zip(labels, original, targets):
        same = [i for i, (out_spin, _) in enumerate(labels) if out_spin == spin]
        wrong = [i for i in same if labels[i][1] != spectator]
        output = successful_output(row, spin, accuracy, labels, choices)
        assert sum(output) == success
        conditional = [mass / success for mass in output]
        assert sum(conditional[i] for i in same) == Q(1, 2)
        assert sum(abs(actual - expected) for actual, expected in zip(conditional, target)) / 2 == gap

        # Each single accepted transition is a vertex after dividing by its trace.
        for index, transition in enumerate(transitions):
            vertex = successful_output(row, spin, accuracy, labels, transition)
            mass = sum(vertex)
            assert mass > 0
            matching_spin = sum(vertex[i] for i in same) / mass
            matching_spin_miss = sum(vertex[i] for i in wrong) / mass
            if coherence > reliability:
                dual_value = matching_spin_miss - 3 * target_miss - slope * (matching_spin - Q(1, 2))
                assert dual_value >= gap
                assert (dual_value == gap) == (reliability == 0 or index in (1, 2))
            else:
                keep_line = 6 * target_miss * matching_spin
                assert matching_spin_miss >= keep_line
                if accuracy < 1:
                    assert (matching_spin_miss == keep_line) == (index in (0, 2))
    return gap, success


def main():
    prior = Path(__file__).resolve().parent.parent / "walsh-state-selected-clock"
    walsh = run_path(str(prior / "walsh_state_selected_clock.py"))
    labels = walsh["LABELS"]
    print("eta\tmark accuracy\tconditional trace distance\tworst-label success")
    for eta in (Q(1, 100), Q(1, 4), Q(4, 7), Q(9, 10), Q(1)):
        original = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
        targets = tuple(walsh["whiten"](row) for row in original)
        threshold = 1 - eta / 2
        accuracies = {Q(1, 2), (Q(1, 2) + threshold) / 2, threshold, (threshold + 1) / 2, Q(1)}
        for accuracy in sorted(accuracies):
            print(eta, accuracy, *verify(eta, accuracy, labels, original, targets), sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
