"""Certify the two-attempt small-depolarization separation with exact rows."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def noisy_output(labels, row, true_spin, correct_flip, wrong_flip):
    output = [Q(0)] * len(labels)
    for measured_index, (measured_spin, _) in enumerate(labels):
        flip = correct_flip if measured_spin == true_spin else wrong_flip
        assert 0 <= flip <= 1
        output[measured_index] += row[measured_index] * (1 - flip)
        for target_index, (target_spin, _) in enumerate(labels):
            if target_spin != measured_spin:
                output[target_index] += row[measured_index] * flip / 4
    assert sum(output) == 1 and all(value >= 0 for value in output)
    return tuple(output)


def verify_rows(walsh, eta, correct_flip, wrong_flip, expected):
    labels = walsh["LABELS"]
    for label in labels:
        row = walsh["pinched_walsh_row"](label, eta)
        output = noisy_output(labels, row, label[0], correct_flip, wrong_flip)
        target = walsh["whiten"](row)
        assert sum(abs(left - right) for left, right in zip(output, target)) / 2 == expected


def certify_noise_window(p, overlap_squared, walsh):
    eta, required = Q(21, 23), Q(2, 25)
    matching, opposite = 1 - eta / 2, eta / 2
    contrast = 1 - eta
    assert (matching, opposite) == (Q(25, 46), Q(21, 46))
    assert required == (matching - Q(1, 2)) / matching
    failure_lower, failure_upper = 1 - p[1], 1 - p[0]
    overlap_complement = 1 - overlap_squared
    assert overlap_complement == Q(16, 17)

    joint_two_lower = failure_lower**2 * overlap_complement**2
    side_two_upper = failure_upper**2 * overlap_complement**2 / (1 + overlap_squared)
    side_one_lower = failure_lower * overlap_complement / 2
    assert side_two_upper < required < min(joint_two_lower, side_one_lower)

    max_noise = Q(1, 100)
    orthogonal_signal_lower = (1 - max_noise) * overlap_complement + max_noise / 2
    noise_eigenvalue_upper = max_noise / 2
    assert overlap_complement > Q(1, 2)
    assert failure_lower * orthogonal_signal_lower / 2 > required
    assert failure_lower**2 * (
        orthogonal_signal_lower**2 - opposite / matching * noise_eigenvalue_upper**2
    ) > required

    tv_per_wrong_flip = 3 * contrast * opposite / (4 * matching)
    coefficient = tv_per_wrong_flip * required / (4 * overlap_complement**2)
    assert coefficient == Q(18207, 14720000)
    previous_joint_ratio = None
    for delta in (max_noise, Q(1, 1000), Q(1, 10000)):
        wrong_eigenvalue = delta / 2
        orthogonal_signal = (1 - delta) * overlap_complement + wrong_eigenvalue

        # Both-fail projection, scaled to balance the two output spin masses.
        correct_weight = orthogonal_signal**2
        wrong_weight = wrong_eigenvalue**2
        joint_scale_times_failure_mass = required / (correct_weight - opposite / matching * wrong_weight)
        assert joint_scale_times_failure_mass < failure_lower**2
        joint_correct = joint_scale_times_failure_mass * correct_weight
        joint_wrong = joint_scale_times_failure_mass * wrong_weight
        assert matching * joint_correct - opposite * joint_wrong == matching * required
        joint_tv = tv_per_wrong_flip * joint_wrong
        ratio = joint_tv / delta**2
        assert coefficient < ratio < coefficient * (1 + 2 * delta)
        if previous_joint_ratio is not None:
            assert ratio < previous_joint_ratio
        previous_joint_ratio = ratio

        # A single failure-side POVM uses both complement effects with
        # the same scale, at most 1/2, and ignores the second clock.
        side_scale_times_failure_mass = required / orthogonal_signal
        assert side_scale_times_failure_mass < failure_lower / 2
        side_wrong = side_scale_times_failure_mass * wrong_eigenvalue
        side_tv = opposite * side_wrong
        assert side_tv == opposite * required * delta / (2 * orthogonal_signal)
        verify_rows(walsh, eta, joint_correct, joint_wrong, joint_tv)
        verify_rows(walsh, eta, required, side_wrong, side_tv)
        print(f"delta={delta}: all eight rows verified, joint variation/delta²={ratio}")

    print(f"Optimal joint leading coefficient: {coefficient}.")


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    retained = run_path(str(parent / "walsh-retained-clock-failure/walsh_retained_clock_failure.py"))
    collective = run_path(str(parent / "walsh-collective-clock-failure/walsh_collective_clock_failure.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    p, overlap_squared = collective["midpoint_parameters"](clock, retained)
    certify_noise_window(p, overlap_squared, walsh)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
