"""Check finite pair effect controls and the sharp effect-distance witness."""

from fractions import Fraction as F
import json
from pathlib import Path
import runpy
from types import SimpleNamespace


def replay(directory):
    experiment = SimpleNamespace(**runpy.run_path(str(directory / "verify_approximate_corner.py")))
    _, lab, _ = experiment.accepted_inputs(directory)
    bell, _ = lab.pair_and_records()
    detector = lab.projector((0, 18, 1, 0))
    ab_click = lab.pairing(detector, lab.scale(F(1, 4), bell["psi_plus"]))
    ab_miss = F(1, 4) - ab_click
    assert (ab_miss, ab_click) == (F(289, 2600), F(361, 2600))

    def ray(label_t, label_c, sign=1):
        components = [0] * 16
        components[4 * label_t + label_c] = 1
        components[8 + 4 * label_t + 2 + label_c] = sign
        return components

    identity = lab.identity(16)
    plus = {(t, c): lab.projector(ray(t, c)) for t in range(2) for c in range(2)}
    target = lab.add(lab.add(plus[0, 0], plus[0, 1]), lab.add(plus[1, 0], plus[1, 1]))
    complement = lab.add(identity, lab.scale(-1, target))
    assert lab.multiply(target, target) == target
    assert lab.multiply(complement, complement) == complement
    target_rank = int(lab.pairing(identity, target))
    complement_rank = int(lab.pairing(identity, complement))
    assert (target_rank, complement_rank) == (4, 12)
    plus_floor, minus_floor = F(1, target_rank), F(1, complement_rank)
    balanced_plus = lab.scale(plus_floor, target)
    balanced_minus = lab.scale(minus_floor, complement)
    biased_plus = lab.scale(F(1, 2), lab.add(plus[0, 0], plus[1, 1]))
    omitted_ray = plus[0, 1]

    # Trace out S and R, preserving the joint order 00, 01, 10, 11 for T and C.
    tc_index = ((0, 1, 4, 5), (2, 3, 6, 7), (8, 9, 12, 13), (10, 11, 14, 15))
    tc_partial_trace = tuple(
        tuple(sum(biased_plus[sector[row]][sector[column]] for sector in tc_index)
              for column in range(4))
        for row in range(4)
    )
    tc_expected = lab.add(lab.projector((1, 0, 0, 0)), lab.projector((0, 0, 0, 1)))
    assert tc_partial_trace == lab.scale(F(1, 2), tc_expected)
    hidden_effect = lab.add(target, lab.scale(-1, omitted_ray))
    assert lab.multiply(hidden_effect, hidden_effect) == hidden_effect

    def wrong_weights(effect, plus_test, minus_test):
        miss = lab.pairing(lab.add(identity, lab.scale(-1, effect)), plus_test)
        wrong_click = lab.pairing(effect, minus_test)
        return (miss, wrong_click)

    assert wrong_weights(target, balanced_plus, balanced_minus) == (0, 0)
    assert wrong_weights(hidden_effect, biased_plus, balanced_minus) == (0, 0)
    assert wrong_weights(hidden_effect, balanced_plus, balanced_minus) == (F(1, 4), 0)
    assert lab.pairing(target, omitted_ray) == 1
    assert lab.pairing(hidden_effect, omitted_ray) == 0

    p, q = ray(0, 1), ray(0, 1, -1)
    negative = lab.projector(q)
    rotated = lab.projector(tuple(3 * x + 4 * y for x, y in zip(p, q, strict=True)))
    rotated_effect = lab.add(hidden_effect, rotated)
    error = lab.add(rotated_effect, lab.scale(-1, target))
    expected_square = lab.scale(F(16, 25), lab.add(omitted_ray, negative))
    assert lab.multiply(rotated_effect, rotated_effect) == rotated_effect
    assert lab.multiply(error, error) == expected_square
    misses = wrong_weights(rotated_effect, balanced_plus, balanced_minus)
    assert misses == (F(4, 25), F(4, 75))

    return {
        "AB_masses_with_psi_plus": {"miss": ab_miss, "click": ab_click},
        "admitted_pair_and_control_ranks": {"target": target_rank, "complement": complement_rank},
        "wrong_weights_per_selected_state": {
            "ideal_with_balanced_tests": wrong_weights(target, balanced_plus, balanced_minus),
            "omitted_joint_ray_with_incomplete_tests": wrong_weights(hidden_effect, biased_plus, balanced_minus),
            "omitted_joint_ray_with_balanced_tests": wrong_weights(hidden_effect, balanced_plus, balanced_minus),
            "rotated_projector_with_balanced_tests": misses,
        },
        "balanced_test_eigenvalue_floors": (plus_floor, minus_floor),
        "rotated_projector_operator_distance": F(4, 5),
        "production_AB_positive_click_on_omitted_ray": {"ideal": ab_click, "missing_ray_effect": F(0)},
        "balanced_plus_miss_with_psi_plus_and_AB_click": ab_click / 4,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(replay(Path(__file__).resolve().parent), default=str, indent=2))
