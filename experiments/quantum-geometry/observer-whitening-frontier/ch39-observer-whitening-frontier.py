"""Verify exact attaining effects along the equal-trace observer family."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

EXPERIMENTS = Path(__file__).resolve().parent.parent
previous = run_path(str(
    EXPERIMENTS / "observer-whitening-threshold" / "ch39-observer-whitening-threshold.py"
))
positive = previous["positive"]
difference = previous["difference"]
scale = previous["scale"]
expectation = previous["expectation"]
WALSH = previous["WALSH"]
IDENTITY = previous["IDENTITY"]


def rational_sqrt(value):
    assert value >= 0
    numerator = isqrt(value.numerator)
    denominator = isqrt(value.denominator)
    result = Q(numerator, denominator)
    assert result**2 == value
    return result


def bloch(weight, x, z):
    return ((Q(weight + z, 2), Q(x, 2)), (Q(x, 2), Q(weight - z, 2)))


def add(left, right):
    return difference(left, scale(-1, right))


def joint_effects(z, ratio, radius):
    plateau = radius / (1 + ratio)
    if z <= plateau:
        weight = 1 / (1 + ratio)
        tilt = z
    else:
        weight = (1 - z*z) / (2 * (1 - radius*z))
        tilt = radius * weight
    assert (z - tilt)**2 + (ratio * weight)**2 == (1 - weight)**2
    return weight, tuple(bloch(weight, sign * ratio * weight, tilt) for sign in (-1, 1))


def side_first_effects(z, ratio, radius):
    plateau = (1 - ratio) / (1 + ratio)
    if z <= plateau:
        weight = 1 / (1 + ratio)
    elif z <= radius:
        x = 1 - z
        radicand = x*x + ratio**2 * (3 - 2*z - z*z)
        weight = (rational_sqrt(radicand) - x) / (2 * ratio**2)
    else:
        weight = (1 - z) / (2 * (1 - radius))

    exclusive_weight = min(weight, 1 - weight)
    both_weight = weight - exclusive_weight
    neither_weight = 1 - weight - exclusive_weight
    exclusive_x = ratio * weight
    exclusive_radius = rational_sqrt(exclusive_weight**2 - exclusive_x**2)
    maximum_z = both_weight + neither_weight + 2 * exclusive_radius
    assert 0 <= z <= maximum_z
    if z > plateau:
        assert z == maximum_z
    # The same fraction of each available Z moment interpolates from zero
    # to the maximal shared Z moment, maintaining positivity.
    fraction = z / maximum_z
    only = tuple(
        bloch(exclusive_weight, sign * exclusive_x, fraction * exclusive_radius)
        for sign in (-1, 1)
    )
    both = bloch(both_weight, 0, fraction * both_weight)
    neither = bloch(neither_weight, 0, fraction * neither_weight)
    return weight, (only[0], only[1], both, neither)


def verify_all_labels(effects, eta, contrast, weight):
    # The density after moving the two sigma_bar square roots from each effect
    # into its matching state is I ± contrast X.
    states = tuple(bloch(2, sign * 2 * contrast, 0) for sign in (1, -1))
    probs = tuple(tuple(expectation(state, effect) for effect in effects) for state in states)
    expected = (1 - (1 - eta)**2) * weight
    for label in WALSH["LABELS"]:
        row = WALSH["pinched_walsh_row"](label, eta)
        accepted = tuple(
            mass * probs[label[0]][measured_spin]
            for (measured_spin, _), mass in zip(WALSH["LABELS"], row)
        )
        assert sum(accepted) == expected
        assert tuple(mass / expected for mass in accepted) == WALSH["whiten"](row)
    return expected


def verify_settings():
    eta, contrast = Q(1, 2), Q(5, 6)
    ratio = (1 - eta) / contrast
    assert ratio == Q(3, 5)
    radius = rational_sqrt(1 - ratio**2)
    assert (1 - ratio) / (1 + ratio) == Q(1, 4)
    assert radius / (1 + ratio) == Q(1, 2)
    assert radius == Q(4, 5)

    settings = (
        ("both plateaus", Q(1, 5), Q(5, 8), Q(5, 8)),
        ("fixed plateau endpoint", Q(1, 4), Q(5, 8), Q(5, 8)),
        ("joint plateau and fixed middle", Q(61, 161), Q(5, 8), Q(100, 161)),
        ("both middle branches", Q(23, 35), Q(348, 581), Q(4, 7)),
        ("isolated equality", Q(4, 5), Q(1, 2), Q(1, 2)),
        ("both tails", Q(12, 13), Q(125, 442), Q(5, 26)),
    )
    endpoint_weight, _ = joint_effects(Q(1, 2), ratio, radius)
    assert endpoint_weight == Q(5, 8)
    # At the joint crossover the side-first envelope brackets the optimum.
    assert (1 - ratio) / (1 + ratio) < Q(1, 2) < radius

    # These observer settings give rational middle-branch roots.
    for name, z, expected_joint, expected_fixed in settings:
        mean = bloch(1, 0, z)
        joint_weight, joint = joint_effects(z, ratio, radius)
        assert all(positive(effect) and positive(difference(mean, effect)) for effect in joint)
        assert joint_weight == expected_joint
        joint_success = verify_all_labels(joint, eta, contrast, joint_weight)

        fixed_weight, fixed_povm = side_first_effects(z, ratio, radius)
        assert fixed_weight == expected_fixed
        assert all(positive(effect) for effect in fixed_povm)
        total = add(add(fixed_povm[0], fixed_povm[1]), add(fixed_povm[2], fixed_povm[3]))
        assert total == mean
        fixed = tuple(add(fixed_povm[i], fixed_povm[2]) for i in (0, 1))
        fixed_success = verify_all_labels(fixed, eta, contrast, fixed_weight)
        assert (joint_success == fixed_success) == (z <= Q(1, 4) or z == Q(4, 5))
        assert joint_success >= fixed_success
        print(f"{name}, z={z}, joint success {joint_success}, side-first success {fixed_success}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    verify_settings()
    threshold_clocks = tuple(
        scale(Q(1, 5), ((4, sign), (sign, 1))) for sign in (1, -1)
    )
    previous["check_threshold"](threshold_clocks, Q(1, 2), (Q(6, 25), Q(3, 20), Q(9, 13)))
