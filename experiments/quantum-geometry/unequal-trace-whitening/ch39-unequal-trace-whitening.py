"""Verify exact whitening at the clock threshold for unequal trace weights."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

previous = run_path(str(
    Path(__file__).resolve().parent.parent
    / "observer-whitening-threshold" / "ch39-observer-whitening-threshold.py"
))
identity = previous["IDENTITY"]
scale = previous["scale"]
difference = previous["difference"]
positive = previous["positive"]
expectation = previous["expectation"]
congruence = previous["congruence"]
relative_trace = previous["relative_trace"]
trace = previous["trace"]
trace_one = previous["trace_one"]
determinant = previous["determinant"]
walsh = previous["WALSH"]
signs = (1, -1)
eta = Q(2, 5)
odds = (2 - eta) / eta
a, c = Q(5, 4), Q(3, 4)
clocks = tuple(((a, sign * c), (sign * c, a)) for sign in signs)
projectors = tuple(
    ((Q(1, 2), Q(-sign, 2)), (Q(-sign, 2), Q(1, 2))) for sign in signs
)


def add(left, right):
    return difference(left, scale(-1, right))


def check_labels(states, effects, expected):
    probabilities = tuple(tuple(expectation(state, effect) for effect in effects) for state in states)
    for label in walsh["LABELS"]:
        row = walsh["pinched_walsh_row"](label, eta)
        accepted = tuple(
            mass * probabilities[label[0]][measured_spin]
            for (measured_spin, _), mass in zip(walsh["LABELS"], row)
        )
        assert sum(accepted) == expected[label[0]] > 0
        assert tuple(mass / sum(accepted) for mass in accepted) == walsh["whiten"](row)


def verify_observer(time, axial, transverse, spatial_norm, expected):
    observer = ((time + transverse, axial), (axial, time - transverse))
    assert positive(observer) and determinant(observer) == 1
    assert time**2 - 1 == spatial_norm**2

    # For det O = 1, the square roots have exact rational numerators.
    root_weight = trace(observer) + 2
    root_numerator = add(observer, identity)
    inverse_root_numerator = ((root_numerator[1][1], -root_numerator[0][1]),
                              (-root_numerator[1][0], root_numerator[0][0]))
    assert determinant(root_numerator) == root_weight
    assert congruence(identity, root_numerator) == scale(root_weight, observer)
    encoded = tuple(scale(1 / root_weight, congruence(clock, inverse_root_numerator)) for clock in clocks)
    weights = tuple(map(trace, encoded))
    assert weights == tuple(2 * (a * time - sign * c * axial) for sign in signs)
    assert weights == tuple(relative_trace(observer, clock) for clock in clocks)
    states = tuple(map(trace_one, encoded))
    assert all(determinant(record) == 1 / weight**2 for record, weight in zip(states, weights))
    assert (determinant(states[0]) == determinant(states[1])) == (axial == 0)
    assert relative_trace(*encoded) - 2 == relative_trace(*clocks) - 2 == odds + 1 / odds - 2

    rays = tuple(scale(1 / root_weight, congruence(projector, root_numerator))
                 for projector in projectors)
    assert add(*rays) == observer
    assert tuple(map(trace, rays)) == tuple(time - sign * axial for sign in signs)
    for index, ray in enumerate(rays):
        slack = difference(encoded[index], scale(1 / odds, encoded[1 - index]))
        assert positive(slack) and trace(slack) > 0 and determinant(slack) == 0
        assert positive(ray) and determinant(ray) == expectation(slack, ray) == 0
        assert expectation(encoded[index], ray) == a - c

    joint_scale = 1 / (time + abs(axial))
    fixed_scale = 1 / (time + spatial_norm)
    outcomes = []
    for factor in (joint_scale, fixed_scale):
        effects = tuple(scale(factor, ray) for ray in rays)
        probabilities = tuple(2 * (1 - eta / 2) * (a - c) * factor / weight
                              for weight in weights)
        assert all(positive(difference(identity, effect)) for effect in effects)
        check_labels(states, effects, probabilities)
        outcomes.append(probabilities)

    fixed_remainder = difference(identity, scale(fixed_scale, observer))
    assert positive(fixed_remainder) and determinant(fixed_remainder) == 0
    assert positive(difference(identity, scale(joint_scale, observer))) == (
        abs(axial) == spatial_norm
    )
    assert tuple(outcomes) == expected

    change = ((Q(1), Q(2, 3)), (Q(0), Q(1)))
    reexpressed_observer = congruence(observer, change)
    assert weights == tuple(relative_trace(reexpressed_observer, congruence(clock, change))
                            for clock in clocks)
    return tuple(min(pair) for pair in outcomes)


def verify():
    assert all(determinant(clock) == 1 for clock in clocks)
    time, spatial_norm = Q(5, 3), Q(4, 3)
    axial = verify_observer(time, spatial_norm, Q(0), spatial_norm,
                           ((Q(8, 65), Q(8, 185)), (Q(8, 65), Q(8, 185))))
    oblique = verify_observer(time, Q(4, 5), Q(16, 15), spatial_norm,
                             ((Q(360, 3293), Q(360, 5957)), (Q(8, 89), Q(8, 161))))
    transverse = verify_observer(time, Q(0), spatial_norm, spatial_norm,
                                 ((Q(72, 625),) * 2, (Q(8, 125),) * 2))
    assert all(lo < mid < hi for lo, mid, hi in zip(axial, oblique, transverse))
    print(f"Worst-label success for axial, oblique, and transverse observers is {axial}, {oblique}, {transverse}.")
    print("The oblique observer passes all eight label targets with unequal spin successes.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    verify()
