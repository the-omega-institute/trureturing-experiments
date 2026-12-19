"""Exact product-ray controls for joint descent under phase averaging."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import json

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

root = Path(__file__).resolve().parent
source = run_path(str(root / "ch39-hopf-holonomy-channel.py"))
loop, act, multiply, conjugate, dot = (
    source[name] for name in ("loop", "act", "multiply", "conjugate", "dot")
)
one, i, j, k = (source[name] for name in ("ONE", "I", "J", "K"))
axial = loop((5, 0, 0, 0), (3, 0, 4, 0), (3, 0, 0, 4))
original = loop((5, 0, 0, 0), (3, 4, 0, 0), (3, 0, 4, 0))
rational = loop((65, 0, 0, 0), (39, 52, 0, 0), (-25, 0, 60, 0))
reversed_axis = loop((15, 0, 0, 0), (9, 12, 0, 0), (-10, -10, 5, 0))
right = loop(one, i, j)


def hopf(q, pole=i):
    return multiply(multiply(q, pole), conjugate(q))


def ray_outputs(gate, q, pole=i, phases=(one, i)):
    return tuple(hopf(act(gate, multiply(q, phase)), pole) for phase in phases)


def mixture_moments(outputs, law, analyzers):
    """Evaluate Pauli strings, using None for the identity."""
    readings = [
        [tuple(1 if axis is None else dot(axis, vector) for axis in local_axes)
         for vector in local_outputs]
        for local_outputs, local_axes in zip(outputs, analyzers)
    ]
    return tuple(
        sum(weight * prod(readings[cell][label][axes[cell]]
                          for cell, label in enumerate(labels))
            for labels, weight in law)
        for axes in product(*(range(len(local_axes)) for local_axes in analyzers))
    )


def paired_probabilities(outputs, law, axes):
    return tuple(
        sum(weight * prod((1 + outcome * dot(axis, local[label])) * Q(1, 2)
                          for outcome, axis, local, label in zip(signs, axes, outputs, labels))
            for labels, weight in law)
        for signs in product((1, -1), repeat=2)
    )


def tv(first, second):
    return sum(abs(a - b) for a, b in zip(first, second)) / 2


def encoding(obj):
    if isinstance(obj, Q):
        return str(obj)
    raise TypeError(obj)


assert hopf(one) == hopf(i)
assert tuple(dot(i, act(gate, i)) for gate in (axial, original, rational, reversed_axis, right)) == (
    1, Q(15, 17), Q(7, 25), -1, 0
)
moving_pole = act(original, i)
assert moving_pole == (0, Q(15, 17), Q(8, 17), 0)

rays = (one, j, (Q(3, 5), 0, 0, Q(4, 5)), (Q(3, 5), 0, Q(4, 5), 0))
assert tuple(hopf(q) for q in rays) == (
    i, (0, -1, 0, 0), (0, Q(-7, 25), Q(24, 25), 0), (0, Q(-7, 25), 0, Q(-24, 25))
)
assert all(hopf(q) == hopf(multiply(q, i)) for q in rays)
assert all(
    ray_outputs(reversed_axis, q, act(reversed_axis, i))
    == (act(reversed_axis, hopf(q)),) * 2
    for q in rays
)
assert act(reversed_axis, i) == (0, -1, 0, 0)

# A fixed-axis, a moving-axis, and an averaged cell in the same product.
analyzers = ((None, i, j, k),) * 3
for inputs in product(rays, repeat=3):
    fixed, moving, averaged = inputs
    target = (act(axial, hopf(fixed)), act(original, hopf(moving)),
              tuple(Q(15, 17) * x for x in act(original, hopf(averaged))))
    expected = tuple(prod(1 if axis is None else dot(axis, value)
                          for axis, value in zip(axes, target))
                     for axes in product(*analyzers))
    for origins in product((one, i), repeat=3):
        q_f, q_m, q_a = (multiply(q, phase) for q, phase in zip(inputs, origins))
        outputs = (ray_outputs(axial, q_f), ray_outputs(original, q_m, moving_pole),
                   ray_outputs(original, q_a))
        assert mixture_moments(outputs, (((0, 0, 0), Q(1, 2)),
                                         ((1, 1, 1), Q(1, 2))), analyzers) == expected

# Add a second averaged cell and keep the first two output types as spectators.
two_outputs = (ray_outputs(original, one), ray_outputs(rational, one))
first_axis = (0, Q(8, 17), Q(-15, 17), 0)
second_axis = (0, Q(24, 25), Q(-7, 25), 0)
axes = (first_axis, second_axis)
assert all(dot(axis, axis) == 1 for axis in axes)
assert tuple(tuple(dot(axis, ray) for ray in outputs) for axis, outputs in zip(axes, two_outputs)) == (
    (Q(8, 17), Q(-8, 17)), (Q(24, 25), Q(-24, 25))
)
independent = tuple((labels, Q(1, 4)) for labels in product((0, 1), repeat=2))
shared = (((0, 0), Q(1, 2)), ((1, 1), Q(1, 2)))
flipped = (((1, 0), Q(1, 2)), ((0, 1), Q(1, 2)))
p_ind = paired_probabilities(two_outputs, independent, axes)
p_shared = paired_probabilities(two_outputs, shared, axes)
p_flipped = paired_probabilities(two_outputs, flipped, axes)
assert p_ind == (Q(1, 4),) * 4
assert p_shared == (Q(617, 1700), Q(233, 1700), Q(233, 1700), Q(617, 1700))
assert p_flipped == (p_shared[1], p_shared[0], p_shared[3], p_shared[2])
assert tv(p_shared, p_ind) == Q(96, 425)
assert tv(p_shared, p_flipped) == Q(192, 425)
spectators = (ray_outputs(axial, one), ray_outputs(original, one, moving_pole))
assert all(a == b for a, b in spectators)
four_outputs = spectators + two_outputs
for pair_law, expected_last in ((independent, 0), (shared, Q(192, 425)),
                                (flipped, Q(-192, 425))):
    law = tuple(((0, 0) + labels, weight) for labels, weight in pair_law)
    settings = ((None, i), (None, moving_pole), (None, first_axis), (None, second_axis))
    assert mixture_moments(four_outputs, law, settings) == (1, 0, 0, expected_last) * 4

# Pairwise marginal laws miss an even-parity third-order correlation.
parity_outputs = two_outputs + (ray_outputs(right, one),)
parity_axis = parity_outputs[2][0]
assert dot(parity_axis, parity_outputs[2][1]) == -1
parity_law = tuple((labels, Q(1, 4)) for labels in product((0, 1), repeat=3) if sum(labels) % 2 == 0)
assert mixture_moments(parity_outputs, parity_law, tuple((None, axis) for axis in axes + (parity_axis,))) == (
    1, 0, 0, 0, 0, 0, 0, Q(192, 425)
)

# A full-dimensional rational support for the sharp probe count.
p = (Q(3, 5), Q(4, 5), 0, 0)
z = tuple(multiply(phase, phase)[0:2] for phase in (one, p, conjugate(p)))
weights = (Q(7, 32), Q(25, 64), Q(25, 64))
assert sum(weights) == 1 and min(weights) > 0
assert tuple(sum(w * value for w, value in zip(weights, column)) for column in zip(*z)) == (0, 0)
determinant = (z[1][0] - z[0][0]) * (z[2][1] - z[0][1]) - (z[2][0] - z[0][0]) * (z[1][1] - z[0][1])
assert determinant == Q(1536, 625)

# A four-atom dependent law with all signed first moments zero.
second_phases = (one, i, p, multiply(i, p))
dependent_balanced = (
    ((0, 0), Q(1, 4)), ((0, 1), Q(1, 4)),
    ((1, 2), Q(1, 4)), ((1, 3), Q(1, 4)),
)
product_balanced = tuple(
    (labels, Q(1, 8)) for labels in product(range(2), range(4))
)
matrix_analyzers = ((None, i, j, k),) * 2
origin_moments = mixture_moments(
    (ray_outputs(original, one), ray_outputs(rational, one, phases=second_phases)),
    product_balanced,
    matrix_analyzers,
)
for left, right_origin in product(second_phases, repeat=2):
    outputs = (
        ray_outputs(original, left),
        ray_outputs(rational, right_origin, phases=second_phases),
    )
    assert mixture_moments(outputs, dependent_balanced, matrix_analyzers) == origin_moments
shared_event_weight = sum(weight for labels, weight in dependent_balanced if labels == (0, 0))
independent_event_weight = sum(weight for labels, weight in product_balanced if labels == (0, 0))
assert shared_event_weight == Q(1, 4) and independent_event_weight == Q(1, 8)

print(json.dumps({
    "mixed_control": {"product_inputs": len(rays)**3, "origin_choices_per_input": 8,
                      "pauli_strings_per_origin": 64, "moving_pole": moving_pole},
    "pair": {"analyzers": axes, "independent": p_ind, "shared": p_shared,
             "one_origin_shifted": p_flipped, "tv_from_independent": tv(p_shared, p_ind),
             "tv_when_one_origin_shifted": tv(p_shared, p_flipped)},
    "dependent_balanced": {
        "support_size": len(dependent_balanced),
        "shared_event_weight": shared_event_weight,
        "independent_event_weight": independent_event_weight,
        "representative_pairs_checked": len(second_phases)**2,
    },
    "parity": {"three_body_expectation": Q(192, 425), "one_and_two_body_expectations": 0},
    "sharp_probe_support": {"doubled_phases": z, "weights": weights, "determinant": determinant},
}, default=encoding, sort_keys=True))
