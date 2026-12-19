"""Exact inherited-lift controls for two-step joint phase laws."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from runpy import run_path
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

native = run_path(str(Path(__file__).resolve().with_name("ch39-hopf-holonomy-channel.py")))
ONE, I, J, K = (native[name] for name in ("ONE", "I", "J", "K"))
multiply, conjugate, hopf, dot, act, loop = (
    native[name] for name in ("multiply", "conjugate", "hopf", "dot", "act", "loop")
)


def rotate(rotor, vector):
    return multiply(multiply(rotor, vector), conjugate(rotor))


def scale(factor, vector):
    return tuple(factor * x for x in vector)


def add(first, second):
    return tuple(x + y for x, y in zip(first, second))


def expectation(weighted_vectors):
    return tuple(map(sum, zip(*(scale(weight, vector) for weight, vector in weighted_vectors))))


def probability(axis, bloch):
    return (1 + dot(axis, bloch)) / 2


rotor = (Q(4, 5), 0, 0, Q(-3, 5))
axis_cosine, radius = Q(7, 25), Q(24, 25)
triangle = ((65, 0, 0, 0), (-25, 0, 60, 0), (39, 52, 0, 0))
forward = loop(*triangle)
reverse = loop(triangle[0], triangle[2], triangle[1])
for basis in (ONE, I, J, K):
    assert act(forward, basis) == rotate(rotor, basis)
    assert act(reverse, basis) == rotate(conjugate(rotor), basis)
assert rotate(conjugate(rotor), I) == (0, axis_cosine, radius, 0)
choi = ((1 + 3 * axis_cosine) / 4,) + ((1 - axis_cosine) / 4,) * 3
assert choi == (Q(23, 50),) + (Q(9, 50),) * 3
print("native reverse triangle and inverse match rational rotors, standalone Choi", *choi)


def terminal(lift, law):
    samples = []
    for weight, first_phase, middle_phase in law:
        intermediate = act(forward, multiply(lift, first_phase))
        samples.append((weight, hopf(act(reverse, multiply(intermediate, middle_phase)))))
    return expectation(samples)


fresh = [(Q(1, 4), u, v) for u, v in product((ONE, I), repeat=2)]
shared = [(Q(1, 2), phase, phase) for phase in (ONE, I)]
fixed = terminal(ONE, shared)
shifted = terminal(I, shared)
reset = terminal(ONE, fresh)
assert fixed == (0, Q(49, 625), Q(-168, 625), 0)
assert shifted == (0, Q(49, 625), Q(168, 625), 0)
assert reset == terminal(I, fresh) == scale(axis_cosine**2, I)
assert [probability(J, r) for r in (fixed, shifted, reset)] == [Q(457, 1250), Q(793, 1250), Q(1, 2)]
assert probability(J, shifted) - probability(J, fixed) == Q(168, 625)
print("fixed shared and fresh j+ probabilities", *(probability(J, r) for r in (fixed, shifted, reset)))


def tangent(ray):
    return scale(Q(1, 16), add(I, scale(-dot(I, ray), ray)))


other_base_phase = (Q(4, 5), Q(3, 5), 0, 0)
phase_bases = (ONE, other_base_phase)
first_adaptive_phases = (ONE, I, other_base_phase, multiply(other_base_phase, I))
adaptive_fresh = [
    (Q(1, 8), u, v) for u, v in product(first_adaptive_phases, (ONE, I))
]
assert rotate(other_base_phase, J) == (0, 0, Q(7, 25), Q(24, 25))


def adaptive_law(lift):
    local_tangent = rotate(conjugate(lift), tangent(hopf(lift)))
    zero, axial, y, z = local_tangent
    assert zero == axial == 0
    coefficient = -2 / (axis_cosine * radius)
    parameters = (coefficient * (y - Q(7, 24) * z), coefficient * Q(25, 24) * z)
    law = []
    for base, parameter in zip(phase_bases, parameters):
        for first_sign, second_sign in product((1, -1), repeat=2):
            first_phase = base if first_sign == 1 else multiply(base, I)
            second_phase = ONE if second_sign == 1 else I
            weight = (1 + parameter * first_sign * second_sign) / 8
            law.append((weight, first_phase, second_phase))
    return law


turn = (Q(1, 2),) * 4
antipodal_lifts = (ONE, J, turn, multiply(turn, J))
assert [hopf(q) for q in antipodal_lifts] == [I, scale(-1, I), J, scale(-1, J)]
additional_lifts = ((Q(3, 5), 0, Q(4, 5), 0), conjugate(turn))
checked = 0
for base, origin_change in product(antipodal_lifts + additional_lifts, (ONE, I, other_base_phase)):
    lift = multiply(base, origin_change)
    law = adaptive_law(lift)
    first, second = Counter(), Counter()
    assert len(law) == 8 and all(weight > 0 for weight, _, _ in law)
    for weight, first_phase, second_phase in law:
        first[first_phase] += weight
        second[second_phase] += weight
    assert first == {phase: Q(1, 4) for phase in first_adaptive_phases}
    assert second == {ONE: Q(1, 2), I: Q(1, 2)}
    for transport, marginal in ((forward, first), (reverse, second)):
        isolated = expectation(
            (weight, hopf(act(transport, multiply(lift, phase))))
            for phase, weight in marginal.items()
        )
        assert isolated == scale(axis_cosine, act(transport, hopf(lift)))
    expected = add(scale(axis_cosine**2, hopf(lift)), tangent(hopf(lift)))
    assert terminal(lift, law) == expected == terminal(base, adaptive_law(base))
    assert terminal(lift, adaptive_fresh) == scale(axis_cosine**2, hopf(lift))
    checked += 1

plus_i = [probability(I, terminal(q, adaptive_law(q))) for q in antipodal_lifts]
averaged_pairs = [sum(plus_i[k:k+2]) / 2 for k in (0, 2)]
assert plus_i == [Q(337, 625), Q(288, 625), Q(17, 32), Q(17, 32)]
assert averaged_pairs == [Q(1, 2), Q(17, 32)]
assert probability(I, terminal(turn, adaptive_fresh)) == Q(1, 2)
assert averaged_pairs[1] - averaged_pairs[0] == Q(1, 32)
print("adaptive law checked on", checked, "lifts and phase origins")
print("adaptive i+ probabilities on +i, -i, +j, -j", *plus_i)
print("equal-density ensemble i+ probabilities and TV", *averaged_pairs, Q(1, 32))
