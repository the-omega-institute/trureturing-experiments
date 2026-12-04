"""Verify an acute fixed-control schedule at both quadratic endpoint marks."""

from fractions import Fraction
from itertools import product
from math import prod


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a*e-b*f-c*g-d*h,
        a*f+b*e+c*h-d*g,
        a*g-b*h+c*e+d*f,
        a*h+b*g-c*f+d*e,
    )


def conjugate(q):
    return q[0], -q[1], -q[2], -q[3]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def rotor(signs):
    return (Fraction(1, 2), *(Fraction(sign, 2) for sign in signs))


def gate_address(left_signs, right_signs):
    return prod(prime for prime, sign in zip((2, 3, 5, 7, 11, 13), left_signs + right_signs)
                if sign == 1)


def apply_word(word, state):
    overlaps = []
    for left_signs, right_signs in word:
        outgoing = multiply(multiply(rotor(left_signs), state),
                            conjugate(rotor(right_signs)))
        overlap = dot(state, outgoing)/dot(state, state)
        assert 0 < overlap < 1
        overlaps.append(overlap)
        state = outgoing
    return overlaps


def analyze_native_readout(states):
    """Use only gates acute on both signed states as scalar probes."""
    trigrams = tuple(product((-1, 1), repeat=3))
    separations = []
    for left_signs, right_signs in product(trigrams, repeat=2):
        left = rotor(left_signs)
        right = conjugate(rotor(right_signs))
        scores = tuple(Fraction(dot(state, multiply(multiply(left, state), right)),
                                dot(state, state))
                       for state in (states[-1], states[1]))
        if all(0 < score < 1 for score in scores):
            separations.append((abs(scores[0]-scores[1]),
                                gate_address(left_signs, right_signs), scores))
    max_separation = max(gap for gap, _, _ in separations)
    winners = sorted((address, scores) for gap, address, scores in separations
                     if gap == max_separation)
    return len(separations), sum(gap > 0 for gap, _, _ in separations), max_separation, winners


INITIAL = (-13, -3, -3, -3)
EVEN = (0, 1, 1, 1)
ODD = (0, 1, 0, 0)
FIRST_MOUNT = (0, 1, -1, -1)
SECOND_MOUNT = (0, -1, -1, 1)
NEGATIVE_J = (0, 0, -1, 0)
NEGATIVE_I = (0, -1, 0, 0)

# This is chronological order. Each word is the inverse of the frame
# conjugation prescribed for the accompanying relative call.
STAGES = (
    (SECOND_MOUNT, NEGATIVE_I, -1, (
        ((-1, -1, -1), (1, -1, -1)),
        ((1, -1, -1), (1, -1, -1)),
    )),
    (SECOND_MOUNT, NEGATIVE_J, 1, (
        ((-1, 1, 1), (-1, 1, -1)),
    )),
    (FIRST_MOUNT, NEGATIVE_J, -1, (
        ((1, -1, 1), (1, -1, -1)),
    )),
    (FIRST_MOUNT, ODD, 1, (
        ((-1, -1, -1), (-1, -1, 1)),
        ((-1, 1, -1), (1, -1, -1)),
    )),
)


def verify():
    assert dot(INITIAL, INITIAL) == 14**2
    generator = multiply((1, 1, 0, 0), EVEN)
    assert generator == (-1, 1, 0, 2) and dot(generator, generator) == 6
    assert multiply(NEGATIVE_I, generator) == multiply((1, -1, 0, 0), EVEN)
    assert multiply(multiply(NEGATIVE_J, generator), conjugate(NEGATIVE_J)) == conjugate(generator)
    expected_readouts = (
        (24, 24, Fraction(26, 49)), (20, 16, Fraction(39, 49)),
        (30, 26, Fraction(39, 49)), (36, 0, Fraction(0)),
    )
    states = {mark: INITIAL for mark in (-1, 1)}
    for number, (even_axis, odd_axis, direction, word) in enumerate(STAGES, start=1):
        addresses = tuple(gate_address(*gate) for gate in word)
        left = (1, 0, 0, 0)
        for left_signs, _ in word:
            left = multiply(rotor(left_signs), left)
        assert multiply(multiply(left, even_axis), conjugate(left)) == EVEN
        assert multiply(multiply(left, odd_axis), conjugate(left)) == ODD

        overlaps = []
        for mark, state in states.items():
            # Each update adds one factor of sqrt(6) to the omitted denominator.
            odd_numerator = (1, *(mark*x for x in odd_axis[1:]))
            call = multiply(odd_numerator, even_axis)
            outgoing = multiply(conjugate(call) if direction < 0 else call, state)
            overlaps.extend(apply_word(word, state))
            overlaps.extend(apply_word(word, outgoing))
            states[mark] = outgoing
        signed_overlap = Fraction(dot(states[-1], states[1]), dot(states[1], states[1]))
        assert signed_overlap == (0 if number < len(STAGES) else -1)
        acute, distinguishing, separation, winners = analyze_native_readout(states)
        assert (acute, distinguishing, separation) == expected_readouts[number-1]
        if number == 2:
            assert dict(winners)[11] == (Fraction(1, 98), Fraction(79, 98))
        print(f"stage {number}, addresses {addresses}, gate overlaps in "
              f"[{min(overlaps)}, {max(overlaps)}], signed-mark overlap {signed_overlap}")
        print(f"  {acute} gates acute on both marks, {distinguishing} distinguish them, "
              f"maximum scalar separation {separation}")

    for mark, state in states.items():
        expected = multiply(ODD, INITIAL)
        assert state == tuple(36*mark*x for x in expected)
    print("Both endpoint marks realize the signed target with all fixed gates acute.")


if __name__ == "__main__":
    verify()
