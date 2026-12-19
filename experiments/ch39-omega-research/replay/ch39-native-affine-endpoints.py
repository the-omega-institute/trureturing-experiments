"""Exact controls for affine endpoints of the one-cell native reset model."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

native = run_path(str(Path(__file__).with_name("ch39-hopf-holonomy-channel.py")))
ONE, I, J, K = (native[name] for name in ("ONE", "I", "J", "K"))
multiply, conjugate, hopf, act, loop = (
    native[name] for name in ("multiply", "conjugate", "hopf", "act", "loop")
)

ZERO = (0, 0, 0, 0)
ROTOR = (Q(1, 2),) * 4
TRIANGLE = ((3, 0, 0, 0), (-1, 2, -2, 0), (1, 0, 2, -2))
PHASE_BASES = (ONE, (Q(4, 5), Q(3, 5), 0, 0))
SECOND_PHASE = (Q(3, 5), Q(4, 5), 0, 0)
C, D = Q(7, 25), Q(24, 25)
SIGNS = (1, -1)
HISTORIES = tuple(product(range(2), SIGNS, SIGNS))
UNIFORM_BLOCKS = (Q(1, 2), Q(1, 2))


def rotate(rotor, pure):
    return multiply(multiply(rotor, pure), conjugate(rotor))


def scale(weight, vector):
    return tuple(weight * entry for entry in vector)


def cross(left, right):
    difference = tuple(a - b for a, b in zip(multiply(left, right), multiply(right, left)))
    return scale(Q(1, 2), difference)


def expectation(weighted_vectors):
    return tuple(map(sum, zip(*(scale(weight, vector) for weight, vector in weighted_vectors))))


def phase(base, sign):
    return base if sign == 1 else multiply(base, I)


def block_moments(lift, axis):
    zero, axial, y, z = rotate(conjugate(lift), cross(axis, hopf(lift)))
    assert zero == axial == 0
    return y / D - C * z / D**2, z / D**2


def weights(moments, blocks):
    return {(b, s, t): (blocks[b] + s * t * moments[b]) / 4
            for b, s, t in HISTORIES}


def adaptive_blocks(moments):
    slack = (1 - sum(map(abs, moments))) / 2
    return tuple(abs(moment) + slack for moment in moments)


def check_law(lift, axis, blocks, forward, reverse):
    law = weights(block_moments(lift, axis), blocks)
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    middle, final = [], []
    for b, s, t in HISTORIES:
        basis = rotate(PHASE_BASES[b], J)
        middle_lift = act(forward, multiply(lift, phase(PHASE_BASES[b], s)))
        final_lift = act(reverse, multiply(middle_lift, phase(SECOND_PHASE, t)))
        assert hopf(middle_lift) == scale(s, act(forward, rotate(lift, cross(I, basis))))
        assert hopf(final_lift) == rotate(lift, (0, -t * C, s * t * D * basis[2], s * t * D * basis[3]))
        middle.append((law[b, s, t], hopf(middle_lift)))
        final.append((law[b, s, t], hopf(final_lift)))
    for b, s in product(range(2), SIGNS):
        assert sum(law[b, s, t] for t in SIGNS) == blocks[b] / 2
    for t in SIGNS:
        assert sum(law[b, s, t] for b, s in product(range(2), SIGNS)) == Q(1, 2)
    assert expectation(middle) == ZERO
    assert expectation(final) == cross(axis, hopf(lift))
    assert expectation((Q(1, 2), hopf(act(reverse, multiply(lift, phase(SECOND_PHASE, t)))))
                       for t in SIGNS) == ZERO


def main():
    forward = loop(*TRIANGLE)
    reverse = loop(TRIANGLE[0], TRIANGLE[2], TRIANGLE[1])
    for basis in (ONE, I, J, K):
        assert act(forward, basis) == rotate(ROTOR, basis)
        assert act(reverse, basis) == rotate(conjugate(ROTOR), basis)
    assert tuple(act(forward, basis) for basis in (I, J, K)) == (J, K, I)
    assert rotate(PHASE_BASES[1], J) == (0, 0, C, D)
    assert C**2 + D**2 == 1

    uniform_radius = D**2 / 2
    assert 1 / D**2 + C**2 / D**4 == 1 / D**4
    assert uniform_radius == Q(288, 625)
    signed_row_norms_squared = tuple(1 / D**2 + (sign - C)**2 / D**4 for sign in SIGNS)
    reset_radius = Q(72, 125)
    assert max(signed_row_norms_squared) * reset_radius**2 == 1

    uniform_axis = scale(uniform_radius, I)
    uniform_lift = conjugate(ROTOR)
    assert block_moments(uniform_lift, uniform_axis)[1] == -Q(1, 2)
    exceeding_uniform = weights(block_moments(uniform_lift, scale(Q(1, 2), I)), UNIFORM_BLOCKS)
    assert min(exceeding_uniform.values()) == -Q(49, 4608)
    boundary_direction = (0, 0, Q(4, 5), Q(3, 5))
    reset_axis = scale(reset_radius, boundary_direction)
    boundary_moments = block_moments(ONE, reset_axis)
    assert boundary_moments == (Q(1, 2), -Q(1, 2))
    assert min(weights(boundary_moments, adaptive_blocks(boundary_moments)).values()) == 0
    outside = block_moments(ONE, scale(Q(3, 5), boundary_direction))
    assert sum(map(abs, outside)) == Q(25, 24)
    assert min(weights(outside, adaptive_blocks(outside)).values()) < 0

    lifts = (ONE, ROTOR, conjugate(ROTOR), J, K,
             (Q(3, 5), 0, Q(4, 5), 0), (Q(2, 7), Q(2, 7), Q(4, 7), Q(5, 7)))
    gauges = (ONE, I, PHASE_BASES[1], SECOND_PHASE)
    for lift, gauge in product(lifts, gauges):
        representative = multiply(lift, gauge)
        assert multiply(representative, conjugate(representative)) == ONE
        assert hopf(representative) == hopf(lift)
        check_law(representative, uniform_axis, UNIFORM_BLOCKS, forward, reverse)
        check_law(representative, reset_axis,
                  adaptive_blocks(block_moments(representative, reset_axis)), forward, reverse)

    spectrum = ((1 + 2 * reset_radius) / 4, Q(1, 4), Q(1, 4), (1 - 2 * reset_radius) / 4)
    assert sum(spectrum) == 1 and min(spectrum) == -Q(19, 500)
    print("native affine ceilings for fixed equal or ray-dependent block weights:", uniform_radius)
    print("native affine ceiling for lift-dependent block weights:", reset_radius)
    print("normalized Choi spectrum at the lift-dependent ceiling:", *spectrum)
    print("exact laws checked across representatives:", len(lifts) * len(gauges))


if __name__ == "__main__":
    main()
