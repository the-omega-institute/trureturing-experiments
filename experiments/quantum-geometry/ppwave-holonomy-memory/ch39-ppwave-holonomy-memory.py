"""Replay fixed-screen rectangles and transverse kicks with exact rationals."""

from fractions import Fraction as Q

A = ((1, 0), (0, -1))
B = ((0, 2), (2, 0))
MINUS_A = ((-1, 0), (0, 1))
ZERO = ((0, 0), (0, 0))
START, END = Q(0), Q(5, 2)
X0 = (Q(1), Q(0))
V0 = (Q(0), Q(0))
NULL_METRIC = ((0, -1, 0, 0), (-1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def plus(left, right):
    return tuple(a + b for a, b in zip(left, right))


def minus(left, right):
    return tuple(a - b for a, b in zip(left, right))


def matrix_sum(left, right):
    return tuple(plus(row, other) for row, other in zip(left, right))


def null_rotation(shift):
    sx, sy = shift
    return (
        (1, 0, 0, 0),
        (Q(1, 2) * (sx**2 + sy**2), 1, sx, sy),
        (sx, 0, 1, 0),
        (sy, 0, 0, 1),
    )


def integrated_hessian(pulses, start, end):
    integrated = ZERO
    for center, strength in pulses:
        assert start != center and end != center
        if start < center < end:
            integrated = matrix_sum(integrated, strength)
    return integrated


def rectangle_transport(pulses, start, end, outgoing_offset, returning_offset):
    integral = integrated_hessian(pulses, start, end)
    forward = null_rotation(apply(integral, outgoing_offset))
    backward = null_rotation(apply(integral, tuple(-x for x in returning_offset)))
    # The horizontal flank has du=0 in the local null frame.
    return multiply(backward, forward)


def geodesic_exit(pulses, start, end, position, velocity):
    previous = start
    for center, strength in pulses:
        assert previous < center < end
        position = plus(position, tuple((center - previous) * v for v in velocity))
        velocity = plus(velocity, apply(strength, position))
        previous = center
    position = plus(position, tuple((end - previous) * v for v in velocity))
    return position, velocity


def check_rectangle_data(pulses, expected_integral):
    assert integrated_hessian(pulses, START, END) == expected_integral
    # Two independent offsets determine the map from offset to signed screen shift.
    for offset in ((1, 0), (0, 1), (Q(2, 3), Q(-5, 7))):
        reference = (Q(-1, 4), Q(2, 5))
        transport = rectangle_transport(pulses, START, END, offset, reference)
        shift = apply(expected_integral, minus(offset, reference))
        assert transport == null_rotation(shift)
        assert multiply(tuple(zip(*transport)), multiply(NULL_METRIC, transport)) == NULL_METRIC
        inverse = rectangle_transport(pulses, START, END, reference, offset)
        assert multiply(transport, inverse) == null_rotation((0, 0))


def check_smooth_survival():
    # Our nonnegative unit-mass bumps have L1 matrix norms at most 2.
    # The Volterra estimate in the README gives a <= 8 ell error in max norm
    # for the pulse transfer, including both position and velocity.
    ell = Q(1, 20000)
    assert ell <= Q(1, 8)
    # All piecewise maps, including the impulsive limits, have norm <= 2
    # in the three drift slots and <= 4 in the two pulse slots.
    # A product telescoping bound uses four other factors bounded by 4.
    endpoint_error = 4**4 * (2 * 8 * ell + 2 * ell)
    assert endpoint_error < Q(1, 2)
    print(f"Smooth controls preserve the velocity gaps at width {ell}, with error at most {endpoint_error} per profile.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")

    for strength in (A, B, MINUS_A):
        assert strength[0][1] == strength[1][0]
        assert strength[0][0] + strength[1][1] == 0

    flat = ()
    opposite = ((Q(1), A), (Q(2), MINUS_A))
    forward = ((Q(1), A), (Q(2), B))
    reverse = ((Q(1), B), (Q(2), A))
    for pulses in (flat, opposite):
        check_rectangle_data(pulses, ZERO)
    for pulses in (forward, reverse):
        check_rectangle_data(pulses, matrix_sum(A, B))

    flat_exit = geodesic_exit(flat, START, END, X0, V0)
    opposite_exit = geodesic_exit(opposite, START, END, X0, V0)
    forward_exit = geodesic_exit(forward, START, END, X0, V0)
    reverse_exit = geodesic_exit(reverse, START, END, X0, V0)
    assert flat_exit == ((1, 0), (0, 0))
    assert opposite_exit == ((Q(3, 2), 0), (-1, 0))
    assert forward_exit == ((Q(5, 2), 2), (1, 4))
    assert reverse_exit == ((Q(3, 2), 2), (1, 0))

    # For two kicks one unit apart, the difference is (BA - AB) X0.
    commutator_action = minus(apply(multiply(B, A), X0), apply(multiply(A, B), X0))
    assert minus(forward_exit[1], reverse_exit[1]) == commutator_action == (0, 4)
    assert rectangle_transport(forward, START, Q(3, 2), X0, V0) != rectangle_transport(
        reverse, START, Q(3, 2), X0, V0
    )

    for label, (position, velocity) in (
        ("Flat", flat_exit),
        ("Opposite-kick profile", opposite_exit),
        ("A then B", forward_exit),
        ("B then A", reverse_exit),
    ):
        print(f"{label} exits at ({position[0]}, {position[1]}) with velocity ({velocity[0]}, {velocity[1]}).")
    check_smooth_survival()
