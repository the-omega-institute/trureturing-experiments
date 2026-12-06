"""Exact quaternion and Brinkmann plane-wave holonomy checks."""

from fractions import Fraction as Q

U, V, X, Y = range(4)
AXES = range(4)
I4 = tuple(tuple(Q(row == col) for col in AXES) for row in AXES)
ZERO4 = tuple((Q(0),) * 4 for _ in AXES)
ONE_QUATERNION = (Q(1), Q(0), Q(0), Q(0))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def conjugate(q):
    w, x, y, z = q
    return (w, -x, -y, -z)


def quaternion_product(left, right):
    a, x, y, z = left
    b, p, q, r = right
    return (
        a * b - x * p - y * q - z * r,
        a * p + x * b + y * r - z * q,
        a * q - x * r + y * b + z * p,
        a * r + x * q - y * p + z * b,
    )


def check_quaternion_triangle():
    frames = (ONE_QUATERNION, (Q(3, 5), Q(4, 5), 0, 0), (Q(3, 5), 0, Q(4, 5), 0))
    for frame in frames:
        assert quaternion_product(conjugate(frame), frame) == ONE_QUATERNION

    a, b, c = frames
    edge_ab = quaternion_product(conjugate(a), b)
    edge_bc = quaternion_product(conjugate(b), c)
    edge_ca = quaternion_product(conjugate(c), a)
    # The scalar–vector terms in edge_bc have zero k component.
    assert edge_bc == (Q(9, 25), Q(-12, 25), Q(12, 25), Q(-16, 25))
    assert quaternion_product(quaternion_product(edge_ab, edge_bc), edge_ca) == ONE_QUATERNION
    print("Quaternion triangle has a k component of -16/25 on edge 1→2 and closed product 1.")


def brinkmann_metric(amplitude, x):
    # y = 0 throughout the transport path.
    return (
        (amplitude * x**2, -1, 0, 0),
        (-1, 0, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
    )


def brinkmann_connection(amplitude, x, direction):
    inverse_metric = (
        (0, -1, 0, 0),
        (-1, -amplitude * x**2, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
    )
    assert multiply(inverse_metric, brinkmann_metric(amplitude, x)) == I4

    def metric_derivative(coordinate, row, col):
        # At y = 0, the only potentially nonzero derivative is ∂_x g_uu.
        return 2 * amplitude * x if (coordinate, row, col) == (X, U, U) else Q(0)

    return tuple(
        tuple(
            sum(
                inverse_metric[row][k]
                * (
                    metric_derivative(direction, col, k)
                    + metric_derivative(col, direction, k)
                    - metric_derivative(k, direction, col)
                )
                for k in AXES
            ) / 2
            for col in AXES
        )
        for row in AXES
    )


def transport_edge(amplitude, start, end):
    u_start, x_start = start
    u_end, x_end = end
    if u_start == u_end:
        direction, step = X, x_end - x_start
    else:
        assert x_start == x_end
        direction, step = U, u_end - u_start

    first = brinkmann_connection(amplitude, x_start, direction)
    last = brinkmann_connection(amplitude, x_end, direction)
    assert multiply(first, last) == multiply(last, first)
    # Along the edge Γ is affine, so the trapezoid integral is exact.
    generator = tuple(
        tuple(-step * (first[i][j] + last[i][j]) / 2 for j in AXES) for i in AXES
    )
    squared = multiply(generator, generator)
    assert multiply(squared, generator) == ZERO4
    # The edge matrices commute along each leg, so solve dP = −Γ P directly.
    transport = tuple(
        tuple(I4[i][j] + generator[i][j] + squared[i][j] / 2 for j in AXES)
        for i in AXES
    )
    assert multiply(tuple(zip(*transport)), multiply(brinkmann_metric(amplitude, x_end), transport)) == (
        brinkmann_metric(amplitude, x_start)
    )
    return transport


def loop_transport(amplitude, corners):
    transport = I4
    for start, end in zip(corners, corners[1:]):
        transport = multiply(transport_edge(amplitude, start, end), transport)
    return transport


def pauli_matrix_parts(vector):
    u, v, x, y = vector
    real = ((2 * v, x), (x, u))
    imaginary = ((0, y), (-y, 0))
    return real, imaginary


def check_spin_lift(transport, s):
    # This real matrix belongs to SL(2,Q) and its adjoint is its transpose.
    lift = ((1, s), (0, 1))
    adjoint = tuple(zip(*lift))
    for before, after in zip(I4, zip(*transport)):
        mapped_parts = tuple(
            multiply(lift, multiply(part, adjoint)) for part in pauli_matrix_parts(before)
        )
        assert mapped_parts == pauli_matrix_parts(after)


def check_brinkmann_rectangle(amplitude, expected_s):
    zero = Q(0)
    a, b = Q(2, 5), Q(5, 6)
    corners = ((zero, zero), (zero, b), (a, b), (a, zero), (zero, zero))
    transport = loop_transport(amplitude, corners)
    s = expected_s
    expected = ((1, 0, 0, 0), (s**2 / 2, 1, s, 0), (s, 0, 1, 0), (0, 0, 0, 1))
    assert transport == expected
    assert multiply(loop_transport(amplitude, corners[::-1]), transport) == I4
    check_spin_lift(transport, s)
    print(f"For A = {amplitude}, the Brinkmann rectangle has s = {transport[X][U]} and s²/2 = {transport[V][U]}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this certificate with Python assertions enabled.")
    check_quaternion_triangle()
    check_brinkmann_rectangle(Q(3, 7), Q(1, 7))
    check_brinkmann_rectangle(Q(-3, 7), Q(-1, 7))
    check_brinkmann_rectangle(Q(0), Q(0))
