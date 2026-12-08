"""Exact circulation and fixed-section quartic replay in the marked chart.

Run with Python 3. All Fourier coefficients are rational after factoring
out i from the order-two momentum one-form.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


AXES = range(3)
ZERO_MODE = (0, 0, 0)
X = (1, 0, 0)
Y = (0, 1, 0)


def diagonal(entries):
    entries = tuple(entries)
    return tuple(tuple(Q(entries[i]) if i == j else Q(0) for j in AXES) for i in AXES)


def negative(mode):
    return tuple(-value for value in mode)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(left, right):
    return tuple(left[(i + 1) % 3] * right[(i + 2) % 3]
                 - left[(i + 2) % 3] * right[(i + 1) % 3] for i in AXES)


def momentum_source(shape, momentum):
    canonical = defaultdict(lambda: [Q(0)] * 3)
    connection = defaultdict(lambda: [Q(0)] * 3)
    for (k, S), (r, P) in product(shape.items(), momentum.items()):
        q = tuple(a + b for a, b in zip(k, r))
        commutator = tuple(tuple(
            sum(S[i][a] * P[a][j] - P[i][a] * S[a][j] for a in AXES)
            for j in AXES
        ) for i in AXES)
        trace_product = sum(P[a][b] * S[b][a] for a, b in product(AXES, repeat=2))
        for i in AXES:
            # The logarithmic correction to mixed momentum is -[S,P]/2.
            divergence = sum(q[j] * commutator[j][i] for j in AXES)
            canonical[q][i] += k[i] * trace_product + divergence
            # Independent linear Christoffel contraction, 2 Gamma^a_ji P^j_a.
            connection[q][i] += divergence + sum(
                (k[j] * S[i][a] + k[i] * S[j][a] - k[a] * S[j][i]) * P[j][a]
                for j, a in product(AXES, repeat=2)
            )
    result = {q: tuple(value) for q, value in canonical.items() if any(value)}
    independently = {q: tuple(value) for q, value in connection.items() if any(value)}
    assert result == independently
    return result


def transverse(mode, form):
    parallel = dot(mode, form) / dot(mode, mode)
    return tuple(value - parallel * coordinate for value, coordinate in zip(form, mode))


def solve_vector(mode, source):
    perpendicular = transverse(mode, source)
    norm_squared = dot(mode, mode)
    momentum = tuple(tuple(
        (mode[i] * perpendicular[j] + perpendicular[i] * mode[j]) / (2 * norm_squared)
        for j in AXES
    ) for i in AXES)
    assert sum(momentum[i][i] for i in AXES) == 0
    correction = tuple(-2 * sum(mode[j] * momentum[j][i] for j in AXES) for i in AXES)
    assert correction == tuple(-component for component in perpendicular)
    return momentum, tuple(a + b for a, b in zip(source, correction))


def periods_over_two_pi(form, constant=(0, 0, 0)):
    """Return the real constant and the nonzero Fourier terms of each period."""
    return tuple((constant[axis], {
        mode: coefficient[axis] for mode, coefficient in form.items()
        if mode[axis] == 0 and coefficient[axis]
    }) for axis in AXES)


def fourier_sum(*terms):
    result = defaultdict(Q)
    for polynomial, factor in terms:
        for mode, value in polynomial.items():
            result[mode] += factor * value
    return {mode: value for mode, value in result.items() if value}


def fourier_product(left, right):
    result = defaultdict(Q)
    for (k, a), (q, b) in product(left.items(), right.items()):
        mode = tuple(first + second for first, second in zip(k, q))
        result[mode] += a * b
    return {mode: value for mode, value in result.items() if value}


def derivative(polynomial, axis):
    return {mode: value * mode[axis] for mode, value in polynomial.items() if mode[axis]}


def gradient(polynomial):
    return tuple(derivative(polynomial, axis) for axis in AXES)


def diagonal_components(tensor):
    return tuple({mode: value[axis][axis] for mode, value in tensor.items()
                  if value[axis][axis]} for axis in AXES)


def vector_components(vector):
    return tuple({mode: value[axis] for mode, value in vector.items()
                  if value[axis]} for axis in AXES)


def fourier_dot(left, right):
    return fourier_sum(*((fourier_product(a, b), 1) for a, b in zip(left, right)))


def mean(polynomial):
    return polynomial.get(ZERO_MODE, Q(0))


def cubic_rows(shape, momentum, u, T1):
    shape_diagonal = diagonal_components(shape)
    momentum_diagonal = diagonal_components(momentum)
    trace_gradient = gradient(T1)
    C1 = tuple(
        fourier_sum((derivative(p, axis), -2), (trace_gradient[axis], -Q(2, 3)))
        for axis, p in enumerate(momentum_diagonal)
    )
    du, ddu = derivative(u, 0), derivative(derivative(u, 0), 0)
    R2 = fourier_sum((fourier_product(u, ddu), 4), (fourier_product(du, du), Q(7, 2)))
    second_row = fourier_sum(
        (fourier_dot(momentum_diagonal, momentum_diagonal), 2),
        (fourier_product(T1, T1), -Q(1, 3)),
        (R2, -Q(1, 2)),
        (fourier_dot(C1, C1), -Q(1, 8)),
    )
    T2 = fourier_sum((second_row, -Q(1, 2)))
    J2 = vector_components(momentum_source(shape, momentum))
    C2 = tuple(fourier_sum((entry, 1), (grad, -Q(2, 3)))
               for entry, grad in zip(J2, gradient(T2)))
    # C1 and C2 are stored after factoring out i. The curvature cubic term
    # depends only on shape and drops out of the momentum derivative.
    weighted = tuple(fourier_product(s, c) for s, c in zip(shape_diagonal, C1))
    cubic = (
        -Q(2, 3) * mean(fourier_product(T1, T2))
        - Q(1, 4) * mean(fourier_dot(C1, C2))
        + Q(1, 8) * mean(fourier_dot(C1, weighted))
    )
    return C1, C2, T2, cubic


def evaluate_momentum(momentum, correction, multiplier):
    zero = diagonal((0, 0, 0))
    return {mode: diagonal(
        momentum.get(mode, zero)[axis][axis]
        + multiplier * correction.get(mode, zero)[axis][axis]
        for axis in AXES
    ) for mode in momentum.keys() | correction.keys()}


def series_product(left, right):
    return [fourier_sum(*((fourier_product(left[j], right[n - j]), 1)
                          for j in range(n + 1))) for n in range(5)]


def exponential_coefficients(polynomial):
    result = [{ZERO_MODE: Q(1)}]
    for degree in range(1, 5):
        result.append(fourier_sum((fourier_product(result[-1], polynomial), -Q(1, degree))))
    return result


def solve_trace_fourth(shape, momentum, correction, u):
    """Expand the diagonal metric and full scalar constraint to order four."""
    shape_diagonal = diagonal_components(shape)
    inverse = [exponential_coefficients(entry) for entry in shape_diagonal]
    du, ddu = derivative(u, 0), derivative(derivative(u, 0), 0)
    curvature = series_product(inverse[0], [
        {}, fourier_sum((ddu, -2)), fourier_sum((fourier_product(du, du), Q(7, 2))), {}, {},
    ])
    momentum_series = [{}, momentum, correction, {}, {}]
    momentum_diagonals = [diagonal_components(entry) for entry in momentum_series]
    connection = [{}, {}, momentum_source(shape, momentum), momentum_source(shape, correction), {}]
    connection = [vector_components(entry) for entry in connection]
    trace = [{ZERO_MODE: Q(-3)}, {}, {}, {}, {}]
    kinetic_components = [
        series_product([row[axis] for row in momentum_diagonals],
                       [row[axis] for row in momentum_diagonals])
        for axis in AXES
    ]

    def constraint():
        pressure_components = []
        for axis in AXES:
            source = [
                fourier_sum((connection[degree][axis], 1),
                            (derivative(momentum_diagonals[degree][axis], axis), -2),
                            (derivative(trace[degree], axis), -Q(2, 3)))
                for degree in range(5)
            ]
            pressure_components.append(series_product(inverse[axis], series_product(source, source)))
        norm_squared = [fourier_sum(*((entry[degree], -1) for entry in pressure_components))
                        for degree in range(5)]
        norm_fourth = series_product(norm_squared, norm_squared)
        trace_squared = series_product(trace, trace)
        return [fourier_sum(
            *((entry[degree], 2) for entry in kinetic_components),
            (curvature[degree], -Q(1, 2)), (trace_squared[degree], -Q(1, 3)),
            (norm_squared[degree], Q(1, 8)), (norm_fourth[degree], -Q(1, 768)),
            ({ZERO_MODE: Q(3)} if degree == 0 else {}, 1),
        ) for degree in range(5)]

    for degree in range(1, 5):
        trace[degree] = fourier_sum((constraint()[degree], -Q(1, 2)))
    assert not any(constraint())
    return trace


def check_quartic(shape, momentum, correction):
    u = {X: Q(1, 2), negative(X): Q(1, 2)}
    T1 = fourier_sum((u, -Q(1, 2)))
    C1, C2, T2, _ = cubic_rows(shape, momentum, u, T1)
    evaluated = {
        step: cubic_rows(shape, evaluate_momentum(momentum, correction, step), u, T1)
        for step in (-2, -1, 1, 2)
    }
    cubic_derivative = (8 * (evaluated[1][3] - evaluated[-1][3])
                        - (evaluated[2][3] - evaluated[-2][3])) / 12
    delta_C1 = tuple(fourier_sum((derivative(entry, axis), -2))
                     for axis, entry in enumerate(diagonal_components(correction)))
    delta_T2 = fourier_sum(
        (fourier_dot(diagonal_components(momentum), diagonal_components(correction)), -2),
        (fourier_dot(C1, delta_C1), Q(1, 8)),
    )
    assert delta_T2 == fourier_sum((evaluated[1][2], Q(1, 2)), (evaluated[-1][2], -Q(1, 2)))
    delta_J2 = vector_components(momentum_source(shape, correction))
    div_C1 = fourier_sum(*((derivative(entry, axis), -1) for axis, entry in enumerate(C1)))
    metric_C1 = tuple(fourier_product(s, c) for s, c in zip(diagonal_components(shape), C1))
    five_terms = (
        -Q(2, 3) * mean(fourier_product(T1, delta_T2)),
        -Q(1, 4) * mean(fourier_dot(delta_C1, C2)),
        -Q(1, 4) * mean(fourier_dot(C1, delta_J2)),
        Q(1, 6) * mean(fourier_product(div_C1, delta_T2)),
        Q(1, 4) * mean(fourier_dot(delta_C1, metric_C1)),
    )
    assert five_terms == (-Q(7, 576), -Q(1, 128), Q(0), Q(1, 576), Q(1, 96))
    assert cubic_derivative == sum(five_terms) == -Q(1, 128)
    K = diagonal_components(correction)
    quadratic = 2 * mean(fourier_dot(K, K)) - Q(1, 8) * mean(fourier_dot(delta_C1, delta_C1))
    assert quadratic == Q(5, 256)

    bare = solve_trace_fourth(shape, momentum, {}, u)
    corrected = solve_trace_fourth(shape, momentum, correction, u)
    assert bare[1] == corrected[1] == T1
    assert bare[2] == corrected[2] == T2
    assert mean(bare[3]) == mean(corrected[3])
    assert fourier_sum((corrected[3], 1), (bare[3], -1)) == delta_T2
    quartic_shift = -2 * (mean(corrected[4]) - mean(bare[4]))
    assert quartic_shift == quadratic + cubic_derivative == Q(3, 256)
    print(f"Quadratic contribution {quadratic}, cubic derivative {cubic_derivative}.")
    print("Five separate cubic means", *(str(value) for value in five_terms))
    print(f"Direct quartic trace shift gives +{quartic_shift} per coordinate volume.")


def check_circulation():
    # Cosine coefficients include the factor one half on both signed modes.
    shape = {mode: diagonal((1, Q(-1, 2), Q(-1, 2))) for mode in (X, negative(X))}
    momentum = {mode: diagonal((Q(-1, 12), Q(1, 6), Q(-1, 12))) for mode in (Y, negative(Y))}
    source = momentum_source(shape, momentum)
    signed_modes = {(s, t, 0) for s, t in product((1, -1), repeat=2)}
    assert source == {q: (Q(-q[0], 8), Q(0), Q(0)) for q in signed_modes}
    q = (1, 1, 0)
    assert transverse(q, source[q]) == (Q(-1, 16), Q(1, 16), Q(0))
    # A second derivative contributes i^2 to the actual curl coefficient.
    assert tuple(-value for value in cross(q, source[q])) == (0, 0, Q(-1, 8))
    assert all(any(cross(mode, value)) for mode, value in source.items())
    print("The canonical and Christoffel calculations agree on all four signed source modes.")

    corrections, longitudinal = {}, {}
    for mode, coefficient in source.items():
        corrections[mode], longitudinal[mode] = solve_vector(mode, coefficient)
        assert transverse(mode, longitudinal[mode]) == (0, 0, 0)
        assert cross(mode, longitudinal[mode]) == (0, 0, 0)

    expected = diagonal((Q(-1, 32), Q(1, 32), Q(0)))
    difference = (1, -1, 0)
    dyad = tuple(tuple(-Q(q[i] * difference[j] + difference[i] * q[j], 64)
                       for j in AXES) for i in AXES)
    assert corrections[q] == expected == dyad
    assert all(corrections[negative(mode)] == value for mode, value in corrections.items())
    assert all(longitudinal[negative(mode)] == tuple(-entry for entry in value)
               for mode, value in longitudinal.items())
    potential = {mode: dot(mode, coefficient) / dot(mode, mode)
                 for mode, coefficient in longitudinal.items()}
    assert all(tuple(value * q_i for q_i in mode) == longitudinal[mode]
               for mode, value in potential.items())
    assert periods_over_two_pi(longitudinal) == ((0, {}), (0, {}), (0, {}))
    print("The q=(1,1,0) momentum correction is diag(-1/32,1/32,0).")
    print("All corrected modes are gradients and have zero periods.")

    constant = (Q(1, 3), Q(-2, 5), Q(0))
    assert cross(ZERO_MODE, constant) == (0, 0, 0)
    periods = periods_over_two_pi(longitudinal, constant)
    assert periods == ((Q(1, 3), {}), (Q(-2, 5), {}), (0, {}))
    # A derivative of a periodic scalar has zero coefficient at mode zero.
    assert constant != tuple(0 * value for value in constant)
    print("Adding the constant one-form leaves zero curl and gives periods 2pi*(1/3,-2/5,0).")
    check_quartic(shape, momentum, corrections)


if __name__ == "__main__":
    check_circulation()
