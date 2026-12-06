"""Replay the strict-CFL shell example and the finite polynomial construction."""

from fractions import Fraction
from itertools import product


def delta(sequence, time):
    return sequence[(time + 1) % 6] - 2 * sequence[time] + sequence[(time - 1) % 6]


def check_strict_shell():
    periods = (6, 2, 1, 1)
    spacings = tuple(map(Fraction, (1, 2, 4, 4)))
    cfl = sum((spacings[0] / spacing) ** 2 for spacing in spacings[1:])
    assert cfl == Fraction(3, 8) < 1

    # Both scalar directions carry spatial momentum pi, so Delta_x f = -f.
    field = tuple(map(Fraction, (1, Fraction(1, 2), Fraction(-1, 2),
                                 -1, Fraction(-1, 2), Fraction(1, 2))))
    translated = tuple((field[(t + 1) % 6] - field[(t - 1) % 6]) / 2 for t in range(6))

    def euler(sequence, time):
        return -delta(sequence, time) / spacings[0] ** 2 - 4 * sequence[time] / spacings[1] ** 2

    for sequence in (field, translated):
        assert all(euler(sequence, time) == 0 for time in range(periods[0]))

    def stress_11(sequence, time):
        # Spatial parity makes the x bilocal term zero and the square spatially constant.
        square = tuple(value ** 2 for value in sequence)
        return delta(square, time) / (4 * spacings[0] ** 2) + sequence[time] * euler(sequence, time) / 2

    positive = tuple(x + y for x, y in zip(field, translated, strict=True))
    negative = tuple(x - y for x, y in zip(field, translated, strict=True))
    polarized = tuple((stress_11(positive, t) - stress_11(negative, t)) / 2 for t in range(6))
    assert sum(polarized) == 0
    assert all(delta(polarized, t) == -3 * polarized[t] for t in range(6))
    assert polarized[1] == Fraction(9, 16)

    # In the counting action, h_11 = 2 on one vertex at t = 1 reads this coefficient.
    print(f"Strict CFL {cfl}: two scalar shell directions, nonnull off-shell metric variation {polarized[1]}.")


def add_scaled(point, direction, multiplier):
    return tuple(x + multiplier * v for x, v in zip(point, direction, strict=True))


def directional(function, point, direction):
    """Exact directional derivative for a polynomial of degree at most four."""
    def difference(step):
        return function(add_scaled(point, direction, step)) - function(add_scaled(point, direction, -step))

    return (8 * difference(1) - difference(2)) / 12


def free_action(state):
    _, _, metric, residual, _ = state
    return metric ** 2 + residual ** 2 / 2


def cubic_action(state):
    gauge_1, gauge_2, metric, residual, scalar = state
    return metric * scalar ** 2 - gauge_1 * residual * scalar - gauge_2 * residual ** 2


def scalar_generator(label, scalar_state):
    residual, scalar = scalar_state
    first, second, constant = label
    return first * scalar + second * residual, second * residual + constant * (residual + scalar)


def scalar_bracket(left, right, scalar_state):
    forward = scalar_generator(left, scalar_generator(right, scalar_state))
    backward = scalar_generator(right, scalar_generator(left, scalar_state))
    return add_scaled(forward, backward, -1)


def uncorrected_fields(state, label):
    gauge_1, gauge_2, _, *scalar_state = state
    first, second, constant = label
    flat = (first, second, 0, 0, 0)
    order_1 = (0, 0, 0, *scalar_generator(label, scalar_state))
    gauge = (gauge_1, gauge_2, 0)
    mixed = scalar_bracket(gauge, (0, 0, constant), scalar_state)
    varying = scalar_bracket(gauge, (first, second, 0), scalar_state)
    order_2 = (0, 0, 0, *add_scaled(mixed, varying, Fraction(1, 2)))
    return flat, order_1, order_2


def residual_action(state, label):
    _, order_1, order_2 = uncorrected_fields(state, label)
    return directional(free_action, state, order_2) + directional(cubic_action, state, order_1)


def constant_correction(state, constant):
    # A_c = 2 c metric scalar (residual + scalar).
    # The Hessian is diag(0, 0, 2, 1, 0). Simpson quadrature exactly integrates
    # the quadratic gradient along Pz + t Qz after applying this pseudoinverse.
    gauge_1, gauge_2, metric, residual, scalar = state
    kernel = (gauge_1, gauge_2, 0, 0, scalar)
    complement = (0, 0, metric, residual, 0)

    def gradient(point):
        _, _, x, u, v = point
        return (0, 0, 2 * constant * v * (u + v), 2 * constant * x * v,
                2 * constant * x * (u + 2 * v))

    gradients = [gradient(add_scaled(kernel, complement, t)) for t in (0, Fraction(1, 2), 1)]
    means = tuple((left + 4 * mid + right) / 6 for left, mid, right in zip(*gradients, strict=True))
    return (0, 0, -means[2] / 2, -means[3], 0)


def corrected_fields(state, label):
    flat, order_1, order_2 = uncorrected_fields(state, label)
    return flat, order_1, add_scaled(order_2, constant_correction(state, label[2]), 1)


def quartic_action(state):
    gauge_1, gauge_2, metric, residual, scalar = state
    potential_label = (gauge_1, gauge_2, 0)
    horizontal = (0, 0, metric, residual, scalar)
    vertical = (gauge_1, gauge_2, 0, residual, scalar)
    return -residual_action(horizontal, potential_label) - residual_action(vertical, potential_label) / 2


def check_polynomial_extension():
    state = tuple(map(Fraction, (2, -1, 3, -2, 5)))
    labels = ((3, -2, 5), (-1, 4, -2), (0, 0, 1))
    actions = (free_action, cubic_action, quartic_action)
    constant_label = labels[2]
    correction = constant_correction(state, 1)
    assert correction[2] != 0 and correction[3] != 0
    assert residual_action(state, constant_label) == 90
    assert directional(free_action, state, correction) == -90
    assert quartic_action(state) != 0
    for label in labels:
        flat, _, _ = uncorrected_fields(state, label)
        assert constant_correction(add_scaled(state, flat, 1), 1) == correction
        fields = corrected_fields(state, label)
        for order in range(3):
            assert sum(directional(actions[j], state, fields[order - j]) for j in range(order + 1)) == 0

    def commutator_component(first, second, order, coordinate):
        def component(point, term):
            return corrected_fields(point, second)[term][coordinate]

        return sum(
            directional(lambda point: component(point, term), state,
                        corrected_fields(state, first)[order - term])
            for term in range(order + 1)
        )

    for first, second in product(labels, repeat=2):
        for order, coordinate in product(range(3), range(len(state))):
            assert commutator_component(first, second, order, coordinate) == commutator_component(
                second, first, order, coordinate
            )
    print("Polynomial model: both Hessian corrections, gauge invariance, and all action and commutator coefficients through order two verified.")


if __name__ == "__main__":
    check_strict_shell()
    check_polynomial_extension()
