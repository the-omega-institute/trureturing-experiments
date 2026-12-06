"""Exact finite Jacobi cancellation and a canonical length quotient."""

from fractions import Fraction
from math import cos, pi, sin


def pointwise_product(left, right):
    return tuple(a * b for a, b in zip(left, right))


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def negate(values):
    return tuple(-value for value in values)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def centered(values, step=1):
    size = len(values)
    return tuple((values[(i + 1) % size] - values[(i - 1) % size]) / (2 * step)
                 for i in range(size))


def forward(values):
    size = len(values)
    return tuple(values[(i + 1) % size] - values[i] for i in range(size))


def label_bracket(lengths, xi, eta, operator=centered):
    numerator = difference(
        pointwise_product(xi, operator(pointwise_product(lengths, eta))),
        pointwise_product(eta, operator(pointwise_product(lengths, xi))),
    )
    return tuple(value / length for value, length in zip(numerator, lengths))


def length_flow(lengths, label, operator=centered):
    return negate(operator(pointwise_product(lengths, label)))


def bracket_derivative(lengths, xi, eta, length_tangent):
    numerator_derivative = difference(
        pointwise_product(xi, centered(pointwise_product(length_tangent, eta))),
        pointwise_product(eta, centered(pointwise_product(length_tangent, xi))),
    )
    observed = label_bracket(lengths, xi, eta)
    corrected = difference(numerator_derivative, pointwise_product(length_tangent, observed))
    return tuple(value / length for value, length in zip(corrected, lengths))


def verify_jacobi(lengths, cyclic):
    nested_labels = []
    derivatives = []
    for xi, eta, zeta in cyclic:
        nested_labels.append(label_bracket(lengths, label_bracket(lengths, xi, eta), zeta))
        derivatives.append(bracket_derivative(lengths, xi, eta, length_flow(lengths, zeta)))
    nested_sum = tuple(map(sum, zip(*nested_labels)))
    derivative_sum = tuple(map(sum, zip(*derivatives)))
    assert nested_sum == derivative_sum
    return nested_sum


def verify_canonical(lengths, xi, eta, momenta):
    flow_xi, flow_eta = length_flow(lengths, xi), length_flow(lengths, eta)
    bracket = label_bracket(lengths, xi, eta)
    assert difference(length_flow(flow_xi, eta), length_flow(flow_eta, xi)) == length_flow(lengths, bracket)

    # For the centered difference D.T = -D, so d_a G_label = label * D(momentum).
    grad_xi = pointwise_product(xi, centered(momenta))
    grad_eta = pointwise_product(eta, centered(momenta))
    poisson = dot(grad_eta, flow_xi) - dot(flow_eta, grad_xi)
    assert poisson == dot(momenta, length_flow(lengths, bracket))
    assert sum(flow_xi) == sum(flow_eta) == 0


def verify_path(length):
    start = (Fraction(1),) * length
    change = (Fraction(-1, 2), Fraction(1, 2)) + (Fraction(0),) * (length - 2)
    preimage = [Fraction(0)]
    for increment in change[:-1]:
        preimage.append(preimage[-1] + increment)
    assert forward(preimage) == change

    for t in (Fraction(0), Fraction(1, 2), Fraction(1)):
        lengths = tuple(initial + t * increment for initial, increment in zip(start, change))
        assert min(lengths) > 0 and sum(lengths) == length
        label = tuple(-value / a for value, a in zip(preimage, lengths))
        assert length_flow(lengths, label, forward) == change


def consistency_errors(size):
    spacing = 2 * pi / size
    points = tuple(index * spacing for index in range(size))
    xi = tuple(sin(x) for x in points)
    eta = tuple(cos(x) for x in points)
    displacement = tuple(value / 5 for value in xi)
    lengths = tuple(1 + slope for slope in centered(displacement, spacing))

    def spatial_difference(values):
        return centered(values, spacing)

    obtained = label_bracket(lengths, xi, eta, spatial_difference)
    dilation = spatial_difference(pointwise_product(lengths, xi))
    metric_variation = tuple(-2 * a * derivative for a, derivative in zip(lengths, dilation))
    exact_lengths = tuple(1 + value / 5 for value in eta)
    metric_exact = tuple(2 * a * sin(x)**2 / 5 - 2 * a**2 * cos(x)
                         for a, x in zip(exact_lengths, points))
    return max(abs(value + 1) for value in obtained), max(
        abs(value - expected) for value, expected in zip(metric_variation, metric_exact)
    )


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    size = 8
    labels = tuple(tuple(Fraction(i == j) for i in range(size)) for j in range(3))
    cyclic = tuple(labels[index:] + labels[:index] for index in range(3))
    flat = (Fraction(1),) * size
    flat_jacobi = verify_jacobi(flat, cyclic)
    assert flat_jacobi == (Fraction(-1, 4), 0, Fraction(1, 4), 0, 0, 0, 0, 0)
    print("Exact field derivatives cancel the flat Jacobiator (-e_0 + e_2)/4.")

    displacement = tuple(Fraction(i % 3 - 1, 4) for i in range(size))
    nonflat = tuple(1 + derivative for derivative in centered(displacement))
    verify_jacobi(nonflat, cyclic)
    momenta = tuple(Fraction(i) for i in range(size))
    verify_canonical(nonflat, *labels[:2], momenta)
    verify_path(size)
    print("The nonflat commutator, canonical Poisson bracket and fixed-length path pass exactly.")

    errors = [consistency_errors(points) for points in (32, 64, 128)]
    for previous, current in zip(errors, errors[1:]):
        assert all(3.8 < left / right < 4.2 for left, right in zip(previous, current))
    print("Both sampled continuum differences converge at second order.")


if __name__ == "__main__":
    main()
