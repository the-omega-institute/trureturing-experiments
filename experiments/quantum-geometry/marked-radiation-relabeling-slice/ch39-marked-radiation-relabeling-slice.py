"""Perpendicular shears and an exact marked-radiation configuration slice.

Run with Python 3. The second-order Fourier calculation uses exact rational
coefficients. The finite-amplitude composition uses floating-point trig.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import cos, exp, sin


AXES = range(3)
ZERO = (0, 0, 0)
UNIT = tuple(tuple(int(i == j) for i in AXES) for j in AXES)


def fourier_sum(*terms):
    result = defaultdict(Q)
    for polynom, factor in terms:
        for mode, value in polynom.items():
            result[mode] += factor * value
    return {mode: value for mode, value in result.items() if value}


def fourier_product(first, second):
    result = defaultdict(Q)
    for (p, a), (q, b) in product(first.items(), second.items()):
        mode = tuple(x + y for x, y in zip(p, q))
        result[mode] += a * b
    return {mode: value for mode, value in result.items() if value}


def cosine(axis):
    return {UNIT[axis]: Q(1, 2), tuple(-value for value in UNIT[axis]): Q(1, 2)}


def sine(axis):
    # The odd displacement coefficients have a common factor i.
    return {mode: -mode[axis] * value for mode, value in cosine(axis).items()}


def jacobian(displacement):
    # The derivative contributes another i to the imaginary displacement.
    return tuple(tuple({mode: -mode[axis] * value for mode, value in component.items() if mode[axis]}
                       for axis in AXES) for component in displacement)


def transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in AXES) for i in AXES)


def multiply(left, right):
    return tuple(tuple(
        fourier_sum(*((fourier_product(left[i][k], right[k][j]), 1) for k in AXES))
        for j in AXES) for i in AXES)


def matrix_sum(*terms):
    return tuple(tuple(fourier_sum(*((matrix[i][j], factor) for matrix, factor in terms))
                       for j in AXES) for i in AXES)


def trace(matrix):
    return fourier_sum(*((matrix[i][i], 1) for i in AXES))


def advect(displacement, direction):
    return tuple(fourier_sum(*(
        (fourier_product(entry, component), 1) for entry, component in zip(row, direction)
    )) for row in jacobian(displacement))


def vector_projection(matrix):
    modes = set().union(*(entry.keys() for row in matrix for entry in row))
    result = {}
    for k in modes - {ZERO}:
        length = sum(value**2 for value in k)
        contracted = [sum(matrix[i][j].get(k, 0) * k[j] for j in AXES) for i in AXES]
        longitudinal = sum(a * b for a, b in zip(contracted, k)) / length
        vector = [(value - longitudinal * k_i) / length for value, k_i in zip(contracted, k)]
        if any(vector):
            result[k] = tuple(tuple(k[i] * vector[j] + vector[i] * k[j] for j in AXES) for i in AXES)
    return result


def check_fourier():
    forward_one = (sine(1), sine(0), {})
    forward_two = ({}, fourier_product(sine(1), cosine(0)), {})
    inverse_one = tuple(fourier_sum((component, -1)) for component in forward_one)
    inverse_two = (fourier_product(sine(0), cosine(1)), {}, {})
    composition = advect(forward_one, inverse_one)
    assert all(not fourier_sum((a, 1), (b, 1), (d, 1))
               for a, b, d in zip(forward_two, inverse_two, composition))
    composition = advect(inverse_one, forward_one)
    assert all(not fourier_sum((a, 1), (b, 1), (d, 1))
               for a, b, d in zip(forward_two, inverse_two, composition))

    first, second = jacobian(forward_one), jacobian(forward_two)
    minor_sum = fourier_sum(*(
        (fourier_product(first[i][i], first[j][j]), 1) for i, j in product(AXES, repeat=2) if i < j
    ), *(
        (fourier_product(first[i][j], first[j][i]), -1) for i, j in product(AXES, repeat=2) if i < j
    ))
    assert not trace(first)
    assert trace(second) == fourier_product(cosine(0), cosine(1))
    assert not fourier_sum((trace(second), 1), (minor_sum, 1))

    metric_first = matrix_sum((first, 1), (transpose(first), 1))
    metric_second = matrix_sum((second, 1), (transpose(second), 1), (multiply(transpose(first), first), 1))
    log_second = matrix_sum((metric_second, 1), (multiply(metric_first, metric_first), -Q(1, 2)))
    assert not trace(metric_first) and not trace(log_second)
    assert vector_projection(metric_first)
    expected = ((Q(-1, 4), Q(0), Q(0)), (Q(0), Q(1, 4), Q(0)), (Q(0), Q(0), Q(0)))
    assert vector_projection(log_second)[(1, 1, 0)] == expected

    volume_shape = tuple(tuple(
        fourier_sum((cosine(2), (-1, -1, 2)[i])) if i == j else {}
        for j in AXES) for i in AXES)
    # Its xy block is proportional to the identity and the shear fixes z.
    assert not vector_projection(volume_shape)
    assert multiply(volume_shape, metric_first) == multiply(metric_first, volume_shape)
    seed_first = matrix_sum((volume_shape, 1), (metric_first, 1))
    seed_second = matrix_sum(
        (metric_second, 1),
        (multiply(transpose(first), volume_shape), 1),
        (multiply(volume_shape, first), 1),
        (multiply(volume_shape, volume_shape), Q(1, 2)),
    )
    assert matrix_sum((seed_second, 1), (multiply(seed_first, seed_first), -Q(1, 2))) == log_second
    assert vector_projection(seed_first) == vector_projection(metric_first)
    print("Exact Fourier coefficients give det J=1 through degree two.")
    print("The pulled log metric has vector coefficient diag(-1/4,1/4,0) at (1,1,0) in degree two.")
    print("Both inverse compositions cancel the displacement through degree two.")

def composition_map(point, epsilon, *, inverse):
    x, y, z = point
    if inverse:
        new_y = y - epsilon * sin(x)
        x_shear, y_shear = -epsilon * cos(new_y), -epsilon * cos(x)
        return (x - epsilon * sin(new_y), new_y, z), (
            (1 + x_shear * y_shear, x_shear, 0), (y_shear, 1, 0), (0, 0, 1),
        )
    new_x = x + epsilon * sin(y)
    x_shear, y_shear = epsilon * cos(y), epsilon * cos(new_x)
    return (new_x, y + epsilon * sin(new_x), z), (
        (1, x_shear, 0), (y_shear, 1 + x_shear * y_shear, 0), (0, 0, 1),
    )


def pullback(metric, jacobian):
    return tuple(tuple(sum(left * weight * right for left, weight, right in zip(row, metric, col))
                       for col in transpose(jacobian)) for row in transpose(jacobian))


def numeric_matrix_product(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in transpose(right)) for row in left)


def matrix_error(left, right):
    return max(abs(a - b) for row, col in zip(left, right) for a, b in zip(row, col))


def check_finite_composition():
    for amplitude, point in product((.04, .15, .32), ((.4, .7, .5), (1.2, -2.1, .8), (-.7, 2.6, -.9))):
        inverse, inverse_jac = composition_map(point, amplitude, inverse=True)
        recovered, forward_jac = composition_map(inverse, amplitude, inverse=False)
        forward, _ = composition_map(point, amplitude, inverse=False)
        reflected, _ = composition_map(tuple(-x for x in point), amplitude, inverse=False)
        assert max(abs(x + y) for x, y in zip(forward, reflected)) < 1e-14
        assert max(abs(x - y) for x, y in zip(point, recovered)) < 1e-14
        for matrix in (inverse_jac, forward_jac):
            assert abs(matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0] - 1) < 1e-14
        assert matrix_error(numeric_matrix_product(forward_jac, inverse_jac), UNIT) < 1e-14

        coeff = amplitude * cos(point[2])
        diagonal = (exp(-coeff), exp(-coeff), exp(2 * coeff))
        distorted = pullback(diagonal, forward_jac)
        recovered_metric = numeric_matrix_product(
            transpose(inverse_jac), numeric_matrix_product(distorted, inverse_jac)
        )
        expected = tuple(tuple(diagonal[i] if i == j else 0 for j in AXES) for i in AXES)
        assert matrix_error(recovered_metric, expected) < 1e-14
    print("Nine finite pullbacks recover the nonzero even scalar slice to 1e-14.")


if __name__ == "__main__":
    check_fourier()
    check_finite_composition()
